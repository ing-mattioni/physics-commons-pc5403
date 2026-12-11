"""copylp_exact.py - exact rational certificates from a HiGHS optimal basis.

Route: optimal basis -> square system on (basic columns) x (non-basic rows) -> exact solve with python-flint
-> exact checks (identity on every column, signs on '>=' rows) -> full-space certificate (reduced LPs are
mapped back by back-substitution) -> independent re-check of the identity in the full space.
Degeneracy: if the exact basic dual fails, re-solve with tight tolerances from the same basis, then with IPM +
crossover, then on the dual support only (a relaxation, so its dual is still a valid certificate); if all fail,
raise CertificateError. The exact primal from the same basis, if feasible with equal value, proves that the
bound is the exact LP optimum.
"""
from __future__ import annotations

import datetime as _dt
import json
import math
import time
from dataclasses import dataclass, field
from fractions import Fraction
from math import lcm
from pathlib import Path

import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spla
from flint import fmpz_mat

from copylp import (ABCD, EQ, GE, NEG_INGLETON, NORM, OUTDIR, format_lit, format_program, members, program_json,
                    solve, solve_lazy, subset_lp)

BASIC = 1


class CertificateError(RuntimeError):
    pass


@dataclass
class Certificate:
    lp: object
    bound: Fraction
    entries: list  # (multiplier, descriptor, full row dict mask->int)
    primal: dict | None  # mask -> Fraction (full space) or None
    optimum_proved: bool
    float_value: float
    log: list = field(default_factory=list)
    time: float = 0.0


def _frac(q) -> Fraction:
    return Fraction(int(q.p), int(q.q))


def _int_scale(vals) -> tuple[int, list[int]]:
    L = 1
    for v in vals:
        L = lcm(L, Fraction(v).denominator)
    return L, [int(Fraction(v) * L) for v in vals]


def _reconstruct(v, tol=1e-7, dmax=10**13):
    """Common-denominator rational reconstruction of a float vector: (ints, D) or None. Only a guess:
    every use is followed by an exact check."""
    D = 1
    for x in v:
        y = float(x) * D
        if abs(y - round(y)) <= tol:
            continue
        f = Fraction(y - math.floor(y)).limit_denominator(10**7)
        if abs(float(f) - (y - math.floor(y))) > tol:
            return None
        D *= f.denominator
        if D > dmax:
            return None
    return [int(round(float(x) * D)) for x in v], D


def _fast(Ms, lu, b, trans, bits=24, max_iter=48):
    """Exact solution of M x = b (trans 'N') or M^T x = b ('T'), M sparse integer, by numeric lifting:
    float LU corrections, exact integer residuals, then rational reconstruction. Returns (ints, D) or None;
    a returned value solves the system exactly (checked)."""
    A = (Ms.T if trans == "T" else Ms).tocsr()
    indptr, indices = A.indptr, A.indices
    data = [int(v) for v in A.data]
    k = A.shape[0]
    bi = [int(v) for v in b]

    def matvec(v):
        out = [0] * k
        for r in range(k):
            s = 0
            for p in range(indptr[r], indptr[r + 1]):
                s += data[p] * v[indices[p]]
            out[r] = s
        return out

    def exact(ints, D):
        return [D * x for x in bi] == matvec(ints)

    x0 = lu.solve(np.asarray(b, dtype=float), trans=trans)
    for _ in range(2):
        x0 = x0 + lu.solve(np.asarray(b, dtype=float) - A @ x0, trans=trans)
    guess = _reconstruct(x0)
    if guess is not None and exact(*guess):
        return guess
    scale, r, acc = 1 << bits, bi, [0] * k
    for it in range(1, max_iter + 1):
        y = lu.solve(np.array([float(v) for v in r]), trans=trans)
        if not np.all(np.isfinite(y)):
            return None
        yi = [int(round(v * scale)) for v in y]
        My = matvec(yi)
        r = [scale * a - m for a, m in zip(r, My)]
        acc = [a * scale + v for a, v in zip(acc, yi)]  # x ~ acc / scale**it
        if not any(r):
            g = math.gcd(*acc, scale ** it)
            return [a // g for a in acc], scale ** it // g
        if it % 3 == 0:
            Q = math.isqrt(scale ** it) >> 16
            D = 1
            for a in acc:
                D = lcm(D, Fraction(a, scale ** it).limit_denominator(Q).denominator)
            ints = [(a * D + scale ** it // 2) // scale ** it for a in acc]
            if exact(ints, D):
                return ints, D
    return None


def _dual_ok(lp, rows, NR, Z, D, cint):
    """sum_i (Z_i/D) A_i + cint/1 == 0 on every column (scaled by D) and Z >= 0 on '>=' rows."""
    acc = [D * a for a in cint]
    for t, i in enumerate(NR):
        if Z[t]:
            if lp.sense[i] == GE and Z[t] < 0:
                return False
            for j, a in rows[i].items():
                acc[j] += Z[t] * a
    return not any(acc)


def _primal_ok(lp, rows, BC, X, D, cint, L, bound):
    """x = X/D on basic columns, 0 elsewhere: every row feasible and objective == bound, exactly."""
    x = [0] * lp.ncols
    for t, j in enumerate(BC):
        x[j] = X[t]
    for i in range(lp.nrows):
        act = sum(a * x[j] for j, a in rows[i].items())
        sn = lp.sense[i]
        if (sn == GE and act < 0) or (sn == EQ and act != 0) or (sn == NORM and act != D):
            return None
    if Fraction(sum(cint[j] * x[j] for j in range(lp.ncols)), L * D) != bound:
        return None
    return [Fraction(v, D) for v in x]


def _common(q):
    """fmpq column matrix -> (ints, common denominator)."""
    fr = [_frac(q[t, 0]) for t in range(q.nrows())]
    D = 1
    for f in fr:
        D = lcm(D, f.denominator)
    return [int(f * D) for f in fr], D


def exact_from_basis(lp, rs, cs):
    """Returns (bound, z: {row: Fraction}, x: list[Fraction] | None, msg). Raises CertificateError.
    Square system on (basic columns) x (non-basic rows): M z = -c_B (dual), M^T x_B = b_N (primal).
    Fast path: sparse float LU + rational reconstruction; exact path: dense python-flint solve.
    Either way the result is accepted only after the exact checks."""
    NR = [i for i in range(lp.nrows) if rs[i] != BASIC]
    BC = [j for j in range(lp.ncols) if cs[j] == BASIC]
    if len(NR) != len(BC):
        raise CertificateError("basis not square")
    k = len(BC)
    pc = {j: t for t, j in enumerate(BC)}
    rows = [lp.row(i) for i in range(lp.nrows)]
    ri, ci, va = [], [], []  # M[t_col, t_row] = A[row, col]
    for tr, i in enumerate(NR):
        for j, a in rows[i].items():
            t = pc.get(j)
            if t is not None:
                ri.append(t)
                ci.append(tr)
                va.append(a)
    L, cint = _int_scale(lp.c)
    bd = [-cint[j] for j in BC]
    bp = [1 if lp.sense[i] == NORM else 0 for i in NR]
    how = "fast"
    dual = primal = None
    try:
        Ms = sps.csc_matrix((np.array(va, dtype=float), (ri, ci)), shape=(k, k))
        lu = spla.splu(Ms)
        dual = _fast(Ms, lu, bd, "N")
        primal = _fast(Ms, lu, bp, "T")
    except (RuntimeError, ValueError, OverflowError, ArithmeticError):  # singular LU, NaN: use the exact path
        dual = primal = None
    if dual is not None and not _dual_ok(lp, rows, NR, dual[0], dual[1], cint):
        raise CertificateError("basic dual not exact-feasible")  # _fast returns exact solutions only
    if dual is None:
        how = "dense"
        ent = [0] * (k * k)
        for t, tr, a in zip(ri, ci, va):
            ent[t * k + tr] = a
        M = fmpz_mat(k, k, ent)
        try:
            dual = _common(M.solve(fmpz_mat(k, 1, bd)))
            primal = _common(M.transpose().solve(fmpz_mat(k, 1, bp)))
        except ZeroDivisionError:
            raise CertificateError("singular basis matrix")
        if not _dual_ok(lp, rows, NR, dual[0], dual[1], cint):
            raise CertificateError("basic dual not exact-feasible")
    Z, Dz = dual
    z = {i: Fraction(Z[t], Dz * L) for t, i in enumerate(NR) if Z[t]}
    bound = -sum((v for i, v in z.items() if lp.sense[i] == NORM), Fraction(0))
    x = _primal_ok(lp, rows, BC, primal[0], primal[1], cint, L, bound) if primal else None
    if x is None and how == "fast" and primal is None:  # lifting gave up: exact dense solve
        ent = [0] * (k * k)
        for t, tr, a in zip(ri, ci, va):
            ent[t * k + tr] = a
        try:
            primal = _common(fmpz_mat(k, k, ent).transpose().solve(fmpz_mat(k, 1, bp)))
            x = _primal_ok(lp, rows, BC, primal[0], primal[1], cint, L, bound)
        except ZeroDivisionError:
            x = None
    return bound, z, x, how


TIGHT = {"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10}


def _try(lp, res, name, log):
    if res.status != "Optimal" or res.row_status is None:
        log.append(f"{name}: status {res.status}")
        return None
    try:
        bound, z, x, _ = exact_from_basis(lp, res.row_status, res.col_status)
    except CertificateError as e:
        log.append(f"{name}: {e}")
        return None
    log.append(f"{name}: ok")
    return bound, z, x


def _restricted(lp, res, tol=1e-9):
    """LP keeping only '>=' rows with non-negligible dual (plus equalities): a relaxation."""
    keep = [i for i in range(lp.nrows) if lp.sense[i] != GE or abs(res.y[i]) > tol]
    return subset_lp(lp, keep), keep


def certify(lp, method: str = "ipm", res=None, full=None, fallback_limit: float = 1800) -> Certificate:
    """Exact certificate for lp (from res's basis if given). full: a larger LP whose rows include lp's;
    the exact primal is then also checked against all rows of full."""
    t0 = time.perf_counter()
    log = []
    first = res if res is not None else solve(lp, method)
    if first.status != "Optimal":
        raise CertificateError(f"LP status {first.status}")
    out = _try(lp, first, "basis", log)
    if out is None and first._basis is not None:  # a few more pivots with tight tolerances
        out = _try(lp, solve(lp, "simplex", options=TIGHT, basis=first._basis, time_limit=fallback_limit),
                   "tight", log)
    if out is None:
        out = _try(lp, solve(lp, "ipm", options=TIGHT, time_limit=fallback_limit), "ipm-crossover", log)
    if out is None:  # dual support only: a relaxation, its exact dual is still a valid certificate
        sub, keep = _restricted(lp, first)
        got = _try(sub, solve(sub, "simplex", options=TIGHT, time_limit=fallback_limit),
                   f"support({len(keep)} rows)", log)
        if got is not None:
            bound, z2, _ = got
            if abs(float(bound) - first.value) > 1e-9 * max(1.0, abs(first.value)):
                log.append(f"support bound {float(bound)} != LP value {first.value}")
            else:
                out = (bound, {keep[i]: v for i, v in z2.items()}, None)
    if out is None:
        raise CertificateError("no exact certificate: " + "; ".join(log))
    bound, z, x = out
    entries = full_entries(lp, bound, z)
    if lp.kind == "multi":
        lp.model.check_identity(lp.objective, bound, entries)
    else:
        check_identity(lp.objective, bound, entries)
    if x is not None and full is not None and not primal_feasible(full, x):
        log.append("exact primal violates a row outside the generated subset")
        x = None
    primal = None
    if x is not None:
        primal = _full_primal(lp, x)
    return Certificate(lp, bound, entries, primal, primal is not None, float(first.value), log,
                       time.perf_counter() - t0)


def primal_feasible(lp, x) -> bool:
    """Exact check of every row of lp at the parameter vector x."""
    for i in range(lp.nrows):
        act = sum((a * x[j] for j, a in lp.row(i).items()), Fraction(0))
        sn = lp.sense[i]
        if (sn == GE and act < 0) or (sn == EQ and act != 0) or (sn == NORM and act != 1):
            return False
    return True


def certify_any(lp, method: str = "ipm") -> Certificate:
    """method: simplex | ipm (with crossover) | lazy (row generation, then certificate of the subset LP)."""
    if method != "lazy":
        return certify(lp, method)
    sub, res = solve_lazy(lp)
    cert = certify(sub, res=res, full=lp)
    cert.log.insert(0, f"lazy: {sub.nrows} of {lp.nrows} rows, {res.rounds} rounds")
    return cert


def full_entries(lp, bound: Fraction, z: dict) -> list:
    """Full-space (multiplier, descriptor, row) list with bound*h(ABCD) - c.h = sum m*row."""
    if lp.kind == "multi":
        return lp.model.full_entries(lp, bound, z)
    entries = []
    if lp.kind == "simple":
        for i, v in z.items():
            if lp.sense[i] != NORM:
                entries.append((v, lp.rows[i], {j + 1: a for j, a in lp.row(i).items()}))
        return entries
    R = {ABCD: bound}
    for m, a in lp.objective.items():
        R[m] = R.get(m, 0) - a
    for i, v in z.items():
        if lp.sense[i] == NORM:
            continue
        desc, row, g = lp.rowmeta[i]
        mult = v / g
        entries.append((mult, desc, row))
        for m, a in row.items():
            R[m] = R.get(m, 0) - mult * a
    R = {m: a for m, a in R.items() if a}
    entries += lp.model.backsubstitute(R)
    return entries


def check_identity(objective: dict, bound: Fraction, entries: list) -> None:
    acc: dict = {}
    for mult, desc, row in entries:
        if desc[0] in ("mono", "cmi") and mult < 0:
            raise CertificateError(f"negative multiplier on {desc}")
        for m, a in row.items():
            acc[m] = acc.get(m, 0) + mult * a
    target = {ABCD: Fraction(bound)}
    for m, a in objective.items():
        target[m] = target.get(m, 0) - a
    diff = {m for m in set(acc) | set(target) if acc.get(m, 0) != target.get(m, 0)}
    if diff:
        raise CertificateError(f"identity fails on {len(diff)} coordinates")


def _full_primal(lp, x) -> dict:
    if lp.kind == "multi":
        return lp.model.full_primal(x)
    if lp.kind == "simple":
        return {j + 1: v for j, v in enumerate(x) if v}
    out = {}
    for Z in range(1, 1 << lp.n):
        v = sum((a * x[p] for p, a in lp.model.expr[Z].items()), Fraction(0))
        if v:
            out[Z] = v
    return out


# ---------------------------------------------------------------- JSON
def _desc_json(d) -> dict:
    t = d[0]
    if t == "mono":
        return {"type": "mono", "i": d[1]}
    if t == "cmi":
        return {"type": "cmi", "i": d[1], "j": d[2], "K": members(d[3])}
    if t == "copy_id":
        return {"type": "copy_id", "step": d[1], "S": members(d[2]), "T": members(d[3])}
    if t == "copy_ci":
        return {"type": "copy_ci", "step": d[1], "Sp": members(d[2]), "U": members(d[3])}
    if t == "copy_ex":
        return {"type": "copy_ex", "step": d[1], "S": members(d[2]), "R": members(d[3]), "T": members(d[4])}
    if t == "sym":
        return {"type": "sym", "sigma": list(d[1]), "S": members(d[2])}
    if t == "mc":
        return {"type": "mc", "kind": d[1], **({"i": d[2]} if d[1] == "tight" else {})}
    raise ValueError(d)


def certificate_dict(cert: Certificate) -> dict:
    lp = cert.lp
    if lp.kind == "multi":
        return lp.model.cert_dict(cert)
    if lp.objective == NEG_INGLETON:
        obj = {"type": "ingleton"}
    else:
        obj = {"type": "linear", "terms": [[members(m), str(a)] for m, a in sorted(lp.objective.items())]}
    d = {
        "format": "copylp-certificate-v1",
        "statement": "for every h satisfying all rows below (Shannon on n variables, copy equalities"
                     + (", exchange" if lp.exchange else "") + (", sym" if lp.sym else "")
                     + (", mc (Matus-Csirmaz base equalities)" if lp.mc else "")
                     + "): objective(h) <= bound * h(ABCD); "
                     "identity: bound*h(ABCD) - objective(h) = sum multiplier*row(h)",
        "program": {"base": 4, "steps": program_json(lp.program),
                    "text": format_program(lp.program) + "  [" + format_lit(lp.program) + "]"},
        "n": lp.n,
        "sym": bool(lp.sym),
        "exchange": bool(lp.exchange),
        "mc": bool(lp.mc),
        "objective": obj,
        "bound": str(cert.bound),
        "bound_float": float(cert.bound),
        "lp_value_float": cert.float_value,
        "optimum_proved": cert.optimum_proved,
        "multipliers": [{"m": str(v), "row": _desc_json(dsc)} for v, dsc, _ in cert.entries],
    }
    if cert.primal is not None:
        d["primal"] = [[members(m), str(v)] for m, v in sorted(cert.primal.items())]
    d["meta"] = {"formulation": lp.kind, "rows": lp.nrows, "cols": lp.ncols, "log": cert.log,
                 "seconds": round(cert.time, 3)}
    return d


def write_certificate(cert: Certificate, path=None) -> Path:
    if path is None:
        slug = format_program(cert.lp.program).replace("|", "-").replace("; ", "_").replace(",", "")
        slug = slug.replace("(none)", "shannon") + ("_sym" if cert.lp.sym else "")
        today = _dt.date.today().isoformat()
        path = OUTDIR / f"{today}_certificati_v01" / f"{today}_cert-{slug}_v01.json"
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(certificate_dict(cert), indent=1), encoding="utf-8")
    return path
