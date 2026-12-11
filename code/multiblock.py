"""multiblock.py - joint LP of several copy programs ("blocks") sharing only the 15 base coordinates.

Each block has its own auxiliary variables: a coordinate of block i is h_i(Z), Z a subset of its n_i
variables; if Z is a subset of ABCD it is the shared base coordinate h(Z). Every block gets its Shannon rows
and copy equalities; sym (on the base) and the objective max -Ing with h(ABCD)=1 are shared. Valid: an
entropic h on ABCD extends to every program separately, and only the base coordinates are linked.
Built on the reduced formulation of each block (base parameters shared, others private). The exact
certificate (copylp_exact.certify) is mapped back block by block; JSON format copylp-certificate-v2, in which
every row descriptor carries its block index; verify_certificate.py checks it.

Also: extension_gap(program, hbase) = min s such that the base point hbase extends to the program's LP with
every Shannon row relaxed by s (s > 0: the program cuts hbase off).

Usage:  python multiblock.py "rs=bd:ac; tu=cd:abs; v=b:acrst; w=b:crstv" "r=c:ab" [--cert out.json]
"""
from __future__ import annotations

import argparse
import time
from fractions import Fraction
from math import gcd

import highspy
import numpy as np

from copylp import (ABCD, EQ, GE, NEG_INGLETON, NORM, assemble, format_lit, mc_rows, members, parse_program,
                    program_json, shannon_rows, solve)
from copylp_reduced import ReducedModel

BASE_NAMES = {m: "".join("ABCD"[i] for i in range(4) if m >> i & 1) for m in range(1, 16)}


class MultiModel:
    def __init__(self, programs, sym=True, exchange=False):
        self.programs = [parse_program(p) for p in programs]
        self.models = [ReducedModel(p, sym, exchange) for p in self.programs]
        self.sym, self.exchange = sym, exchange
        nb = sum(1 for Z in self.models[0].free if Z < 16)
        for m in self.models:  # base parameters come first and are identical in every block
            if m.free[:nb] != self.models[0].free[:nb] or any(Z < 16 for Z in m.free[nb:]):
                raise ValueError("inconsistent base parameters")
        self.nb, self.off, k = nb, [], nb
        for m in self.models:
            self.off.append(k)
            k += len(m.free) - nb
        self.ncols = k

    def gmap(self, i, p):
        return p if p < self.nb else self.off[i] + p - self.nb

    @staticmethod
    def key(i, Z):
        return (-1, Z) if Z < 16 else (i, Z)

    def substitute(self, i, row) -> dict:
        return {self.gmap(i, p): a for p, a in self.models[i].substitute(row).items()}

    # ---- certificate support (called from copylp_exact)
    def full_entries(self, lp, bound, z):
        """[(multiplier, block, descriptor, row)] with bound*h(ABCD) + Ing = sum m*row over all blocks."""
        R = {(-1, ABCD): Fraction(bound)}
        for m, a in lp.objective.items():
            R[(-1, m)] = R.get((-1, m), 0) - a
        out = []

        def sub(mult, i, desc, row):
            out.append((Fraction(mult), i, desc, row))
            for Z, a in row.items():
                k = self.key(i, Z)
                v = R.get(k, 0) - mult * a
                if v:
                    R[k] = v
                else:
                    R.pop(k, None)

        for r, v in z.items():
            if lp.sense[r] != NORM:
                i, desc, row, g = lp.rowmeta[r]
                sub(v / g, i, desc, row)
        for i, m in enumerate(self.models):  # copy definitions of each block, latest first
            for Z, desc, row in reversed(m.defs):
                if desc[0] != "sym" and R.get(self.key(i, Z)):
                    sub(R[self.key(i, Z)], i, desc, row)
        for Z, desc, row in reversed(self.models[0].defs):  # shared base: sym definitions last
            if desc[0] == "sym" and R.get((-1, Z)):
                sub(R[(-1, Z)], 0, desc, row)
        if R:
            raise ArithmeticError(f"multi-block back-substitution leaves {len(R)} non-zero coordinates")
        return out

    def check_identity(self, objective, bound, entries):
        acc = {}
        for mult, i, desc, row in entries:
            if desc[0] in ("mono", "cmi") and mult < 0:
                raise ArithmeticError(f"negative multiplier on {desc}")
            for Z, a in row.items():
                k = self.key(i, Z)
                acc[k] = acc.get(k, 0) + mult * a
        target = {(-1, ABCD): Fraction(bound)}
        for m, a in objective.items():
            target[(-1, m)] = target.get((-1, m), 0) - a
        if any(acc.get(k, 0) != target.get(k, 0) for k in set(acc) | set(target)):
            raise ArithmeticError("multi-block identity fails")

    def full_primal(self, x):
        val = lambda i, Z: sum((a * x[self.gmap(i, p)] for p, a in self.models[i].expr[Z].items()), Fraction(0))  # noqa: E731
        base = {Z: val(0, Z) for Z in range(1, 16)}
        blocks = [{Z: val(i, Z) for Z in range(16, 1 << m.n)} for i, m in enumerate(self.models)]
        return {"base": {Z: v for Z, v in base.items() if v}, "blocks": [{Z: v for Z, v in b.items() if v}
                                                                          for b in blocks]}

    def cert_dict(self, cert):
        from copylp_exact import _desc_json
        lp = cert.lp
        d = {
            "format": "copylp-certificate-v2",
            "statement": "blocks share the base coordinates h(S), S <= ABCD; every row is a row of its block's "
                         "program; identity: bound*h(ABCD) - objective(h) = sum multiplier*row(h)",
            "blocks": [{"steps": program_json(p), "n": m.n, "text": format_lit(p)}
                       for p, m in zip(self.programs, self.models)],
            "sym": bool(self.sym),
            "exchange": bool(self.exchange),
            "mc": bool(lp.mc),
            "objective": {"type": "ingleton"} if lp.objective == NEG_INGLETON else
            {"type": "linear", "terms": [[members(m), str(a)] for m, a in sorted(lp.objective.items())]},
            "bound": str(cert.bound),
            "bound_float": float(cert.bound),
            "lp_value_float": cert.float_value,
            "optimum_proved": cert.optimum_proved,
            "multipliers": [{"m": str(v), "row": {**_desc_json(desc), "block": i}} for v, i, desc, _ in cert.entries],
        }
        if cert.primal is not None:
            d["primal"] = {"base": [[members(Z), str(v)] for Z, v in sorted(cert.primal["base"].items())],
                           "blocks": [[[members(Z), str(v)] for Z, v in sorted(b.items())]
                                      for b in cert.primal["blocks"]]}
        d["meta"] = {"rows": lp.nrows, "cols": lp.ncols, "log": cert.log, "seconds": round(cert.time, 3)}
        return d


def build_multi(programs, sym=True, exchange=False, objective=None, mc=False):
    t0 = time.perf_counter()
    mm = MultiModel(programs, sym, exchange)
    mm.mc = mc
    obj = NEG_INGLETON if objective is None else {m: Fraction(a) for m, a in objective.items() if a}
    if any(m >= 16 for m in obj):
        raise ValueError("the objective must use base coordinates only")
    rows = [(("norm",), NORM, mm.substitute(0, {ABCD: 1}))]
    meta = [(0, ("norm",), {ABCD: 1}, 1)]
    seen = set()
    for i, m in enumerate(mm.models):
        for desc, row in shannon_rows(m.n):
            red = mm.substitute(i, row)
            red = {p: a for p, a in red.items() if a}
            if not red:
                continue
            g = 0
            for a in red.values():
                g = gcd(g, a)
            key = tuple(sorted((p, a // g) for p, a in red.items()))
            if key in seen:
                continue
            seen.add(key)
            rows.append((desc, GE, dict(key)))
            meta.append((i, desc, row, g))
    if mc:  # Matus-Csirmaz equalities on the shared base (labelled 'mc' in certificates)
        for desc, row in mc_rows():
            red = mm.substitute(0, row)
            if red:
                g = 0
                for a in red.values():
                    g = gcd(g, a)
                rows.append((desc, EQ, {p: a // g for p, a in red.items()}))
                meta.append((0, desc, row, g))
    c = [Fraction(0)] * mm.ncols
    for p, a in mm.substitute(0, obj).items():
        c[p] = Fraction(a)
    return assemble("multi", max(m.n for m in mm.models), [], sym, obj, mm.ncols, rows, c, mm, meta, t0,
                    exchange=exchange, mc=mc)


def base_point(lp, x) -> dict:
    """Base coordinates (mask -> float) of a solution x of a multi-block LP."""
    mm = lp.model
    return {Z: float(sum(a * x[mm.gmap(0, p)] for p, a in mm.models[0].expr[Z].items())) for Z in range(1, 16)}


def joint(programs, threads=1):
    """(value, base point, result, lp) of the joint LP, interior point + crossover."""
    lp = build_multi(programs)
    r = solve(lp, "ipm", threads=threads)
    if r.status != "Optimal":
        raise RuntimeError(f"joint LP status {r.status}")
    return r.value, base_point(lp, r.x), r, lp


def extension_gap(program, hbase: dict, threads=1) -> float:
    """min s s.t. the program's reduced LP (sym) with base coordinates fixed to hbase and every Shannon row
    relaxed by s is feasible. s > ~1e-7: hbase does not extend (the program cuts it off)."""
    mm = MultiModel([program])
    lp = build_multi([program])
    inf = highspy.kHighsInf
    nb = mm.nb
    h = highspy.Highs()
    for k, v in (("output_flag", False), ("threads", threads), ("solver", "ipm"), ("run_crossover", "on")):
        h.setOptionValue(k, v)
    lo = np.full(lp.ncols + 1, -inf)
    up = np.full(lp.ncols + 1, inf)
    for p in range(nb):  # base parameters fixed (orbit representatives under sym)
        lo[p] = up[p] = hbase[mm.models[0].free[p]]
    lo[-1] = 0.0
    cost = np.zeros(lp.ncols + 1)
    cost[-1] = 1.0
    h.addCols(lp.ncols + 1, cost, lo, up, 0, np.zeros(lp.ncols + 1, dtype=np.int32), np.zeros(0, dtype=np.int32),
              np.zeros(0))
    ge = np.flatnonzero(lp.sense == GE)
    starts, idx, val = [], [], []
    for i in ge:
        a, b = lp.indptr[i], lp.indptr[i + 1]
        starts.append(len(idx))
        idx.extend(lp.indices[a:b])
        val.extend(lp.data[a:b])
        idx.append(lp.ncols)
        val.append(1)
    h.addRows(len(ge), np.zeros(len(ge)), np.full(len(ge), inf), len(idx), np.array(starts, dtype=np.int32),
              np.array(idx, dtype=np.int32), np.array(val, dtype=float))
    h.run()
    if h.modelStatusToString(h.getModelStatus()) != "Optimal":
        return float("inf")
    return h.getInfo().objective_function_value


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("programs", nargs="+")
    ap.add_argument("--cert", default=None, help="write the exact certificate to this JSON path")
    a = ap.parse_args()
    lp = build_multi(a.programs)
    r = solve(lp, "ipm")
    print(f"{len(a.programs)} blocks: {lp.nrows} rows x {lp.ncols} cols, value {r.value:.12f} ({r.time:.1f}s)")
    if a.cert:
        from copylp_exact import certify, write_certificate
        cert = certify(lp, res=r)
        print(f"exact bound {cert.bound}, optimum proved {cert.optimum_proved} -> {write_certificate(cert, a.cert)}")


if __name__ == "__main__":
    main()
