"""End-to-end numerical test: build each extension by the copy-lemma
construction of proof.md section 2, then evaluate every row of the main certificate.
Usage: python -I numerical_check.py MAIN_CERT.json
"""
import json
import sys
import time
from fractions import Fraction

import numpy as np

LET = "abcdefghijklmnop"


def build_extension(p4, steps):
    """P(W=w, X'=x') = P(W=w) * P(X=x' | Y=y), step by step; axis v = variable v."""
    p = p4.copy()
    m = 4
    for st in steps:
        X, Y = sorted(st["X"]), sorted(st["Y"])
        XY = sorted(X + Y)
        other = tuple(a for a in range(m) if a not in XY)
        pXY = p.sum(axis=other) if other else p
        pY = p.sum(axis=tuple(a for a in range(m) if a not in Y))
        pYb = np.asarray(pY).reshape([2 if a in Y else 1 for a in XY])
        safe = np.where(pYb > 0, pYb, 1.0)
        cond = np.where(pYb > 0, pXY / safe, 1.0 / 2 ** len(X))  # arbitrary where P(Y=y)=0
        cin = "".join(LET[a] if a in Y else LET[m + X.index(a)] for a in XY)
        pin = LET[:m]
        p = np.einsum(f"{pin},{cin}->{LET[:m + len(X)]}", p, cond)
        m += len(X)
    return p


def entropies(p):
    """h[mask] for every subset; marginals obtained from a parent marginal by summing one axis."""
    n = p.ndim
    full = (1 << n) - 1
    h = np.zeros(1 << n)
    marg = {full: p}
    for mk in range(full, 0, -1):
        if mk != full:
            v = next(u for u in range(n) if not mk >> u & 1)
            parent = mk | (1 << v)
            pos = bin(parent & ((1 << v) - 1)).count("1")  # axis of v in the parent's array
            marg[mk] = marg[parent].sum(axis=pos)
        q = marg[mk].ravel()
        q = q[q > 0]
        h[mk] = -(q * np.log2(q)).sum()
    return h


def ci_last_two_copies(h, steps):
    """proof.md section 3: the copied base variable a, x (step 5) and y (step 6) are
    conditionally independent given Y_5.  Returns the three CMIs, the total correlation, and I(a;x)."""
    s5, s6 = steps[4], steps[5]
    assert s5["X"] == s6["X"] and len(s5["X"]) == 1
    m5 = 4 + sum(len(s["X"]) for s in steps[:4])
    x, y = m5, m5 + 1
    assert sorted(s6["Y"]) == sorted(s5["Y"] + [x])
    a = s5["X"][0]
    Y = bits(s5["Y"])
    A_, X_, Y_ = 1 << a, 1 << x, 1 << y

    def I(P, Q, Z):
        return h[P | Z] + h[Q | Z] - h[P | Q | Z] - (h[Z] if Z else 0.0)
    tc = h[A_ | Y] + h[X_ | Y] + h[Y_ | Y] - 2 * h[Y] - h[A_ | X_ | Y_ | Y]
    return I(A_, X_, Y), I(A_, Y_, Y), I(X_, Y_, Y), tc, I(A_, X_, 0)


def bits(vs):
    m = 0
    for v in vs:
        m |= 1 << v
    return m


def row_form(r, steps, n):
    """Linear form of a descriptor (FORMAT.md), as {mask: coef}."""
    t = r["type"]
    N = (1 << n) - 1
    terms = []
    if t == "mono":
        terms = [(N, 1), (N ^ (1 << r["i"]), -1)]
    elif t == "cmi":
        K = bits(r["K"]); bi = 1 << r["i"]; bj = 1 << r["j"]
        terms = [(K | bi, 1), (K | bj, 1), (K | bi | bj, -1), (K, -1)]
    else:
        # recompute step data
        m = 4
        for k, st in enumerate(steps):
            X = sorted(st["X"])
            if k == r["step"]:
                break
            m += len(X)
        Ym = bits(st["Y"])
        if t == "copy_id":
            Sp = bits(m + X.index(x) for x in r["S"])
            T = bits(r["T"])
            terms = [(Sp | T, 1), (bits(r["S"]) | T, -1)]
        elif t == "copy_ci":
            Sp, U = bits(r["Sp"]), bits(r["U"])
            terms = [(Sp | Ym | U, 1), (Sp | Ym, -1), (Ym | U, -1), (Ym, 1)]
        else:
            raise ValueError(t)
    d = {}
    for mk, c in terms:
        if mk:
            d[mk] = d.get(mk, 0) + c
    return {k: v for k, v in d.items() if v}


def all_equality_rows(steps):
    """Every (E1), (E2) row of every step, as in proof.md section 2."""
    def subsets(vs):
        out = [0]
        for v in vs:
            out += [s | (1 << v) for s in out]
        return out
    rows = []
    m = 4
    for st in steps:
        X, Y = sorted(st["X"]), sorted(st["Y"])
        Ym = bits(Y)
        cp = {x: m + t for t, x in enumerate(X)}
        for Sm in subsets(X)[1:]:
            Spm = bits(cp[x] for x in X if Sm >> x & 1)
            for T in subsets(Y):
                rows.append({Spm | T: 1, Sm | T: -1})
        for Spm in subsets(range(m, m + len(X)))[1:]:
            for U in subsets([v for v in range(m) if v not in Y]):
                f = {}
                for mk, c in ((Spm | Ym | U, 1), (Spm | Ym, -1), (Ym | U, -1), (Ym, 1)):
                    if mk:
                        f[mk] = f.get(mk, 0) + c
                rows.append(f)
        m += len(X)
    return rows


ING = {0b0011: 1, 0b0101: 1, 0b1001: 1, 0b0110: 1, 0b1010: 1,
       0b0001: -1, 0b0010: -1, 0b1100: -1, 0b0111: -1, 0b1011: -1}


def laws(rng):
    out = []
    for _ in range(16):
        out.append(("dirichlet(1)", rng.dirichlet(np.ones(16))))
    for _ in range(8):
        out.append(("dirichlet(0.1)", rng.dirichlet(0.1 * np.ones(16))))
    for _ in range(12):
        k = int(rng.integers(2, 7))
        p = np.zeros(16)
        p[rng.choice(16, size=k, replace=False)] = rng.dirichlet(np.ones(k))
        out.append((f"sparse support {k}", p))
    a = 0.350457
    p = np.zeros(16)
    # index = A*8 + B*4 + C*2 + D, reshaped to axes (A, B, C, D)
    for bitsstr, w in (("0000", a), ("1111", a), ("0101", 0.5 - a), ("0110", 0.5 - a)):
        p[int(bitsstr, 2)] = w
    out.append(("four-atom a=0.350457", p))
    u = np.zeros(16); u[0] = 1.0
    out.append(("point mass", u))
    return [(lab, q.reshape(2, 2, 2, 2)) for lab, q in out]


def main():
    cert = json.load(open(sys.argv[1], encoding="utf-8"))
    bound = Fraction(cert["bound"])
    blocks = cert["blocks"]
    rows = []
    for e in cert["multipliers"]:
        r = e["row"]
        b = r["block"]
        rows.append((b, r["type"] in ("mono", "cmi"), float(Fraction(e["m"])),
                     row_form(r, blocks[b]["steps"], blocks[b]["n"]), r))
    rng = np.random.default_rng(5403)
    worst_eq = (0.0, None)
    worst_ineq = (0.0, None)
    worst_comb = 0.0
    min_slack = None
    first_fail = None
    worst_alleq = 0.0
    worst_ci = 0.0
    max_unc = 0.0
    t0 = time.perf_counter()
    L = laws(rng)
    for lab, p4 in L:
        hs = []
        for b in blocks:
            p = build_extension(p4, b["steps"])
            assert abs(p.sum() - 1) < 1e-12
            assert np.allclose(p.sum(axis=tuple(range(4, p.ndim))), p4, atol=1e-14)
            hs.append(entropies(p))
        for h in hs[1:]:
            assert np.max(np.abs(h[:16] - hs[0][:16])) < 1e-12, "base entropies differ between blocks"
        if len(blocks[0]["steps"]) >= 6:
            for b, h in zip(blocks, hs):
                vals = ci_last_two_copies(h, b["steps"])
                worst_ci = max(worst_ci, max(abs(v) for v in vals[:4]))
                max_unc = max(max_unc, vals[4])
        for b, h in zip(blocks, hs):
            for f in all_equality_rows(b["steps"]):
                v = abs(sum(c * h[mk] for mk, c in f.items()))
                if v > worst_alleq:
                    worst_alleq = v
        H = hs[0][15]
        ing =sum(c * hs[0][mk] for mk, c in ING.items())
        comb = 0.0
        for b, ineq, m, f, r in rows:
            v = sum(c * hs[b][mk] for mk, c in f.items())
            comb += m * v
            if ineq:
                if -v > worst_ineq[0]:
                    worst_ineq = (-v, (lab, r))
                if v < -1e-9 and first_fail is None:
                    first_fail = (lab, r, v)
            else:
                if abs(v) > worst_eq[0]:
                    worst_eq = (abs(v), (lab, r))
                if abs(v) > 1e-9 and first_fail is None:
                    first_fail = (lab, r, v)
        target = float(bound) * H + ing
        worst_comb = max(worst_comb, abs(comb - target))
        if min_slack is None or comb < min_slack[0]:
            min_slack = (comb, lab)
        score = (-ing / H) if H > 1e-12 else float("nan")
        print(f"{lab:24s} H={H:.6f} Ing={ing:+.6f} score={score:+.6f} combination={comb:.6e} target={target:.6e}")
    print(f"laws tested: {len(L)}; time {time.perf_counter() - t0:.1f} s")
    print(f"largest |equality row|: {worst_eq[0]:.3e} at {worst_eq[1]}")
    print(f"largest violation of an inequality row (max of -row): {worst_ineq[0]:.3e} at {worst_ineq[1]}")
    print(f"largest |row| over ALL (E1),(E2) rows of all steps (not only certificate rows): {worst_alleq:.3e}")
    print(f"largest |combination - (bound*H + Ing)| with bound = {bound}: {worst_comb:.3e}")
    if len(blocks[0]["steps"]) >= 6:
        print(f"conditional independence of a, x, y given Y_5 (proof.md section 3), all blocks: "
              f"max of |I(a;x|Y)|, |I(a;y|Y)|, |I(x;y|Y)|, |total correlation| = {worst_ci:.3e}; "
              f"for contrast, max unconditional I(a;x) = {max_unc:.3e}")
    print(f"smallest combination value: {min_slack}")
    print(f"first failing row (tol 1e-9): {first_fail}")


if __name__ == "__main__":
    main()
