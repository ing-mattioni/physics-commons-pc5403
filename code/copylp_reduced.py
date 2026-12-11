"""copylp_reduced.py - reduced formulation: coordinates eliminated by exact substitution.

Every coordinate h(Z) is written as an integer combination of free parameters:
  * base subsets: own parameter, or (sym) the parameter of the orbit representative min_G(sigma S);
  * step k, Z = S' u Z0 with S' <= X'_k non-empty, Z0 <= W_k:
      Z0 <= Y          -> h(Z) = h(S u Z0)                        (copy_id, k, S, Z0)
      Z0 = Y u U, U!=0 -> h(Z) = h(S u Y) + h(Y u U) - h(Y)       (copy_ci, k, S', U)
      otherwise        -> new free parameter, or (exchange, Z0 <= X u Y) the parameter of the partner
                          S u R' u T if smaller                (copy_ex, k, S, R, T)
This is exactly the solution set of the copy (and sym) equalities, so the LP is equivalent to the simple one.
Shannon rows are substituted, gcd-normalised and deduplicated. A dual certificate of the reduced LP is mapped
back to the full space (equality multipliers by back-substitution) and re-checked exactly there.
"""
from __future__ import annotations

import time
from fractions import Fraction
from math import gcd

from copylp import (ABCD, BASE, EQ, G, GE, NEG_INGLETON, NORM, assemble, check_pages, make_steps, mc_rows,
                    pages_rows, perm_mask, shannon_rows, submasks)


class ReducedModel:
    def __init__(self, program, sym: bool, exchange: bool = False):
        self.steps, self.n = make_steps(program)
        self.sym, self.exchange = sym, exchange
        n = self.n
        expr: list = [None] * (1 << n)
        expr[0] = {}
        free: list[int] = []  # parameter -> mask
        defs: list = []  # (mask, descriptor, full row) in creation order

        def new_param(Z):
            free.append(Z)
            expr[Z] = {len(free) - 1: 1}

        for S in range(1, 1 << BASE):
            rep = min(perm_mask(s, S) for s in G) if sym else S
            if rep == S:
                new_param(S)
            else:
                sigma = next(s for s in G if perm_mask(s, rep) == S)
                expr[S] = expr[rep]
                defs.append((S, ("sym", sigma, rep), {S: 1, rep: -1}))
        for s in self.steps:
            Ym, low = s.Ym, s.Wm
            zs = range(1 << s.m, 1 << (s.m + len(s.X)))
            for Z in zs:  # identities first (ci rows refer to h(S' u Y))
                Z0 = Z & low
                if Z0 & ~Ym == 0:
                    S = s.pre(Z & ~low)
                    expr[Z] = expr[S | Z0]
                    defs.append((Z, ("copy_id", s.k, S, Z0), {Z: 1, S | Z0: -1}))
            for Z in zs:
                Z0, Sp = Z & low, Z & ~low
                if Z0 & ~Ym == 0:
                    continue
                if Z0 & Ym == Ym:
                    S, U = s.pre(Sp), Z0 & ~Ym
                    e: dict = {}
                    for m, a in ((S | Ym, 1), (Z0, 1), (Ym, -1)):
                        for p, b in expr[m].items():
                            e[p] = e.get(p, 0) + a * b
                    expr[Z] = {p: b for p, b in e.items() if b}
                    row = {Z: 1, Sp | Ym: -1, Z0: -1}
                    if Ym:
                        row[Ym] = 1
                    defs.append((Z, ("copy_ci", s.k, Sp, U), row))
                    continue
                if exchange and Z0 & ~(s.Xm | Ym) == 0:
                    # Z = S' u R u T is free; so is its exchange partner S u R' u T, smaller ones come first
                    S, R, T = s.pre(Sp), Z0 & s.Xm, Z0 & Ym
                    P = S | s.img(R) | T
                    if P < Z:
                        expr[Z] = expr[P]
                        defs.append((Z, ("copy_ex", s.k, S, R, T), {Z: 1, P: -1}))
                        continue
                new_param(Z)
        self.expr, self.free, self.defs = expr, free, defs

    def substitute(self, form: dict) -> dict:
        out: dict = {}
        for m, a in form.items():
            for p, b in self.expr[m].items():
                out[p] = out.get(p, 0) + a * b
        return {p: v for p, v in out.items() if v}

    def backsubstitute(self, residual: dict) -> list:
        """residual: full-space form vanishing on the parametrisation. Returns [(mu, descriptor, row)] with
        residual = sum mu*row exactly; raises if the residual does not vanish."""
        R = dict(residual)
        out = []
        for Z, desc, row in reversed(self.defs):
            mu = R.get(Z, 0)
            if mu:
                out.append((Fraction(mu), desc, row))
                for m, a in row.items():
                    v = R.get(m, 0) - mu * a
                    if v:
                        R[m] = v
                    else:
                        R.pop(m, None)
        if R:
            raise ArithmeticError(f"back-substitution leaves a non-zero residual on {len(R)} coordinates")
        return out


def build_reduced(program, sym: bool = False, objective: dict | None = None, exchange: bool = False,
                  mc: bool = False, pages=None):
    t0 = time.perf_counter()
    model = ReducedModel(program, sym, exchange)
    obj = NEG_INGLETON if objective is None else {m: Fraction(a) for m, a in objective.items() if a}
    if any(m >= 1 << model.n for m in obj):
        raise ValueError("objective uses variables outside the program")
    seen: dict = {}
    rows, meta = [(("norm",), NORM, model.substitute({ABCD: 1}))], [(("norm",), {ABCD: 1}, 1)]
    for desc, row in shannon_rows(model.n):
        red = model.substitute(row)
        if not red:
            continue
        g = 0
        for v in red.values():
            g = gcd(g, v)
        key = tuple(sorted((p, v // g) for p, v in red.items()))
        if key in seen:
            continue
        seen[key] = len(rows)
        rows.append((desc, GE, dict(key)))
        meta.append((desc, row, g))
    if pages:  # page-permutation equalities as explicit rows (float experiments; zero rows dropped)
        check_pages(model.steps, pages)
        eq_seen = set()
        for desc, row in pages_rows(pages, model.n):
            red = model.substitute(row)
            if red:
                g = 0
                for v in red.values():
                    g = gcd(g, v)
                key = tuple(sorted((p, v // g) for p, v in red.items()))
                if key in eq_seen or tuple((p, -v) for p, v in key) in eq_seen:
                    continue
                eq_seen.add(key)
                rows.append((desc, EQ, dict(key)))
                meta.append((desc, row, g))
    if mc:  # explicit equality rows on the base parameters (kept as rows, not eliminated)
        for desc, row in mc_rows():
            red = model.substitute(row)
            if red:
                g = 0
                for v in red.values():
                    g = gcd(g, v)
                rows.append((desc, EQ, {p: v // g for p, v in red.items()}))
                meta.append((desc, row, g))
    cred = model.substitute(obj)
    c = [Fraction(0)] * len(model.free)
    for p, a in cred.items():
        c[p] = Fraction(a)
    return assemble("reduced", model.n, program, sym, obj, len(model.free), rows, c, model, meta, t0,
                    exchange=exchange, mc=mc)
