"""copylp.py - copy-lemma linear programs on entropy vectors (simple, full-space formulation).

Conventions
  * variables 0..n-1, base A=0 B=1 C=2 D=3; a subset is a bitmask; column of subset S (S != 0) is S-1.
  * a program is a list of steps (X, Y): X, Y disjoint sets of existing variables, X non-empty.
    The step adds one new variable per x in X, numbered consecutively in increasing order of x.
    Steps are numbered from 0.
  * LP:  maximise c.h  s.t.  h(ABCD) = 1, elemental Shannon rows >= 0, copy equalities, optional sym.
    Default objective c = -Ing.
  * row descriptors (bitmasks inside, lists in JSON):
      ("mono", i)            h(N) - h(N-i)                                   >= 0
      ("cmi", i, j, K)       h(iK) + h(jK) - h(ijK) - h(K)                   >= 0
      ("copy_id", k, S, T)   h(S' u T) - h(S u T)                             = 0   S <= X_k non-empty, T <= Y_k
      ("copy_ci", k, Sp, U)  h(Sp u Y u U) - h(Sp u Y) - h(Y u U) + h(Y)      = 0   Sp <= X'_k non-empty, U <= W_k - Y_k non-empty
      ("copy_ex", k, S, R, T) h(S' u R u T) - h(S u R' u T)                   = 0   optional (exchange): S, R <= X_k, T <= Y_k
      ("sym", sigma, S)      h(sigma S) - h(S)                                = 0   S <= ABCD, sigma in G
      ("mc", kind[, i])      optional: h(N)-h(N-i), I(C;D), I(A;B|CD)          = 0   Matus-Csirmaz, not Shannon/copy
      ("norm",)              h(ABCD)                                          = 1
  * certificate identity: bound * h(ABCD) - c.h = sum_r m_r * row_r(h), m_r >= 0 on ">= 0" rows.

Program syntax: "CD|AB; A,4|B" (X|Y, copies by index) or literature "rs=bd:ac; t=c:abs" (F=X:Z).
CLI example:  python copylp.py --program "rs=bd:ac; t=c:abs; u=b:acrst" --sym --method ipm --cert
"""
from __future__ import annotations

import argparse
import time
from dataclasses import dataclass, field
from fractions import Fraction
from pathlib import Path

import highspy
import numpy as np
import scipy.sparse as sps

BASE = 4
ABCD = 0b1111
NAMES = "ABCD"
G = ((0, 1, 2, 3), (1, 0, 2, 3), (0, 1, 3, 2), (1, 0, 3, 2))  # sigma[i] = image of variable i
GE, EQ, NORM = 0, 1, 2
HERE = Path(__file__).resolve().parent
# the checker sits beside the code in the working tree and one level up in the published package
VERIFIER = next((d / "verify_certificate.py" for d in (HERE, HERE.parent) if (d / "verify_certificate.py").is_file()),
                HERE / "verify_certificate.py")
# outputs: the project's work folder if present, otherwise ../output next to the code
OUTDIR = HERE.parent / "02_lavorazione" if (HERE.parent / "02_lavorazione").is_dir() else HERE.parent / "output"


# ---------------------------------------------------------------- subsets
def mask(items) -> int:
    m = 0
    for i in items:
        m |= 1 << i
    return m


def members(m: int) -> list[int]:
    return [i for i in range(m.bit_length()) if m >> i & 1]


def submasks(m: int):
    """All submasks of m (including 0 and m), ascending."""
    s = 0
    while True:
        yield s
        if s == m:
            return
        s = (s - m) & m


def perm_mask(perm, m: int) -> int:
    return mask(perm[i] for i in members(m))


# ---------------------------------------------------------------- programs
@dataclass(frozen=True)
class Step:
    k: int
    m: int  # variables existing before the step: W = {0..m-1}
    X: tuple
    Y: tuple
    new: tuple  # new[t] is the copy of X[t]

    @property
    def Xm(self):
        return mask(self.X)

    @property
    def Ym(self):
        return mask(self.Y)

    @property
    def newm(self):
        return mask(self.new)

    @property
    def Wm(self):
        return (1 << self.m) - 1

    def img(self, S: int) -> int:
        return mask(self.new[t] for t, x in enumerate(self.X) if S >> x & 1)

    def pre(self, Sp: int) -> int:
        return mask(self.X[t] for t, v in enumerate(self.new) if Sp >> v & 1)


def _parse_set(txt: str) -> list[int]:
    txt = txt.strip()
    if not txt:
        return []
    if "," in txt or " " in txt:
        toks = [t for t in txt.replace(",", " ").split() if t]
    elif all(ch in NAMES for ch in txt):
        toks = list(txt)
    else:
        toks = [txt]
    return [NAMES.index(t) if t in NAMES else int(t) for t in toks]


NEW_NAMES = "rstuvwxyzefghijklmnopq"


def parse_lit(text: str) -> list[tuple[tuple, tuple]]:
    """Literature notation 'rs=bd:ac; t=c:abs': F=X:Z copies X into the new letters F over Z.
    Base a,b,c,d = 0..3; F[t] is the copy of X[t] (our numbering: m + rank of X[t] in sorted X)."""
    names = {ch: i for i, ch in enumerate("abcd")}
    m, out = BASE, []
    for part in text.lower().split(";"):
        if not part.strip():
            continue
        F, rest = part.split("=")
        X, Z = rest.split(":")
        F, X, Z = F.strip(), X.strip(), Z.strip()
        if len(F) != len(X) or any(f in names for f in F):
            raise ValueError(f"bad step {part!r}")
        Xi, Zi = [names[ch] for ch in X], [names[ch] for ch in Z]
        order = sorted(Xi)
        for f, x in zip(F, Xi):
            names[f] = m + order.index(x)
        out.append((tuple(Xi), tuple(Zi)))
        m += len(Xi)
    return out


def format_lit(program) -> str:
    """Our program in literature notation, new variables named r, s, t, ... in order."""
    steps, _ = make_steps(program)
    name = {i: ch for i, ch in enumerate("abcd")}
    out = []
    for s in steps:
        for t, v in enumerate(s.new):
            name[v] = NEW_NAMES[v - BASE]
        out.append("".join(name[v] for v in s.new) + "=" + "".join(name[x] for x in s.X) + ":"
                   + "".join(name[y] for y in s.Y))
    return "; ".join(out)


def parse_program(program) -> list[tuple[tuple, tuple]]:
    """Accept 'CD|AB; A,4|B', literature 'rs=bd:ac; t=c:abs', or a list of (X, Y) index pairs."""
    if isinstance(program, str) and "=" in program:
        return parse_lit(program)
    if isinstance(program, str):
        out = []
        for part in program.split(";"):
            if part.strip():
                x, y = part.split("|")
                out.append((_parse_set(x), _parse_set(y)))
        program = out
    return [(tuple(x), tuple(y)) for x, y in program]


def make_steps(program) -> tuple[list[Step], int]:
    steps, m = [], BASE
    for k, (X, Y) in enumerate(parse_program(program)):
        if len(set(X)) != len(X) or len(set(Y)) != len(Y):
            raise ValueError(f"step {k}: repeated variable")
        X, Y = tuple(sorted(X)), tuple(sorted(Y))
        if not X:
            raise ValueError(f"step {k}: X empty")
        if set(X) & set(Y):
            raise ValueError(f"step {k}: X and Y not disjoint")
        if any(not 0 <= v < m for v in X + Y):
            raise ValueError(f"step {k}: variable out of range (W has {m} variables)")
        steps.append(Step(k, m, X, Y, tuple(range(m, m + len(X)))))
        m += len(X)
    return steps, m


def var_name(i: int) -> str:
    return NAMES[i] if i < BASE else str(i)


def format_program(program) -> str:
    def fs(s):
        names = [var_name(i) for i in s]
        return "".join(names) if all(len(x) == 1 and x in NAMES for x in names) else ",".join(names)
    return "; ".join(f"{fs(X)}|{fs(Y)}" for X, Y in parse_program(program)) or "(none)"


def program_json(program) -> list[dict]:
    return [{"X": list(X), "Y": list(Y)} for X, Y in parse_program(program)]


def relabel(program, sigma) -> tuple:
    """Image of a program under a permutation sigma of the base variables (copies follow their originals)."""
    perm, m, out = list(sigma), BASE, []
    for X, Y in parse_program(program):
        X2 = sorted(perm[x] for x in X)
        Y2 = tuple(sorted(perm[y] for y in Y))
        for x in sorted(X):  # copy of x (index m + rank of x in X) -> m + rank of perm[x] in X2
            perm.append(m + X2.index(perm[x]))
        out.append((tuple(X2), Y2))
        m += len(X)
    return tuple(out)


def canonical(program) -> tuple:
    """Representative of the orbit of a program under G (minimum over the four relabellings)."""
    return min(relabel(program, s) for s in G)


# ---------------------------------------------------------------- linear forms (dict mask -> Fraction)
def form_add(acc: dict, m: int, coef) -> None:
    if m == 0 or coef == 0:
        return
    v = acc.get(m, 0) + coef
    if v:
        acc[m] = v
    else:
        acc.pop(m, None)


def lin(*terms) -> dict:
    """lin((coef, form), ...) -> sum of coef*form."""
    out: dict = {}
    for coef, f in terms:
        for m, a in f.items():
            form_add(out, m, Fraction(coef) * a)
    return out


def mi(X: int, Y: int, Z: int = 0) -> dict:
    """I(X;Y|Z) = h(XZ) + h(YZ) - h(XYZ) - h(Z)."""
    out: dict = {}
    for m, a in ((X | Z, 1), (Y | Z, 1), (X | Y | Z, -1), (Z, -1)):
        form_add(out, m, Fraction(a))
    return out


A_, B_, C_, D_ = 1, 2, 4, 8
INGLETON = {A_ | B_: 1, A_ | C_: 1, A_ | D_: 1, B_ | C_: 1, B_ | D_: 1,
            A_: -1, B_: -1, C_ | D_: -1, A_ | B_ | C_: -1, A_ | B_ | D_: -1}
INGLETON = {m: Fraction(a) for m, a in INGLETON.items()}
NEG_INGLETON = {m: -a for m, a in INGLETON.items()}
# Zhang-Yeung: ZY(h) >= 0  <=>  2 I(C;D) <= I(A;B) + I(A;CD) + 3 I(C;D|A) + I(C;D|B)
ZHANG_YEUNG = lin((1, mi(A_, B_)), (1, mi(A_, C_ | D_)), (3, mi(C_, D_, A_)), (1, mi(C_, D_, B_)), (-2, mi(C_, D_)))


def form_str(f: dict) -> str:
    return " ".join(f"{'+' if a > 0 else '-'}{abs(a)}*h({''.join(var_name(i) for i in members(m))})"
                    for m, a in sorted(f.items()))


# ---------------------------------------------------------------- rows
def shannon_rows(n: int):
    N = (1 << n) - 1
    for i in range(n):
        yield ("mono", i), {N: 1, N ^ (1 << i): -1}
    for i in range(n):
        for j in range(i + 1, n):
            bi, bj = 1 << i, 1 << j
            for K in submasks(N ^ bi ^ bj):
                row = {K | bi: 1, K | bj: 1, K | bi | bj: -1}
                if K:
                    row[K] = -1
                yield ("cmi", i, j, K), row


def copy_rows(steps: list[Step]):
    for s in steps:
        Ym, rest = s.Ym, s.Wm & ~s.Ym
        for S in submasks(s.Xm):
            if S:
                Sp = s.img(S)
                for T in submasks(Ym):
                    yield ("copy_id", s.k, S, T), {Sp | T: 1, S | T: -1}
        for Sp in submasks(s.newm):
            if not Sp:
                continue
            for U in submasks(rest):
                if not U:
                    continue
                row: dict = {}
                for m, a in ((Sp | Ym | U, 1), (Sp | Ym, -1), (Ym | U, -1), (Ym, 1)):
                    form_add(row, m, a)
                yield ("copy_ci", s.k, Sp, U), row


def exchange_rows(steps: list[Step]):
    """(C3) h(S' u R u T) - h(S u R' u T) = 0 for S, R <= X_k non-empty, S != R, T <= Y_k
    (X and its copy are exchangeable given Y). One row per unordered pair {S, R}."""
    for s in steps:
        for S in submasks(s.Xm):
            for R in submasks(s.Xm):
                if S and R and S < R:
                    for T in submasks(s.Ym):
                        yield ("copy_ex", s.k, S, R, T), {s.img(S) | R | T: 1, S | s.img(R) | T: -1}


def sym_rows():
    """h(sigma S) - h(S) = 0, one row per unordered pair {S, sigma S} with S != sigma S."""
    for sigma in G[1:]:
        for S in range(1, 16):
            T = perm_mask(sigma, S)
            if S < T:
                yield ("sym", sigma, S), {T: 1, S: -1}


def mc_rows():
    """Optional 'mc' equalities on the base (Matus-Csirmaz, Entropy region and convolution, Thms 1, 4, 5):
    tightness h(N) = h(N - i), I(C;D) = 0, I(A;B|CD) = 0. Not Shannon + copy lemma: labelled separately."""
    for i in range(BASE):
        yield ("mc", "tight", i), {ABCD: 1, ABCD ^ (1 << i): -1}
    yield ("mc", "icd"), {C_: 1, D_: 1, C_ | D_: -1}
    yield ("mc", "iab_cd"), {A_ | C_ | D_: 1, B_ | C_ | D_: 1, ABCD: -1, C_ | D_: -1}


def check_pages(steps: list[Step], pages) -> None:
    """The page variables must be created by the LAST len(pages) steps, each copying the same single variable
    a over Z, Z + p1, Z + p1 + p2, ... (p_i = pages[i-1]). Then the law is p(old) q(p1|Z) q(p2|Z) ... with
    q = p(a|Z), symmetric in the pages. Raises ValueError otherwise."""
    pages = list(pages)
    k = len(pages)
    if k < 2 or len(steps) < k:
        raise ValueError("pages: need at least two page steps")
    tail = steps[-k:]
    a, Z = tail[0].X, set(tail[0].Y)
    for i, s in enumerate(tail):
        if len(s.X) != 1 or s.X != a or s.new != (pages[i],) or set(s.Y) != Z | set(pages[:i]):
            raise ValueError(f"pages: step {s.k} is not 'copy {a} over Z + previous pages'")


def pages_rows(pages, n: int):
    """Optional 'pages' equalities (float experiments only; no certificate support): for page variables
    created by consecutive steps copying the same variable over Z, Z+x, Z+x+y, ... the joint law is invariant
    under permutations of the pages, so h(pi S) = h(S) for every set S and every transposition pi of two
    consecutive pages (they generate all permutations). One row per unordered pair {S, pi S}."""
    pages = list(pages)
    for a, b in zip(pages, pages[1:]):
        perm = list(range(n))
        perm[a], perm[b] = b, a
        for S in range(1, 1 << n):
            T = perm_mask(perm, S)
            if S < T:
                yield ("pages", (a, b), S), {T: 1, S: -1}


def sym_rep(S: int) -> int:
    return min(perm_mask(s, S) for s in G)


# ---------------------------------------------------------------- LP container
@dataclass
class LP:
    kind: str  # "simple" or "reduced"
    n: int
    program: list
    sym: bool
    objective: dict  # maximised form, mask -> Fraction (full space)
    ncols: int
    rows: list  # descriptors
    sense: np.ndarray
    indptr: np.ndarray
    indices: np.ndarray
    data: np.ndarray  # int64
    c: list  # Fraction per column
    build_time: float = 0.0
    model: object = None  # ReducedModel for kind == "reduced"
    rowmeta: list = field(default_factory=list)  # reduced: (descriptor, full row dict, scale) per row
    exchange: bool = False  # (C3) exchange equalities included
    mc: bool = False  # Matus-Csirmaz equalities on the base included

    @property
    def nrows(self):
        return len(self.rows)

    def row(self, i: int) -> dict:
        a, b = self.indptr[i], self.indptr[i + 1]
        return {int(j): int(v) for j, v in zip(self.indices[a:b], self.data[a:b])}

    def matrix(self):
        return sps.csr_matrix((self.data.astype(float), self.indices, self.indptr), shape=(self.nrows, self.ncols))


def assemble(kind, n, program, sym, objective, ncols, rows, c, model=None, rowmeta=None, t0=None,
             exchange=False, mc=False) -> LP:
    """rows: list of (descriptor, sense, {col: int})."""
    indptr, indices, data, descs, sense = [0], [], [], [], []
    for desc, sn, row in rows:
        for j in sorted(row):
            indices.append(j)
            data.append(row[j])
        indptr.append(len(indices))
        descs.append(desc)
        sense.append(sn)
    return LP(kind, n, parse_program(program), sym, objective, ncols, descs, np.array(sense, dtype=np.int8),
              np.array(indptr, dtype=np.int64), np.array(indices, dtype=np.int32), np.array(data, dtype=np.int64),
              c, 0.0 if t0 is None else time.perf_counter() - t0, model, rowmeta or [], bool(exchange), bool(mc))


def build_simple(program, sym: bool = False, objective: dict | None = None, exchange: bool = False,
                 mc: bool = False, pages=None) -> LP:
    t0 = time.perf_counter()
    steps, n = make_steps(program)
    obj = NEG_INGLETON if objective is None else {m: Fraction(a) for m, a in objective.items() if a}
    if any(m >= 1 << n for m in obj):
        raise ValueError("objective uses variables outside the program")
    col = lambda d: {m - 1: a for m, a in d.items()}  # noqa: E731
    rows = [(("norm",), NORM, {ABCD - 1: 1})]
    rows += [(d, GE, col(r)) for d, r in shannon_rows(n)]
    rows += [(d, EQ, col(r)) for d, r in copy_rows(steps)]
    if exchange:
        rows += [(d, EQ, col(r)) for d, r in exchange_rows(steps)]
    if sym:
        rows += [(d, EQ, col(r)) for d, r in sym_rows()]
    if mc:
        rows += [(d, EQ, col(r)) for d, r in mc_rows()]
    if pages:
        check_pages(steps, pages)
        rows += [(d, EQ, col(r)) for d, r in pages_rows(pages, n)]
    ncols = (1 << n) - 1
    c = [Fraction(0)] * ncols
    for m, a in obj.items():
        c[m - 1] = Fraction(a)
    return assemble("simple", n, program, sym, obj, ncols, rows, c, t0=t0, exchange=exchange, mc=mc)


def build(program, sym=False, objective=None, formulation="simple", exchange=False, mc=False, pages=None) -> LP:
    if formulation == "simple":
        return build_simple(program, sym, objective, exchange, mc, pages)
    from copylp_reduced import build_reduced
    return build_reduced(program, sym, objective, exchange, mc, pages)


# ---------------------------------------------------------------- solving
@dataclass
class Result:
    status: str
    value: float
    x: np.ndarray
    y: np.ndarray  # HiGHS row duals (c = A^T y at optimum, free columns)
    row_status: np.ndarray
    col_status: np.ndarray
    time: float
    method: str

    def multipliers(self, lp: LP):
        """Float multipliers in certificate convention: m_r = -y_r (m_r >= 0 on '>=' rows); bound = y_norm."""
        return -self.y, float(sum(self.y[i] for i in range(lp.nrows) if lp.sense[i] == NORM))


def solve(lp: LP, method: str = "simplex", threads: int = 1, crossover: bool = True,
          time_limit: float | None = None, options: dict | None = None, basis=None) -> Result:
    inf = highspy.kHighsInf
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", int(threads))
    h.setOptionValue("random_seed", 0)
    if method == "simplex":
        h.setOptionValue("solver", "simplex")
    elif method == "ipm":
        h.setOptionValue("solver", "ipm")
        h.setOptionValue("run_crossover", "on" if crossover else "off")
    else:
        raise ValueError(method)
    if time_limit:
        h.setOptionValue("time_limit", float(time_limit))
    for k, v in (options or {}).items():
        h.setOptionValue(k, v)
    hl = highspy.HighsLp()
    hl.num_col_, hl.num_row_ = lp.ncols, lp.nrows
    hl.col_cost_ = np.array([float(a) for a in lp.c])
    hl.col_lower_ = np.full(lp.ncols, -inf)
    hl.col_upper_ = np.full(lp.ncols, inf)
    lo = np.where(lp.sense == NORM, 1.0, 0.0)
    hl.row_lower_ = lo
    hl.row_upper_ = np.where(lp.sense == GE, inf, lo)
    hl.sense_ = highspy.ObjSense.kMaximize
    am = hl.a_matrix_
    am.format_ = highspy.MatrixFormat.kRowwise
    am.num_col_, am.num_row_ = lp.ncols, lp.nrows
    am.start_, am.index_, am.value_ = lp.indptr.astype(np.int32), lp.indices, lp.data.astype(float)
    h.passModel(hl)
    if basis is not None:
        h.setBasis(basis)
    t0 = time.perf_counter()
    h.run()
    dt = time.perf_counter() - t0
    status = h.modelStatusToString(h.getModelStatus())
    sol, bas = h.getSolution(), h.getBasis()
    rs = np.array([s.value for s in bas.row_status], dtype=np.int8) if bas.valid else None
    cs = np.array([s.value for s in bas.col_status], dtype=np.int8) if bas.valid else None
    res = Result(status, h.getInfo().objective_function_value, np.array(sol.col_value), np.array(sol.row_dual),
                 rs, cs, dt, method)
    res._basis = bas if bas.valid else None
    return res


def subset_lp(lp: LP, keep: list) -> LP:
    """Same LP with only the rows in `keep` (in that order)."""
    rows = [(lp.rows[i], int(lp.sense[i]), lp.row(i)) for i in keep]
    meta = [lp.rowmeta[i] for i in keep] if lp.rowmeta else None
    sub = assemble(lp.kind, lp.n, lp.program, lp.sym, lp.objective, lp.ncols, rows, lp.c, lp.model, meta,
                   exchange=lp.exchange, mc=lp.mc)
    sub.build_time = lp.build_time
    return sub


def solve_lazy(lp: LP, threads: int = 1, tol: float = 1e-9, time_limit: float | None = None):
    """Row generation on the '>=' rows (equalities always kept), dual simplex with warm starts.
    Columns get the box 0 <= h(Z) <= n (implied by the constraints) while the subset is small; the box is
    removed at the end and, if the subset LP is unbounded, rows violated by the ray are added.
    Returns (sub, result): sub = subset LP whose optimum violates no row of lp, so its value is the LP value
    and its certificate (a subset of lp's rows) is a certificate for lp."""
    t0 = time.perf_counter()
    inf = highspy.kHighsInf
    A = lp.matrix()
    ge = lp.sense == GE
    sizes = {lp.n - 2, 0}
    init = [i for i in range(lp.nrows) if not ge[i] or lp.rows[i][0] == "mono"
            or (lp.rows[i][0] == "cmi" and bin(lp.rows[i][3]).count("1") in sizes)]
    in_model = np.zeros(lp.nrows, dtype=bool)
    order: list[int] = []
    h = highspy.Highs()
    for k, v in (("output_flag", False), ("threads", int(threads)), ("random_seed", 0), ("presolve", "off"),
                 ("solver", "simplex")):
        h.setOptionValue(k, v)
    if time_limit:
        h.setOptionValue("time_limit", float(time_limit))
    cost = np.array([float(a) for a in lp.c])
    h.addCols(lp.ncols, cost, np.zeros(lp.ncols), np.full(lp.ncols, float(lp.n)), 0,
              np.zeros(lp.ncols, dtype=np.int32), np.zeros(0, dtype=np.int32), np.zeros(0))
    h.changeObjectiveSense(highspy.ObjSense.kMaximize)
    lo_all = np.where(lp.sense == NORM, 1.0, 0.0)
    up_all = np.where(lp.sense == GE, inf, lo_all)

    def add(rows):
        rows = [int(i) for i in rows]
        starts, idx, val = [], [], []
        for i in rows:
            a, b = lp.indptr[i], lp.indptr[i + 1]
            starts.append(len(idx))
            idx.extend(lp.indices[a:b])
            val.extend(lp.data[a:b])
        h.addRows(len(rows), lo_all[rows], up_all[rows], len(idx), np.array(starts, dtype=np.int32),
                  np.array(idx, dtype=np.int32), np.array(val, dtype=float))
        in_model[rows] = True
        order.extend(rows)

    add(init)
    boxed, rounds, cap = True, 0, max(500, lp.ncols)
    while True:
        rounds += 1
        h.run()
        st = h.modelStatusToString(h.getModelStatus())
        if st == "Optimal":
            x = np.array(h.getSolution().col_value)
            act = A @ x
            viol = np.flatnonzero(ge & ~in_model & (act < -tol))
            if viol.size:
                add(viol[np.argsort(act[viol])][:cap])
                continue
            if boxed:
                boxed = False
                h.changeColsBounds(lp.ncols, np.arange(lp.ncols, dtype=np.int32), np.full(lp.ncols, -inf),
                                   np.full(lp.ncols, inf))
                continue
            break
        if not boxed and st in ("Unbounded", "Primal infeasible or unbounded"):
            _, has_ray, ray = h.getPrimalRay()
            act = A @ np.array(ray) if has_ray else None
            viol = np.flatnonzero(ge & ~in_model & (act < -tol * max(1.0, np.abs(ray).max()))) if has_ray else []
            add(viol[np.argsort(act[viol])][:cap] if len(viol) else np.flatnonzero(ge & ~in_model))
            boxed = True
            h.changeColsBounds(lp.ncols, np.arange(lp.ncols, dtype=np.int32), np.zeros(lp.ncols),
                               np.full(lp.ncols, float(lp.n)))
            continue
        raise RuntimeError(f"row generation stopped with status {st}")
    sub = subset_lp(lp, order)
    sol, bas = h.getSolution(), h.getBasis()
    res = Result(st, h.getInfo().objective_function_value, np.array(sol.col_value), np.array(sol.row_dual),
                 np.array([s.value for s in bas.row_status], dtype=np.int8),
                 np.array([s.value for s in bas.col_status], dtype=np.int8), time.perf_counter() - t0, "lazy")
    res._basis = bas
    res.rounds = rounds
    return sub, res


def lp_value(program, sym=False, objective=None, formulation="simple", method="simplex", exchange=False,
             mc=False, pages=None, **kw) -> float:
    lp = build(program, sym, objective, formulation, exchange, mc, pages)
    if method == "lazy":
        return solve_lazy(lp, **kw)[1].value
    r = solve(lp, method, **kw)
    if r.status != "Optimal":
        raise RuntimeError(f"LP status {r.status}")
    return r.value


def implied(program, form: dict, sym=False, formulation="reduced", **kw) -> float:
    """Max of -form(h) with h(ABCD)=1; value <= ~0 means form(h) >= 0 is implied."""
    return lp_value(program, sym, {m: -a for m, a in form.items()}, formulation, **kw)


def guess_fraction(x: float, tol: float = 1e-9, qmax: int = 10**7) -> Fraction:
    """First continued-fraction convergent within tol of x."""
    a, h0, h1, k0, k1, r = None, 0, 1, 1, 0, x
    best = Fraction(round(x))
    for _ in range(40):
        a = int(np.floor(r))
        h0, h1 = h1, a * h1 + h0
        k0, k1 = k1, a * k1 + k0
        if k1 > qmax:
            break
        best = Fraction(h1, k1)
        if abs(float(best) - x) <= tol or r == a:
            break
        r = 1.0 / (r - a)
    return best


# ---------------------------------------------------------------- CLI
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--program", default="", help='"CD|AB; A,4|B" or "rs=bd:ac; t=c:abs" (empty = Shannon only)')
    ap.add_argument("--sym", action="store_true")
    ap.add_argument("--exchange", action="store_true", help="add the (C3) exchange equalities")
    ap.add_argument("--mc", action="store_true",
                    help="add the Matus-Csirmaz base equalities (tightness, I(C;D)=0, I(A;B|CD)=0)")
    ap.add_argument("--pages", default="",
                    help="page variables, e.g. 'x,y' (letters as in the literature notation, or indices): adds "
                         "the page-permutation equalities; float only, no certificate")
    ap.add_argument("--formulation", choices=["simple", "reduced"], default="reduced")
    ap.add_argument("--method", choices=["simplex", "ipm", "lazy"], default="ipm",
                    help="ipm = interior point + crossover; lazy = row generation with dual simplex")
    ap.add_argument("--objective", choices=["ingleton", "zy"], default="ingleton",
                    help="ingleton: maximise -Ing; zy: maximise the Zhang-Yeung violation")
    ap.add_argument("--cert", nargs="?", const="", default=None,
                    help="write exact certificate JSON (optional path; default in 02_lavorazione/certificati)")
    a = ap.parse_args(argv)
    obj = None if a.objective == "ingleton" else {m: -v for m, v in ZHANG_YEUNG.items()}
    pages = [int(t) if t.isdigit() else ("abcd" + NEW_NAMES).index(t) for t in a.pages.replace(",", " ").split()]
    if pages and a.cert is not None:
        ap.error("--pages has no certificate support")
    lp = build(a.program, a.sym, obj, a.formulation, a.exchange, a.mc, pages)
    print(f"program {format_program(a.program)}  [{format_lit(a.program)}]  n={lp.n}  sym={a.sym}  "
          f"exchange={a.exchange}  mc={a.mc}  {a.formulation}: {lp.nrows} rows x {lp.ncols} cols, "
          f"build {lp.build_time:.2f}s")
    if a.method == "lazy":
        sub, r = solve_lazy(lp)
        print(f"lazy: {sub.nrows} rows kept, {r.rounds} rounds")
    else:
        sub, r = lp, solve(lp, a.method)
    print(f"{a.method}: {r.status}  value {r.value:.12f}  ~ {guess_fraction(r.value)}  ({r.time:.2f}s)")
    if a.cert is not None:
        from copylp_exact import certify, write_certificate
        cert = certify(sub, res=r, full=lp if sub is not lp else None)
        path = write_certificate(cert, a.cert or None)
        print(f"exact bound {cert.bound}  optimum proved: {cert.optimum_proved}  ({cert.time:.1f}s) -> {path}")


if __name__ == "__main__":
    main()
