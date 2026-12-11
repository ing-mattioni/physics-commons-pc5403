"""Independent exact checker for the Ingleton-score certificates (copy-lemma + Shannon).

Written from proof.md and certificates/FORMAT.md only (standard library only).
Usage:
  python -I independent_check.py MAIN_CERT.json SYM_CERT.json [--steps K]
K = number of rows of the proof.md section 3 table to use (5: the 11/72 program,
6: the 185/1212 program). Without --steps, K is chosen from the bound in MAIN_CERT.
"""
import copy
import json
import re
import sys
import time
from fractions import Fraction
from math import lcm

NUM_RE = re.compile(r"-?[0-9]+(/[0-9]+)?")


class Bad(Exception):
    pass


def parse_num(s):
    if not isinstance(s, str) or not NUM_RE.fullmatch(s):
        raise Bad(f"bad number {s!r}")
    if "/" in s:
        p, q = s.split("/")
        if int(q) == 0:
            raise Bad(f"zero denominator {s!r}")
        return Fraction(int(p), int(q))
    return Fraction(int(s))


def _nodup(pairs):
    d = {}
    for k, v in pairs:
        if k in d:
            raise Bad(f"repeated key {k!r}")
        d[k] = v
    return d


def load(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f, object_pairs_hook=_nodup)


# ---------------------------------------------------------------- group, tables of proof.md section 3
G = [[0, 1, 2, 3], [1, 0, 2, 3], [0, 1, 3, 2], [1, 0, 3, 2]]  # id, A<->B, C<->D, both
BASE_NAMES = "ABCD"
# first table of proof.md section 3: (new variables, copies of, over Y)
TABLE = [("rs", "BD", "AC"), ("tu", "CD", "ABs"), ("v", "B", "ACrst"),
         ("w", "B", "Crstv"), ("x", "A", "BCtvw"), ("y", "A", "BCtvwx")]
NEW_ORDER = "rstuvwxy"   # proof.md: r, ..., y = 4, ..., 11 (identity program)
BOUND_TO_STEPS = {Fraction(11, 72): 5, Fraction(185, 1212): 6}
# second table of proof.md section 3, transcribed: block -> [(new, copied, over)]
WRITTEN = [
    [("4,5", "B,D", "A,C"), ("6,7", "C,D", "A,B,5"), ("8", "B", "A,C,4,5,6"), ("9", "B", "C,4,5,6,8"), ("10", "A", "B,C,6,8,9"), ("11", "A", "B,C,6,8,9,10")],
    [("4,5", "A,D", "B,C"), ("6,7", "C,D", "A,B,5"), ("8", "A", "B,C,4,5,6"), ("9", "A", "C,4,5,6,8"), ("10", "B", "A,C,6,8,9"), ("11", "B", "A,C,6,8,9,10")],
    [("4,5", "B,C", "A,D"), ("6,7", "C,D", "A,B,5"), ("8", "B", "A,D,4,5,7"), ("9", "B", "D,4,5,7,8"), ("10", "A", "B,D,7,8,9"), ("11", "A", "B,D,7,8,9,10")],
    [("4,5", "A,C", "B,D"), ("6,7", "C,D", "A,B,5"), ("8", "A", "B,D,4,5,7"), ("9", "A", "D,4,5,7,8"), ("10", "B", "A,D,7,8,9"), ("11", "B", "A,D,7,8,9,10")],
]


def derive_program(tau, K):
    """Program tau(P) (first K steps) in FORMAT numbering; also the map name -> variable number."""
    phi = {BASE_NAMES[i]: tau[i] for i in range(4)}
    m = 4
    steps = []
    for new, cop, over in TABLE[:K]:
        xs = [phi[c] for c in cop]
        assert len(set(xs)) == len(xs)
        order = sorted(xs)
        for nm, c in zip(new, cop):
            phi[nm] = m + order.index(phi[c])  # t-th new var = copy of t-th smallest of X
        steps.append({"X": order, "Y": sorted(phi[y] for y in over)})
        m += len(new)
    return steps, phi


def parse_written(block_rows, K):
    """Steps from the written-out table; checks that new numbers are consecutive and paired per FORMAT."""
    def val(tok):
        return BASE_NAMES.index(tok) if tok in BASE_NAMES else int(tok)
    m = 4
    steps = []
    for new, cop, over in block_rows[:K]:
        nw = [int(t) for t in new.split(",")]
        cp = [val(t) for t in cop.split(",")]
        if nw != list(range(m, m + len(nw))):
            raise Bad(f"written table: new variables {nw} not numbered {m}..")
        if cp != sorted(cp):
            raise Bad(f"written table: copy pairing {nw} <- {cp} contradicts the FORMAT ordering")
        steps.append({"X": cp, "Y": sorted(val(t) for t in over.split(","))})
        m += len(nw)
    return steps


# ---------------------------------------------------------------- helpers
def bits(vs):
    m = 0
    for v in vs:
        m |= 1 << v
    return m


def subsets(vs):
    vs = list(vs)
    out = [0]
    for v in vs:
        out += [s | (1 << v) for s in out]
    return out


def form(terms):
    d = {}
    for mk, c in terms:
        if mk == 0:
            continue  # h(empty) = 0
        d[mk] = d.get(mk, 0) + c
    return {k: v for k, v in d.items() if v != 0}


def canon(d):
    return tuple(sorted(d.items()))


def canon_eq(d):
    """Canonical up to sign; returns (key, sign) with form == sign * key."""
    t = canon(d)
    if t and t[0][1] < 0:
        return tuple((k, -v) for k, v in t), -1
    return t, 1


def is_int(x):
    return isinstance(x, int) and not isinstance(x, bool)


def int_set(x, what):
    if not isinstance(x, list) or not all(is_int(v) for v in x):
        raise Bad(f"{what} is not a list of integers: {x!r}")
    if len(set(x)) != len(x):
        raise Bad(f"{what} has repeated elements: {x!r}")
    return x


class Program:
    def __init__(self, steps, n_declared):
        if not isinstance(steps, list):
            raise Bad("steps not a list")
        self.steps = []
        m = 4
        for k, st in enumerate(steps):
            X = int_set(st["X"], f"X_{k}")
            Y = int_set(st["Y"], f"Y_{k}")
            if not X:
                raise Bad(f"X_{k} empty")
            if any(v < 0 or v >= m for v in X + Y):
                raise Bad(f"step {k}: X or Y not inside W_k = 0..{m-1}")
            if set(X) & set(Y):
                raise Bad(f"step {k}: X and Y intersect")
            Xs = sorted(X)
            cp = {x: m + t for t, x in enumerate(Xs)}
            self.steps.append(dict(X=Xs, Y=sorted(Y), m=m, created=list(range(m, m + len(Xs))), copy=cp))
            m += len(Xs)
        self.n = m
        if n_declared != m:
            raise Bad(f"n = {n_declared!r} but program has {m} variables")

    def key(self):
        return tuple((tuple(s["X"]), tuple(s["Y"])) for s in self.steps)


# ---------------------------------------------------------------- admissible rows
def shannon_rows(n):
    N = (1 << n) - 1
    for i in range(n):
        yield form([(N, 1), (N ^ (1 << i), -1)])                                   # (S1)
    for i in range(n):
        for j in range(i + 1, n):
            rest = [v for v in range(n) if v not in (i, j)]
            bi, bj = 1 << i, 1 << j
            for K in subsets(rest):
                yield form([(K | bi, 1), (K | bj, 1), (K | bi | bj, -1), (K, -1)])  # (S2)


def copy_rows(prog):
    for st in prog.steps:
        X, Y, m, cp = st["X"], st["Y"], st["m"], st["copy"]
        Ym = bits(Y)
        for Sm in subsets(X):
            if Sm == 0:
                continue
            Spm = bits(cp[x] for x in X if Sm >> x & 1)
            for T in subsets(Y):
                yield form([(Spm | T, 1), (Sm | T, -1)])                            # (E1)
        WminusY = [v for v in range(m) if v not in Y]
        for Spm in subsets(st["created"]):
            if Spm == 0:
                continue
            for U in subsets(WminusY):
                yield form([(Spm | Ym | U, 1), (Spm | Ym, -1), (Ym | U, -1), (Ym, 1)])  # (E2)


def sym_rows():
    for sg in G:
        for S in subsets(range(4)):
            yield form([(bits(sg[i] for i in range(4) if S >> i & 1), 1), (S, -1)])


_SCACHE, _ECACHE = {}, {}


def admissible(prog, sym):
    if prog.n not in _SCACHE:
        _SCACHE[prog.n] = {canon(f) for f in shannon_rows(prog.n)}
    k = (prog.key(), sym)
    if k not in _ECACHE:
        E = list(copy_rows(prog))
        Y = list(sym_rows()) if sym else []
        _ECACHE[k] = dict(E=E, SYM=Y, Eset={canon_eq(f)[0] for f in E + Y})
    a = dict(_ECACHE[k])
    a["Sset"] = _SCACHE[prog.n]
    return a


# ---------------------------------------------------------------- descriptors (FORMAT.md)
LISTED = {"mono": {"type", "i", "block"}, "cmi": {"type", "i", "j", "K", "block"},
          "copy_id": {"type", "step", "S", "T", "block"}, "copy_ci": {"type", "step", "Sp", "U", "block"},
          "sym": {"type", "sigma", "S", "block"}}


def desc_form(desc, prog, sym_enabled):
    t = desc.get("type")
    n = prog.n
    if t not in LISTED:
        raise Bad(f"unknown type {t!r}")
    # FORMAT.md (revised): fields not listed are ignored.
    N = (1 << n) - 1
    if t == "mono":
        i = desc["i"]
        if not is_int(i) or not 0 <= i < n:
            raise Bad("mono: bad i")
        return form([(N, 1), (N ^ (1 << i), -1)]), "ineq"
    if t == "cmi":
        i, j, K = desc["i"], desc["j"], int_set(desc["K"], "K")
        if not (is_int(i) and is_int(j)) or i == j or not (0 <= i < n and 0 <= j < n):
            raise Bad("cmi: bad i, j")
        if any(v < 0 or v >= n for v in K) or i in K or j in K:
            raise Bad("cmi: bad K")
        Km = bits(K)
        bi, bj = 1 << i, 1 << j
        return form([(Km | bi, 1), (Km | bj, 1), (Km | bi | bj, -1), (Km, -1)]), "ineq"
    if t in ("copy_id", "copy_ci"):
        k = desc["step"]
        if not is_int(k) or not 0 <= k < len(prog.steps):
            raise Bad(f"{t}: bad step")
        st = prog.steps[k]
        Ym = bits(st["Y"])
        if t == "copy_id":
            S, T = int_set(desc["S"], "S"), int_set(desc["T"], "T")
            if not S or not set(S) <= set(st["X"]):
                raise Bad("copy_id: S not a non-empty subset of X_step")
            if not set(T) <= set(st["Y"]):
                raise Bad("copy_id: T not a subset of Y_step")
            Spm = bits(st["copy"][x] for x in S)
            return form([(Spm | bits(T), 1), (bits(S) | bits(T), -1)]), "eq"
        Sp, U = int_set(desc["Sp"], "Sp"), int_set(desc["U"], "U")
        if not Sp or not set(Sp) <= set(st["created"]):
            raise Bad("copy_ci: Sp not a non-empty subset of the variables created by the step")
        WmY = set(range(st["m"])) - set(st["Y"])
        if not set(U) <= WmY:
            raise Bad("copy_ci: U not a subset of W_step minus Y_step")
        Spm, Um = bits(Sp), bits(U)
        return form([(Spm | Ym | Um, 1), (Spm | Ym, -1), (Ym | Um, -1), (Ym, 1)]), "eq"
    if not sym_enabled:
        raise Bad("sym row but sym is false")
    sg = desc["sigma"]
    if sg not in G or not all(is_int(v) for v in sg):
        raise Bad("sym: sigma not in G")
    S = int_set(desc["S"], "S")
    if not set(S) <= {0, 1, 2, 3}:
        raise Bad("sym: S not a base set")
    return form([(bits(sg[i] for i in S), 1), (bits(S), -1)]), "eq"


def copy_ci_form_unchecked(desc, prog):
    st = prog.steps[desc["step"]]
    Ym = bits(st["Y"])
    Spm, Um = bits(desc["Sp"]), bits(desc["U"])
    return form([(Spm | Ym | Um, 1), (Spm | Ym, -1), (Ym | Um, -1), (Ym, 1)])


# ---------------------------------------------------------------- objective
ING = {0b0011: 1, 0b0101: 1, 0b1001: 1, 0b0110: 1, 0b1010: 1,
       0b0001: -1, 0b0010: -1, 0b1100: -1, 0b0111: -1, 0b1011: -1}


def coord(b, mk):
    return mk if mk < 16 else (b, mk)


# ---------------------------------------------------------------- v1 -> common structure
def normalise(data):
    """Return (blocks, multipliers, primal) in the v2 shape; v1 is the case of one block."""
    fmt = data.get("format")
    if fmt == "copylp-certificate-v2":
        return data["blocks"], data["multipliers"], data.get("primal"), "v2"
    if fmt != "copylp-certificate-v1":
        raise Bad(f"unknown format {fmt!r}")
    prog = data["program"]
    if prog.get("base", 4) != 4:
        raise Bad("v1: base must be 4")
    blocks = [{"steps": prog["steps"], "n": data["n"]}]
    mults = []
    for e in data["multipliers"]:
        r = dict(e["row"])
        if "block" in r and r["block"] != 0:
            raise Bad("v1: block must be 0")
        r["block"] = 0
        mults.append({k: (r if k == "row" else v) for k, v in e.items()})
    primal = None
    if "primal" in data:
        base, priv, seen = [], [], set()
        for s, v in data["primal"]:
            s = int_set(s, "primal set")
            if not s or bits(s) in seen:
                raise Bad(f"v1 primal: empty or repeated set {s}")
            seen.add(bits(s))
            (base if set(s) <= {0, 1, 2, 3} else priv).append([s, v])
        primal = {"base": base, "blocks": [priv]}
    return blocks, mults, primal, "v1"


# ---------------------------------------------------------------- the check
def check(data, expected=None, do_primal=True):
    E = {c: [] for c in ("format", "program", "descriptor", "membership", "sign_math",
                         "sign_format", "identity", "primal")}
    info = {}
    try:
        blocks, mults, primal, fmt = normalise(data)
        info["format"] = fmt
        sym = data.get("sym", False)
        if not isinstance(sym, bool):
            raise Bad("sym not boolean")
        for sw in ("exchange", "mc"):
            if data.get(sw, False) is not False:
                raise Bad(f"{sw} enabled: not supported by this checker")
        if data.get("objective") != {"type": "ingleton"}:
            raise Bad("objective is not ingleton")
        bound = parse_num(data["bound"])
        progs = [Program(b["steps"], b["n"]) for b in blocks]
        if not progs:
            raise Bad("no blocks")
    except (Bad, KeyError, TypeError) as e:
        E["format"].append(str(e))
        return E, info
    info["bound"] = bound
    if expected is not None:
        if len(expected) != len(progs):
            E["program"].append(f"{len(progs)} blocks, expected {len(expected)}")
        for i, (p, ex) in enumerate(zip(progs, expected)):
            if p.key() != Program(ex, p.n).key():
                E["program"].append(f"block {i} differs from the program derived from proof.md")
    adm = [admissible(p, sym) for p in progs]
    info["admissible_rows_per_block (Shannon, copy, sym)"] = [(len(a["Sset"]), len(a["E"]), len(a["SYM"])) for a in adm]

    total, counts, ignored = {}, {}, 0
    for idx, ent in enumerate(mults):
        try:
            if set(ent) != {"m", "row"}:
                raise Bad(f"entry keys {set(ent)}")
            m = parse_num(ent["m"])
            desc = ent["row"]
            b = desc.get("block")
            if not is_int(b) or not 0 <= b < len(progs):
                raise Bad("bad block index")
            f, kind = desc_form(desc, progs[b], sym)
            ignored += len(set(desc) - LISTED[desc["type"]])
        except (Bad, KeyError, TypeError) as e:
            E["descriptor"].append(f"entry {idx}: {e}: {json.dumps(ent)[:200]}")
            continue
        counts[desc["type"]] = counts.get(desc["type"], 0) + 1
        a = adm[b]
        in_eq = canon_eq(f)[0] in a["Eset"]
        in_S = canon(f) in a["Sset"]
        if not (in_eq or in_S):
            E["membership"].append(f"entry {idx}: form not an admissible row of block {b}: {json.dumps(ent)[:200]}")
        elif not in_eq and m < 0:
            E["sign_math"].append(f"entry {idx}: Shannon-only row with m = {m}")
        if kind == "ineq" and m < 0:
            E["sign_format"].append(f"entry {idx}: {desc['type']} row with m = {m}")
        for mk, c in f.items():
            k = coord(b, mk)
            total[k] = total.get(k, 0) + m * c
    info["row_counts"] = counts
    info["ignored_descriptor_fields"] = ignored
    rhs = {15: bound}
    for mk, c in ING.items():
        rhs[mk] = rhs.get(mk, 0) + c
    diff = {k: total.get(k, 0) - rhs.get(k, 0) for k in set(total) | set(rhs)}
    bad = {k: v for k, v in diff.items() if v != 0}
    if bad:
        ks = sorted(bad, key=str)[:5]
        E["identity"].append(f"{len(bad)} coordinates differ, e.g. " + ", ".join(f"{k}: {bad[k]}" for k in ks))
    info["nonzero_coords_in_sum"] = len([k for k, v in total.items() if v != 0])

    if do_primal and primal is not None:
        E["primal"] += primal_check(primal, progs, adm, bound, sym, info)
    elif do_primal:
        E["primal"].append("no primal point")
    return E, info


def primal_check(pr, progs, adm, bound, sym, info):
    errs = []
    try:
        base = {}
        for s, v in pr["base"]:
            s = int_set(s, "primal base set")
            mk = bits(s)
            if not s or not set(s) <= {0, 1, 2, 3} or mk in base:
                raise Bad(f"bad base set {s}")
            base[mk] = parse_num(v)
        if len(pr["blocks"]) != len(progs):
            raise Bad("wrong number of primal blocks")
        hs = []
        for b, (lst, p) in enumerate(zip(pr["blocks"], progs)):
            h = [Fraction(0)] * (1 << p.n)
            for mk, v in base.items():
                h[mk] = v
            seen = set()
            for s, v in lst:
                s = int_set(s, "primal block set")
                mk = bits(s)
                if not s or set(s) <= {0, 1, 2, 3} or any(x >= p.n or x < 0 for x in s) or mk in seen:
                    raise Bad(f"bad block {b} set {s}")
                seen.add(mk)
                h[mk] = parse_num(v)
            hs.append(h)
    except (Bad, KeyError, TypeError, ValueError) as e:
        return [f"primal malformed: {e}"]
    if hs[0][15] != 1:
        errs.append(f"h(ABCD) = {hs[0][15]}")
    ing = sum(c * hs[0][mk] for mk, c in ING.items())
    info["primal_minus_Ing"] = -ing
    if -ing != bound:
        errs.append(f"-Ing = {-ing} != bound {bound}")
    nchk = 0
    for b, (h, a, p) in enumerate(zip(hs, adm, progs)):
        L = 1
        for x in h:
            L = lcm(L, x.denominator)
        H = [int(x * L) for x in h]
        for f in shannon_rows(p.n):
            nchk += 1
            if sum(c * H[mk] for mk, c in f.items()) < 0:
                errs.append(f"block {b}: Shannon row {f} < 0")
        for f in a["E"] + a["SYM"]:
            nchk += 1
            val = sum(c * H[mk] for mk, c in f.items())
            if val != 0:
                errs.append(f"block {b}: equality row {f} = {Fraction(val, L)} != 0")
        if len(errs) > 20:
            break
    info["primal_rows_checked"] = nchk
    return errs[:20]


# ---------------------------------------------------------------- averaging the one-block form
def average_check(sym_data, main_data, K):
    out = {}
    _, phi_id = derive_program(G[0], K)
    inv_id = {v: k for k, v in phi_id.items()}
    progs_tau, phis = [], []
    for tau in G:
        st, phi = derive_program(tau, K)
        progs_tau.append(Program(st, len(phi)))
        phis.append(phi)
    n = len(phi_id)
    psi = [{v: phis[t][inv_id[v]] for v in range(n)} for t in range(4)]

    def mapmask(mk, ps):
        return bits(ps[v] for v in range(n) if mk >> v & 1)

    sblocks, smults, _, _ = normalise(sym_data)
    p0 = Program(sblocks[0]["steps"], sblocks[0]["n"])
    adm_tau = [admissible(p, False) for p in progs_tau]
    total, symtot, agg_avg = {}, {}, {}
    not_adm = 0
    for ent in smults:
        m = parse_num(ent["m"]) / 4
        f, _ = desc_form(ent["row"], p0, True)
        for t in range(4):
            g = form([(mapmask(mk, psi[t]), c) for mk, c in f.items()])
            if ent["row"]["type"] == "sym":
                for mk, c in g.items():
                    symtot[mk] = symtot.get(mk, 0) + m * c
                continue
            if canon_eq(g)[0] not in adm_tau[t]["Eset"] and canon(g) not in adm_tau[t]["Sset"]:
                not_adm += 1
            for mk, c in g.items():
                k = coord(t, mk)
                total[k] = total.get(k, 0) + m * c
            key, sgn = canon_eq(g)
            kk = ("base" if all(mk < 16 for mk in g) else t, key)
            agg_avg[kk] = agg_avg.get(kk, 0) + sgn * m
    out["sym_rows_cancel"] = all(v == 0 for v in symtot.values())
    out["mapped_rows_not_admissible"] = not_adm
    rhs = {15: parse_num(sym_data["bound"])}
    for mk, c in ING.items():
        rhs[mk] = rhs.get(mk, 0) + c
    out["averaged_identity_holds"] = all(total.get(k, 0) == rhs.get(k, 0) for k in set(total) | set(rhs))
    mblocks, mmults, _, _ = normalise(main_data)
    pm = [Program(b["steps"], b["n"]) for b in mblocks]
    agg_main = {}
    for ent in mmults:
        m = parse_num(ent["m"])
        b = ent["row"]["block"]
        f, _ = desc_form(ent["row"], pm[b], False)
        key, sgn = canon_eq(f)
        kk = ("base" if all(mk < 16 for mk in f) else b, key)
        agg_main[kk] = agg_main.get(kk, 0) + sgn * m
    a1 = {k: v for k, v in agg_avg.items() if v != 0}
    a2 = {k: v for k, v in agg_main.items() if v != 0}
    out["avg_equals_main_file"] = a1 == a2
    out["n_forms_avg"] = len(a1)
    out["n_forms_main"] = len(a2)
    out["n_forms_differ"] = sum(1 for k in set(a1) | set(a2) if a1.get(k, 0) != a2.get(k, 0))
    return out


# ---------------------------------------------------------------- reporting
def verdict(E):
    bad = {k: v for k, v in E.items() if v}
    return ("PASS" if not bad else "FAIL"), bad


def show(label, E, info, dt):
    v, bad = verdict(E)
    print(f"[{label}] {v}  ({dt:.2f} s)")
    for k, msgs in bad.items():
        print(f"    {k}: {len(msgs)} error(s); first: {msgs[0]}")
    for k, x in info.items():
        print(f"    {k}: {x}")


def main():
    args = sys.argv[1:]
    K = None
    if "--steps" in args:
        i = args.index("--steps")
        K = int(args[i + 1])
        del args[i:i + 2]
    main_path, sym_path = args
    main_data = load(main_path)
    if K is None:
        K = BOUND_TO_STEPS[parse_num(main_data["bound"])]
    print(f"program: first {K} rows of the proof.md section 3 table")
    expected = [derive_program(t, K)[0] for t in G]
    _, phi = derive_program(G[0], K)
    names = NEW_ORDER[:len(phi) - 4]
    assert all(phi[c] == 4 + i for i, c in enumerate(names)), "table numbering != proof.md"
    print("derived programs (FORMAT numbering) and comparison with the written-out table of proof.md section 3:")
    for b, t in enumerate(G):
        st, ph = derive_program(t, K)
        try:
            same = parse_written(WRITTEN[b], K) == st
        except Bad as e:
            same = f"error: {e}"
        print(f"    block {b} tau={t}: {[(s['X'], s['Y']) for s in st]}")
        print(f"        images numbered: " + ", ".join(f"{c}->{ph[c]}" for c in names) + f";  equals written table: {same}")

    t0 = time.perf_counter()
    E, info = check(main_data, expected)
    show("main 4-block certificate", E, info, time.perf_counter() - t0)

    t0 = time.perf_counter()
    sym_data = load(sym_path)
    E, info = check(sym_data, expected[:1])
    show("one-block sym certificate", E, info, time.perf_counter() - t0)

    t0 = time.perf_counter()
    out = average_check(sym_data, main_data, K)
    print(f"[averaging over G of the one-block form] ({time.perf_counter() - t0:.2f} s)")
    for k, x in out.items():
        print(f"    {k}: {x}")

    print("negative controls (main certificate):")
    pm = [Program(b["steps"], b["n"]) for b in main_data["blocks"]]
    n = pm[0].n

    def ctl(label, d, primal=False):
        t0 = time.perf_counter()
        E, info = check(d, expected, do_primal=primal)
        v, bad = verdict(E)
        print(f"  ({label}) checker says {'ACCEPT' if v == 'PASS' else 'REJECT'}; failing checks: "
              + (", ".join(f"{k}[{len(m)}]" for k, m in bad.items()) or "none")
              + f"  ({time.perf_counter() - t0:.2f} s)")
        for k, msgs in bad.items():
            print(f"       {k}: {msgs[0][:170]}")

    d = copy.deepcopy(main_data)
    k = next(i for i, e in enumerate(d["multipliers"]) if e["row"]["type"] == "copy_ci")
    d["multipliers"][k]["m"] = str(parse_num(d["multipliers"][k]["m"]) + Fraction(1, 10**6))
    ctl("a: one copy_ci multiplier + 1e-6", d)
    d = copy.deepcopy(main_data)
    k = next(i for i, e in enumerate(d["multipliers"]) if e["row"]["type"] == "cmi")
    d["multipliers"][k]["m"] = str(parse_num(d["multipliers"][k]["m"]) * 2)
    ctl("a': one cmi multiplier doubled", d)
    d = copy.deepcopy(main_data)
    k = None
    for i, e in enumerate(d["multipliers"]):
        r = e["row"]
        if r["type"] == "cmi" and parse_num(e["m"]) > 0:
            f, _ = desc_form(r, pm[r["block"]], False)
            if canon_eq(f)[0] not in admissible(pm[r["block"]], False)["Eset"]:
                k = i
                break
    m0 = parse_num(d["multipliers"][k]["m"])
    d["multipliers"][k]["m"] = str(-m0)
    r = dict(d["multipliers"][k]["row"])
    r["i"], r["j"] = r["j"], r["i"]
    d["multipliers"].append({"m": str(2 * m0), "row": r})
    ctl("b: cmi multiplier negated, identity repaired by the same form (i,j swapped) with +2m", d)
    d = copy.deepcopy(main_data)
    d["multipliers"][k]["m"] = str(-m0)
    ctl("b': cmi multiplier negated, not repaired", d)
    for bd in ("19/125", "11/72"):
        d = copy.deepcopy(main_data)
        d["bound"] = bd
        ctl(f"c: bound {bd} (with primal check)", d, primal=True)
    last = len(pm[0].steps) - 1
    ctrl = [
        ("d1: step 0, Sp=[4], U=[1,6] (6 created at step 1)", {"type": "copy_ci", "step": 0, "Sp": [4], "U": [1, 6], "block": 0}),
        ("d2: step 0, Sp=[4], U=[5] (5 created at the same step)", {"type": "copy_ci", "step": 0, "Sp": [4], "U": [5], "block": 0}),
        ("d3: step 2, Sp=[8], U=[9] (9 created at step 3)", {"type": "copy_ci", "step": 2, "Sp": [8], "U": [9], "block": 0}),
        ("d5: step 2, Sp=[8], U=[0,1] (0 = A lies in Y_2)", {"type": "copy_ci", "step": 2, "Sp": [8], "U": [0, 1], "block": 0}),
        ("d6: step 4, Sp=[10], U=[2] (2 = C lies in Y_4; form is zero)", {"type": "copy_ci", "step": 4, "Sp": [10], "U": [2], "block": 0}),
    ]
    if last >= 5:
        ctrl.insert(3, ("d4: step 4, Sp=[10], U=[11] (11 = y created at step 5)", {"type": "copy_ci", "step": 4, "Sp": [10], "U": [11], "block": 0}))
        ctrl.append(("d7 (legal control): step 5, Sp=[11], U=[0] (I(y;A|Y_5)=0)", {"type": "copy_ci", "step": 5, "Sp": [11], "U": [0], "block": 0}))
    for label, row in ctrl:
        d = copy.deepcopy(main_data)
        d["multipliers"].append({"m": "0", "row": row})
        ctl(label + ", m = 0", d)
        f = copy_ci_form_unchecked(row, pm[0])
        a = admissible(pm[0], False)
        inset = canon_eq(f)[0] in a["Eset"] or canon(f) in a["Sset"]
        print(f"       form-only membership: {'IN' if inset else 'NOT IN'} admissible set; form = {f}")


if __name__ == "__main__":
    main()
