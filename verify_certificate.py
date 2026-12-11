"""verify_certificate.py - independent checker for copy-lemma LP certificates.

Standard library only; imports nothing from the other scripts.

Usage:  python verify_certificate.py CERT.json [CERT2.json ...]

For each file it:
  1. rebuilds the variables of the copy program (base A=0, B=1, C=2, D=3; step k adds one new variable per
     element of X_k, numbered consecutively in increasing order of the copied variable);
  2. rebuilds every row from its descriptor, refusing illegal descriptors;
  3. checks that multipliers on inequality rows (mono, cmi) are >= 0;
  4. checks with exact fractions that  sum(multiplier * row) == bound * h(ABCD) - objective(h)
     coordinate by coordinate, where objective = -Ing for "ingleton";
  5. if a primal vector is included, checks that it satisfies every constraint of the LP (rows enumerated
     here from the program), h(ABCD) = 1 and objective(h) = bound: then the bound is the exact LP optimum.
Prints PASS/FAIL and the bound; exit code 0 only if every file passes.

Meaning of PASS: every vector h on n variables satisfying the Shannon inequalities, the copy equalities
(plus the exchange and sym equalities if enabled) has -Ing(h) <= bound * h(ABCD). Exchange rows
h(S' u R u T) = h(S u R' u T), S, R <= X, T <= Y, hold because X and its copy are exchangeable given Y.
Every entropic vector on ABCD extends to such an h (copy lemma), so M <= bound; with sym rows this also uses
the symmetrisation argument, which the checker supports by verifying that the objective is G-invariant.

Several blocks (format copylp-certificate-v2): one copy program per block, each with its own new variables.
A coordinate of block i is h_i(S), S a subset of that block's variables; if S is a subset of ABCD it is the
shared base coordinate h(S), otherwise it belongs to block i alone. Each row carries its block index and is
built from that block's program. PASS then means: every point of the base cone that extends to every block
separately has -Ing <= bound * h(ABCD); entropic vectors on ABCD extend to each block, so M <= bound.
Format copylp-certificate-v1 is the one-block case (rows without block index belong to block 0).

Optional "mc" rows (allowed only if the certificate has "mc": true): h(ABCD) = h(ABCD - i), I(C;D) = 0,
I(A;B|CD) = 0 on the base. They are NOT consequences of Shannon + copy lemma; they rest on Matus-Csirmaz,
"Entropy region and convolution", Thms 1, 4, 5, and the PASS line says so whenever they are used.
"""
import json
import re
import sys
from fractions import Fraction
from itertools import combinations

BASE_VARS = (0, 1, 2, 3)
ABCD = frozenset(BASE_VARS)
GROUP = ((0, 1, 2, 3), (1, 0, 2, 3), (0, 1, 3, 2), (1, 0, 3, 2))


class Bad(Exception):
    pass


def require(cond, msg):
    if not cond:
        raise Bad(msg)


def is_int(v):
    return type(v) is int  # excludes bool and float


def is_bool(v):
    return v is True or v is False


def no_duplicate_keys(pairs):
    keys = [k for k, _ in pairs]
    require(len(keys) == len(set(keys)), "duplicate JSON key")
    return dict(pairs)


def subsets(s):
    s = sorted(s)
    for r in range(len(s) + 1):
        for c in combinations(s, r):
            yield frozenset(c)


def var_set(obj, n, what):
    require(isinstance(obj, list), what + ": not a list")
    for v in obj:
        require(is_int(v), what + ": non-integer element")
        require(0 <= v < n, what + ": variable %r out of range 0..%d" % (v, n - 1))
    require(len(set(obj)) == len(obj), what + ": repeated element")
    return frozenset(obj)


def add_term(row, s, coef):
    s = frozenset(s)
    if not s or coef == 0:
        return
    row[s] = row.get(s, 0) + coef
    if row[s] == 0:
        del row[s]


def make_row(terms):
    row = {}
    for s, coef in terms:
        add_term(row, s, coef)
    return row


def ingleton():
    A, B, C, D = 0, 1, 2, 3
    plus = [(A, B), (A, C), (A, D), (B, C), (B, D)]
    minus = [(A,), (B,), (C, D), (A, B, C), (A, B, D)]
    return make_row([(s, 1) for s in plus] + [(s, -1) for s in minus])


def read_steps(step_list, n_claimed):
    """Steps of one copy program (base A, B, C, D) and its number of variables."""
    require(isinstance(step_list, list), "steps must be a list")
    steps = []
    count = 4
    for k, st in enumerate(step_list):
        require(isinstance(st, dict), "step %d: not an object" % k)
        X = var_set(st["X"], count, "step %d X" % k)
        Y = var_set(st["Y"], count, "step %d Y" % k)
        require(len(X) > 0, "step %d: X empty" % k)
        require(not (X & Y), "step %d: X and Y intersect" % k)
        copy = {}
        for t, x in enumerate(sorted(X)):
            copy[x] = count + t
        steps.append({"W": frozenset(range(count)), "X": X, "Y": Y, "copy": copy,
                      "new": frozenset(copy.values())})
        count += len(X)
    require(is_int(n_claimed) and n_claimed == count, "n=%r but the program has %d variables" % (n_claimed, count))
    return steps, count


def read_blocks(cert):
    """List of (steps, n), one per block. v1: a single program; v2: a list of blocks."""
    if cert.get("format") == "copylp-certificate-v1":
        prog = cert["program"]
        require(isinstance(prog, dict) and prog.get("base", 4) == 4, "base must be 4")
        return [read_steps(prog["steps"], cert["n"])]
    require(cert.get("format") == "copylp-certificate-v2", "unknown format")
    require(isinstance(cert["blocks"], list) and len(cert["blocks"]) > 0, "blocks must be a non-empty list")
    out = []
    for b in cert["blocks"]:
        require(isinstance(b, dict), "block is not an object")
        out.append(read_steps(b["steps"], b["n"]))
    return out


def coord(i, S):
    """Coordinate key: base subsets are shared by all blocks, the others belong to block i."""
    return ("base", S) if S <= ABCD else (i, S)


def program_text(steps):
    """Program rebuilt from the checked steps (the JSON's own 'text' field is never trusted)."""
    name = {i: "ABCD"[i] for i in range(4)}
    out = []
    for st in steps:
        for x, v in st["copy"].items():
            name[v] = str(v)
        out.append(",".join(name[x] for x in sorted(st["X"])) + "|" + ",".join(name[y] for y in sorted(st["Y"])))
    return "; ".join(out) or "(no copy step)"


def mc_row(d):
    """mc equalities on the base: h(ABCD) - h(ABCD - i) (tightness), I(C;D), I(A;B|CD)."""
    A, B, C, D = 0, 1, 2, 3
    kind = d.get("kind")
    if kind == "tight":
        i = d["i"]
        require(is_int(i) and 0 <= i < 4, "mc tight: bad i")
        return make_row([(ABCD, 1), (ABCD - {i}, -1)])
    if kind == "icd":
        return make_row([((C,), 1), ((D,), 1), ((C, D), -1)])
    if kind == "iab_cd":
        return make_row([((A, C, D), 1), ((B, C, D), 1), (ABCD, -1), ((C, D), -1)])
    raise Bad("unknown mc kind %r" % (kind,))


def build_row(d, steps, n, sym_allowed, exchange_allowed=False, mc_allowed=False):
    """Returns (row, is_inequality)."""
    require(isinstance(d, dict), "row descriptor is not an object")
    t = d.get("type")
    N = frozenset(range(n))
    if t == "mono":
        i = d["i"]
        require(is_int(i) and 0 <= i < n, "mono: bad i")
        return make_row([(N, 1), (N - {i}, -1)]), True
    if t == "cmi":
        i, j = d["i"], d["j"]
        require(is_int(i) and is_int(j) and 0 <= i < n and 0 <= j < n and i != j, "cmi: bad i,j")
        K = var_set(d["K"], n, "cmi K")
        require(i not in K and j not in K, "cmi: K contains i or j")
        return make_row([(K | {i}, 1), (K | {j}, 1), (K | {i, j}, -1), (K, -1)]), True
    if t in ("copy_id", "copy_ci", "copy_ex"):
        k = d["step"]
        require(is_int(k) and 0 <= k < len(steps), "%s: bad step" % t)
        st = steps[k]
        Y = st["Y"]
        if t == "copy_ex":
            # exchangeability of X and its copy given Y: h(S' u R u T) = h(S u R' u T)
            require(exchange_allowed, "copy_ex row used but exchange is false")
            S = var_set(d["S"], n, "copy_ex S")
            R = var_set(d["R"], n, "copy_ex R")
            T = var_set(d["T"], n, "copy_ex T")
            require(S <= st["X"] and R <= st["X"], "copy_ex: S and R must be subsets of X")
            require(T <= Y, "copy_ex: T must be a subset of Y")
            S_new = frozenset(st["copy"][x] for x in S)
            R_new = frozenset(st["copy"][x] for x in R)
            return make_row([(S_new | R | T, 1), (S | R_new | T, -1)]), False
        if t == "copy_id":
            S = var_set(d["S"], n, "copy_id S")
            T = var_set(d["T"], n, "copy_id T")
            require(len(S) > 0 and S <= st["X"], "copy_id: S must be a non-empty subset of X")
            require(T <= Y, "copy_id: T must be a subset of Y")
            S_new = frozenset(st["copy"][x] for x in S)
            return make_row([(S_new | T, 1), (S | T, -1)]), False
        Sp = var_set(d["Sp"], n, "copy_ci Sp")
        U = var_set(d["U"], n, "copy_ci U")
        require(len(Sp) > 0 and Sp <= st["new"], "copy_ci: Sp must be a non-empty subset of the new variables")
        require(U <= st["W"] - Y, "copy_ci: U must be a subset of W - Y")
        return make_row([(Sp | Y | U, 1), (Sp | Y, -1), (Y | U, -1), (Y, 1)]), False
    if t == "mc":
        # NOT a consequence of Shannon + copy lemma: valid w.l.o.g. for the Ingleton score by Matus-Csirmaz,
        # "Entropy region and convolution", Thms 1, 4, 5. Allowed only when the certificate says mc = true.
        require(mc_allowed, "mc row used but mc is false")
        return mc_row(d), False
    if t == "sym":
        require(sym_allowed, "sym row used but sym is false")
        sigma = d["sigma"]
        require(isinstance(sigma, list) and all(is_int(v) for v in sigma) and tuple(sigma) in GROUP,
                "sym: sigma not in G")
        S = var_set(d["S"], n, "sym S")
        require(S <= ABCD, "sym: S not a subset of ABCD")
        return make_row([(frozenset(sigma[i] for i in S), 1), (S, -1)]), False
    raise Bad("unknown row type %r" % t)


def all_rows(steps, n, sym, exchange=False, mc=False):
    """Every constraint row of the LP: (row, kind) with kind 'ge' or 'eq'."""
    if mc:
        for d in [{"kind": "tight", "i": i} for i in range(4)] + [{"kind": "icd"}, {"kind": "iab_cd"}]:
            yield mc_row(d), "eq"
    N = frozenset(range(n))
    for i in range(n):
        yield make_row([(N, 1), (N - {i}, -1)]), "ge"
    for i in range(n):
        for j in range(i + 1, n):
            for K in subsets(N - {i, j}):
                yield make_row([(K | {i}, 1), (K | {j}, 1), (K | {i, j}, -1), (K, -1)]), "ge"
    for st in steps:
        Y = st["Y"]
        for S in subsets(st["X"]):
            if S:
                S_new = frozenset(st["copy"][x] for x in S)
                for T in subsets(Y):
                    yield make_row([(S_new | T, 1), (S | T, -1)]), "eq"
        for Sp in subsets(st["new"]):
            if Sp:
                for U in subsets(st["W"] - Y):
                    if U:
                        yield make_row([(Sp | Y | U, 1), (Sp | Y, -1), (Y | U, -1), (Y, 1)]), "eq"
        if exchange:
            for S in subsets(st["X"]):
                for R in subsets(st["X"]):
                    S_new = frozenset(st["copy"][x] for x in S)
                    R_new = frozenset(st["copy"][x] for x in R)
                    for T in subsets(Y):
                        yield make_row([(S_new | R | T, 1), (S | R_new | T, -1)]), "eq"
    if sym:
        for sigma in GROUP:
            for S in subsets(ABCD):
                if S:
                    yield make_row([(frozenset(sigma[i] for i in S), 1), (S, -1)]), "eq"


def value(row, h):
    return sum((c * h.get(s, 0) for s, c in row.items()), Fraction(0))


NUMBER = re.compile(r"-?[0-9]{1,2000}(/[0-9]{1,2000})?")


def parse_fraction(s):
    require(isinstance(s, str) and NUMBER.fullmatch(s) is not None, "number must be a string 'p' or 'p/q'")
    return Fraction(s)


def add_coord(acc, key, coef):
    if coef == 0:
        return
    acc[key] = acc.get(key, 0) + coef
    if acc[key] == 0:
        del acc[key]


def check(cert):
    """Returns (bound, largest n, used_sym, primal_checked, objective_description, program_text)."""
    require(isinstance(cert, dict), "top level is not an object")
    blocks = read_blocks(cert)
    v2 = cert["format"] == "copylp-certificate-v2"
    sym = cert.get("sym", False)
    require(is_bool(sym), "sym must be true/false")
    exchange = cert.get("exchange", False)
    require(is_bool(exchange), "exchange must be true/false")
    mc = cert.get("mc", False)
    require(is_bool(mc), "mc must be true/false")
    obj = cert["objective"]
    require(isinstance(obj, dict), "objective is not an object")
    # objective: maximised linear form; v2 objectives may use base coordinates only
    if obj["type"] == "ingleton":
        objective = {S: -c for S, c in ingleton().items()}  # maximised form = -Ing
        what = "max -Ing(h) / h(ABCD)  [Ingleton score]"
    elif obj["type"] == "linear":
        require(isinstance(obj["terms"], list), "objective terms must be a list")
        n_obj = 4 if v2 else blocks[0][1]
        objective = make_row([(var_set(s, n_obj, "objective set"), parse_fraction(c)) for s, c in obj["terms"]])
        what = "max of the LINEAR form " + " ".join(
            "%s*h(%s)" % (c, "".join(str(i) for i in sorted(s))) for s, c in sorted(objective.items(), key=str))
        what += " over h(ABCD)=1  [NOT the Ingleton score]"
    else:
        raise Bad("unknown objective")
    objective = {coord(0, S): c for S, c in objective.items()}
    bound = parse_fraction(cert["bound"])

    # identity: sum of multiplier * row == bound * h(ABCD) - objective, coordinate by coordinate
    total = {}
    used_sym = used_mc = False
    require(isinstance(cert["multipliers"], list), "multipliers must be a list")
    for e in cert["multipliers"]:
        require(isinstance(e, dict), "multiplier entry is not an object")
        m = parse_fraction(e["m"])
        d = e["row"]
        require(isinstance(d, dict), "row descriptor is not an object")
        require("block" in d or not v2, "v2 row without block index")
        i = d.get("block", 0)
        require(is_int(i) and 0 <= i < len(blocks), "bad block index %r" % (i,))
        steps, n = blocks[i]
        row, ineq = build_row(d, steps, n, sym, exchange, mc)
        if ineq:
            require(m >= 0, "negative multiplier %s on inequality row %r" % (m, d))
        if d["type"] == "sym":
            used_sym = True
        if d["type"] == "mc":
            used_mc = True
        for S, c in row.items():
            add_coord(total, coord(i, S), m * c)
    target = {("base", ABCD): bound}
    for k, c in objective.items():
        add_coord(target, k, -c)
    for k in set(total) | set(target):
        require(total.get(k, 0) == target.get(k, 0),
                "identity fails at %s h(%s): combination %s, target %s"
                % (k[0], sorted(k[1]), total.get(k, 0), target.get(k, 0)))
    if used_sym:  # symmetrisation argument: objective on A,B,C,D only and G-invariant
        require(all(k[0] == "base" for k in objective), "sym rows used but the objective involves copy variables")
        for sigma in GROUP:
            moved = {("base", frozenset(sigma[j] for j in k[1])): c for k, c in objective.items()}
            require(moved == objective, "sym rows used but the objective is not G-invariant")
    if used_mc:  # the Matus-Csirmaz reductions are statements about the Ingleton score only
        require(obj["type"] == "ingleton", "mc rows are only meaningful for the Ingleton objective")
        what += ("  [USES mc ROWS: also relies on Matus-Csirmaz, 'Entropy region and convolution', Thms 1, 4, 5 "
                 "- not Shannon + copy lemma alone]")

    # optional primal: feasible for every row of every block, h(ABCD) = 1, objective = bound
    exact = None
    if "primal" in cert:
        h = {}

        def put(key, v):
            require(len(key[1]) > 0 and key not in h, "primal: empty or repeated set")
            h[key] = parse_fraction(v)

        if v2:
            pr = cert["primal"]
            require(isinstance(pr, dict) and isinstance(pr["base"], list) and isinstance(pr["blocks"], list)
                    and len(pr["blocks"]) == len(blocks), "primal must have base and one list per block")
            for s, v in pr["base"]:
                put(("base", var_set(s, 4, "primal base set")), v)
            for i, lst in enumerate(pr["blocks"]):
                require(isinstance(lst, list), "primal block is not a list")
                for s, v in lst:
                    S = var_set(s, blocks[i][1], "primal set")
                    require(not S <= ABCD, "primal: base set listed inside a block")
                    put((i, S), v)
        else:
            require(isinstance(cert["primal"], list), "primal must be a list")
            for s, v in cert["primal"]:
                put(coord(0, var_set(s, blocks[0][1], "primal set")), v)
        require(h.get(("base", ABCD), 0) == 1, "primal: h(ABCD) != 1")
        for i, (steps, n) in enumerate(blocks):
            for row, kind in all_rows(steps, n, sym, exchange, mc and i == 0):
                v = sum((c * h.get(coord(i, S), 0) for S, c in row.items()), Fraction(0))
                require(v >= 0 if kind == "ge" else v == 0, "primal violates a row of block %d: %r" % (i, row))
        require(sum((c * h.get(k, 0) for k, c in objective.items()), Fraction(0)) == bound,
                "primal objective != bound")
        exact = True
    text = " || ".join(program_text(steps) for steps, _ in blocks)
    return bound, max(n for _, n in blocks), used_sym, exact, what, text


def main(paths):
    ok_all = True
    for p in paths:
        try:
            with open(p, encoding="utf-8") as f:
                cert = json.load(f, object_pairs_hook=no_duplicate_keys)
            bound, n, used_sym, exact, what, prog = check(cert)
            print("PASS  bound = %s (%.12f)  file: %s" % (bound, float(bound), p))
            print("      claim: %s <= bound" % what)
            nb = len(cert["blocks"]) if "blocks" in cert else 1
            print("      %d block(s), largest n = %d, program(s) as checked: %s, exchange = %s, mc = %s"
                  % (nb, n, prog, cert.get("exchange", False), cert.get("mc", False)))
            if used_sym:
                print("      uses sym rows (valid by symmetrisation: objective checked G-invariant)")
            if exact:
                print("      primal checked: the bound is the exact LP optimum")
        except Exception as e:  # noqa: BLE001 - anything unexpected is a FAIL, never a PASS
            ok_all = False
            print("FAIL  %s: %s: %s" % (p, type(e).__name__, str(e)[:300]))
    return 0 if ok_all else 1


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(2)
    sys.exit(main(sys.argv[1:]))
