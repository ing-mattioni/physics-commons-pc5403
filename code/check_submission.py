"""check_submission.py - independent checker for an official-format certificate.json (Ingleton score).

Usage:  python check_submission.py FOLDER [--record 19/124]

FOLDER must contain certificate.json. Standard library only; written from the format specification and
independent of the code that produces the file (it imports nothing from this project).

Format. {"blocks": [block, ...]}, 1 to 64 blocks; block = {"copies": [...], "terms": [...]}.
Variables 0..3 are A, B, C, D; a set of variables is an integer bit mask.
Copy step {"source": [ids], "given": mask}: source non-empty, distinct existing variables, none in given;
given a mask of existing variables. The step creates the next IDs, one per source position, in order.
Terms (w a JSON integer):
  ["entropy", w, X, Z]            w*(h(X|Z) - h(Z)),                     X != 0, X & Z = 0, w >= 0
  ["mutual", w, X, Y, Z]          w*(h(X|Z) + h(Y|Z) - h(X|Y|Z) - h(Z)),  X, Y != 0, pairwise disjoint, w >= 0
  ["independence", w, j]          w*(h(F|G) + h(O) - h(F|O) - h(G)),     F created by step j, G its given,
                                                                         O all variables before step j
  ["exchange", w, j, S, T, W]     w*(h(X_S|F_T|W) - h(F_S|X_T|W)),       S, T masks over source positions
                                                                         of step j, W contained in its given
Acceptance: expand every block; each coefficient on a mask > 15 is 0 within its block; coefficients on masks
1..15 are summed over the blocks; s = coefficient of h(AB) > 0; masks 1..14 equal s * ING; c = coefficient
of h(ABCD) >= 0. Then -Ing(h) <= (c/s) * h(ABCD) for every entropic h, i.e. M <= c/s.
Limits: 4 MiB, 64 blocks, 32 variables per block, 50,000 terms, 128 digits per integer, unique keys,
integers only (no floats, NaN, Infinity or booleans).

Prints one line; exit code 0 only if the certificate is valid.
"""
import argparse
import json
import re
import sys
from fractions import Fraction
from pathlib import Path
from typing import NamedTuple

MAX_BYTES = 4 * 1024 * 1024
MAX_BLOCKS = 64
MAX_VARS = 32
MAX_TERMS = 50_000
MAX_DIGITS = 128
BASE_VARS = 4
ABCD = 15
AB = 3
ING = {1: -1, 2: -1, 3: 1, 5: 1, 6: 1, 7: -1, 9: 1, 10: 1, 11: -1, 12: -1}
ARITY = {"entropy": 4, "mutual": 5, "independence": 3, "exchange": 6}


class Invalid(Exception):
    pass


class Result(NamedTuple):
    bound: Fraction
    s: int
    c: int
    blocks: int
    terms: int
    size: int


def require(cond, msg):
    if not cond:
        raise Invalid(msg)


def is_int(x):
    return type(x) is int  # bool and float are not int


# ------------------------------------------------------------------ strict JSON
def _object(pairs):
    keys = [k for k, _ in pairs]
    require(len(keys) == len(set(keys)), "duplicate JSON key")
    return dict(pairs)


def _int(token):
    require(len(token.lstrip("-")) <= MAX_DIGITS, "integer with more than %d digits" % MAX_DIGITS)
    return int(token)


def _float(token):
    raise Invalid("non-integer number %s" % token[:40])


def _constant(token):
    raise Invalid("%s is not allowed" % token)


def parse(data):
    require(len(data) <= MAX_BYTES, "file larger than 4 MiB")
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError:
        raise Invalid("file is not UTF-8") from None
    try:
        return json.loads(text, object_pairs_hook=_object, parse_int=_int, parse_float=_float,
                          parse_constant=_constant)
    except (ValueError, RecursionError) as e:
        raise Invalid("not valid JSON: %s" % str(e)[:200]) from None


# ------------------------------------------------------------------ structure
def read_copies(copies, bi):
    """[(source, given, first new id)] and the final number of variables of the block."""
    steps = []
    count = BASE_VARS
    for j, st in enumerate(copies):
        where = "block %d copy %d" % (bi, j)
        require(isinstance(st, dict) and set(st) == {"source", "given"},
                where + ": must be an object with exactly the keys source, given")
        src, given = st["source"], st["given"]
        require(isinstance(src, list) and len(src) > 0, where + ": source must be a non-empty list")
        require(all(is_int(v) and 0 <= v < count for v in src), where + ": source must list existing variables")
        require(len(set(src)) == len(src), where + ": repeated source variable")
        require(is_int(given) and 0 <= given < (1 << count), where + ": given must be a mask of existing variables")
        require(all(not (given >> v) & 1 for v in src), where + ": a source variable is in given")
        steps.append((src, given, count))
        count += len(src)
        require(count <= MAX_VARS, where + ": more than %d variables" % MAX_VARS)
    return steps, count


def expand_term(t, steps, nvars, coef, where):
    require(isinstance(t, list) and len(t) > 0 and isinstance(t[0], str) and t[0] in ARITY,
            where + ": unknown term")
    kind = t[0]
    require(len(t) == ARITY[kind], where + ": %s needs %d entries" % (kind, ARITY[kind]))
    require(all(is_int(x) for x in t[1:]), where + ": entries must be JSON integers")
    w = t[1]
    top = 1 << nvars

    def add(m, v):
        if m:  # h(empty set) is ignored
            coef[m] = coef.get(m, 0) + v

    def var_masks(*ms):
        require(all(0 <= m < top for m in ms), where + ": mask outside the block's variables")

    if kind == "entropy":
        X, Z = t[2], t[3]
        var_masks(X, Z)
        require(w >= 0, where + ": negative weight on a Shannon term")
        require(X != 0 and X & Z == 0, where + ": X must be non-empty and disjoint from Z")
        add(X | Z, w), add(Z, -w)
        return
    if kind == "mutual":
        X, Y, Z = t[2], t[3], t[4]
        var_masks(X, Y, Z)
        require(w >= 0, where + ": negative weight on a Shannon term")
        require(X != 0 and Y != 0, where + ": X and Y must be non-empty")
        require(X & Y == 0 and X & Z == 0 and Y & Z == 0, where + ": masks must be pairwise disjoint")
        add(X | Z, w), add(Y | Z, w), add(X | Y | Z, -w), add(Z, -w)
        return
    j = t[2]
    require(0 <= j < len(steps), where + ": copy step %d does not exist" % j)
    src, G, first = steps[j]
    if kind == "independence":
        F = ((1 << len(src)) - 1) << first
        O = (1 << first) - 1
        add(F | G, w), add(O, w), add(F | O, -w), add(G, -w)
        return
    S, T, W = t[3], t[4], t[5]
    require(0 <= S < (1 << len(src)) and 0 <= T < (1 << len(src)), where + ": position mask out of range")
    require(W >= 0 and W & ~G == 0, where + ": W must be contained in the step's given")
    XS = FS = XT = FT = 0
    for p, v in enumerate(src):
        if (S >> p) & 1:
            XS |= 1 << v
            FS |= 1 << (first + p)
        if (T >> p) & 1:
            XT |= 1 << v
            FT |= 1 << (first + p)
    add(XS | FT | W, w), add(FS | XT | W, -w)


def check_object(obj):
    """Returns (bound, s, c, number of blocks, number of terms); raises Invalid."""
    require(isinstance(obj, dict) and set(obj) == {"blocks"}, "top level must be an object with the single key blocks")
    blocks = obj["blocks"]
    require(isinstance(blocks, list) and 1 <= len(blocks) <= MAX_BLOCKS, "blocks must be a list of 1 to 64 blocks")
    for bi, b in enumerate(blocks):
        require(isinstance(b, dict) and set(b) == {"copies", "terms"},
                "block %d: must be an object with exactly the keys copies, terms" % bi)
        require(isinstance(b["copies"], list) and isinstance(b["terms"], list),
                "block %d: copies and terms must be lists" % bi)
    total = sum(len(b["terms"]) for b in blocks)
    require(total <= MAX_TERMS, "%d terms, more than %d" % (total, MAX_TERMS))
    base = {}
    for bi, b in enumerate(blocks):
        steps, nvars = read_copies(b["copies"], bi)
        coef = {}
        for ti, t in enumerate(b["terms"]):
            expand_term(t, steps, nvars, coef, "block %d term %d" % (bi, ti))
        for m in sorted(coef):
            v = coef[m]
            if m > ABCD:
                require(v == 0, "block %d: coefficient %d left on auxiliary set %d" % (bi, v, m))
            else:
                base[m] = base.get(m, 0) + v
    s = base.get(AB, 0)
    require(s > 0, "coefficient of h(AB) is %d, not positive" % s)
    for m in range(1, ABCD):
        require(base.get(m, 0) == s * ING.get(m, 0),
                "coefficient of set %d is %d, expected %d (s * Ingleton)" % (m, base.get(m, 0), s * ING.get(m, 0)))
    c = base.get(ABCD, 0)
    require(c >= 0, "coefficient of h(ABCD) is negative")
    return Fraction(c, s), s, c, len(blocks), total


def check_bytes(data):
    bound, s, c, nb, nt = check_object(parse(data))
    return Result(bound, s, c, nb, nt, len(data))


def check_folder(folder):
    path = Path(folder) / "certificate.json"
    require(path.is_file(), "no certificate.json in the folder")
    with open(path, "rb") as f:
        data = f.read(MAX_BYTES + 1)
    return check_bytes(data)


def fraction_arg(text):
    if not re.fullmatch(r"[0-9]+(/[0-9]*[1-9][0-9]*)?", text):
        raise argparse.ArgumentTypeError("expected p or p/q, got %r" % text)
    return Fraction(text)


def main(argv=None):
    ap = argparse.ArgumentParser(description="Check an official-format certificate.json (Ingleton score bound).")
    ap.add_argument("folder", help="folder containing certificate.json")
    ap.add_argument("--record", type=fraction_arg, default=Fraction(19, 124), help="record to beat (default 19/124)")
    args = ap.parse_args(argv)
    try:
        r = check_folder(args.folder)
    except Exception as e:  # noqa: BLE001 - anything unexpected is INVALID, never VALID
        print("INVALID  %s" % (str(e)[:300] if isinstance(e, Invalid) else "%s: %s" % (type(e).__name__, str(e)[:300])))
        return 1
    print("VALID  bound = %s (%.12f)  strictly below record %s: %s  [%d blocks, %d terms, %d bytes]"
          % (r.bound, float(r.bound), args.record, "YES" if r.bound < args.record else "NO", r.blocks, r.terms, r.size))
    return 0


if __name__ == "__main__":
    sys.exit(main())
