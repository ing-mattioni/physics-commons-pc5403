"""make_submission.py - convert a copylp-certificate-v2 into the official certificate.json format.

Usage:  python make_submission.py OUR_CERT.json OUTPUT/certificate.json

Standard library only; exact arithmetic with fractions.Fraction.

Input: a certificate in our format v2 (see ../certificates/FORMAT.md), Ingleton objective, rows of type mono,
cmi, copy_id and copy_ci only (sym, copy_ex and mc rows are refused). Its identity is
    sum m * row(h) = bound * h(ABCD) + Ing(h).
Every multiplier is multiplied by L = lcm of all denominators (multipliers and bound), so that the official
identity holds with s = L (coefficient of h(AB)) and c = L * bound (coefficient of h(ABCD)).

Row mapping (variables and copy steps keep their numbers; masks are sums of 2^i):
  step {X, Y}                 -> {"source": sorted(X), "given": mask(Y)}  (same numbering of the new variables)
  mono i,      w = L*m        -> ["entropy", w, 2^i, mask(N - {i})]
  cmi i, j, K, w = L*m        -> ["mutual", w, 2^i, 2^j, mask(K)]                 (i, j in increasing mask order)
  copy_id step, S, T          -> ["exchange", -w, step, positions(S), 0, mask(T)]
  copy_ci step, Sp, U         -> the row is h(Sp Y U) - h(Sp Y) - h(Y U) + h(Y) = -I(Sp; U | Y), so it adds
                                 v * I(Sp; U | Y) with v = -w:
      v > 0:  ["mutual", v, mask(Sp), mask(U), mask(Y)]
      v < 0:  I(F; R | Y) = I(Sp; U | Y) + I(Sp; R - U | Y U) + I(F - Sp; R | Y Sp), F = new variables of the
              step, R = W_step - Y; emits ["independence", v, step]
              + ["mutual", -v, mask(Sp), mask(R - U), mask(Y | U)]   if R - U is not empty
              + ["mutual", -v, mask(F - Sp), mask(R), mask(Y | Sp)]  if F - Sp is not empty
      rows with U empty (identically 0) or multiplier 0 are skipped.
Terms equal up to the weight are merged (zero sums dropped). Before writing, the terms are expanded again
and the identity is checked (auxiliary coefficients 0 per block, base = s * Ing, c >= 0).
"""
import json
import re
import sys
from collections import Counter
from fractions import Fraction
from math import lcm
from pathlib import Path

ING = {1: -1, 2: -1, 3: 1, 5: 1, 6: 1, 7: -1, 9: 1, 10: 1, 11: -1, 12: -1}
TYPE_ORDER = {"entropy": 0, "mutual": 1, "independence": 2, "exchange": 3}
NUMBER = re.compile(r"-?([0-9]+)(/([0-9]+))?")


class ConversionError(Exception):
    pass


def require(cond, msg):
    if not cond:
        raise ConversionError(msg)


def no_duplicate_keys(pairs):
    keys = [k for k, _ in pairs]
    require(len(keys) == len(set(keys)), "duplicate JSON key")
    return dict(pairs)


def load_certificate(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f, object_pairs_hook=no_duplicate_keys)


def number(s):
    m = NUMBER.fullmatch(s) if isinstance(s, str) else None
    require(m is not None, "number must be a string 'p' or 'p/q': %r" % (s,))
    require(m.group(3) is None or int(m.group(3)) != 0, "zero denominator: %r" % (s,))
    return Fraction(s)


def mask(items):
    out = 0
    for v in items:
        out |= 1 << v
    return out


def var_list(obj, count, what):
    require(isinstance(obj, list) and all(type(v) is int and 0 <= v < count for v in obj),
            what + ": not a list of variables below %d" % count)
    require(len(set(obj)) == len(obj), what + ": repeated variable")
    return obj


def read_block(b, bi):
    """Steps of one block: X sorted, Y mask, first new variable, W mask, positions; and the variable count."""
    require(isinstance(b, dict) and isinstance(b.get("steps"), list), "block %d: needs a list 'steps'" % bi)
    steps = []
    count = 4
    for k, st in enumerate(b["steps"]):
        where = "block %d step %d" % (bi, k)
        require(isinstance(st, dict) and "X" in st and "Y" in st, where + ": needs X and Y")
        X = sorted(var_list(st["X"], count, where + " X"))
        Y = var_list(st["Y"], count, where + " Y")
        require(len(X) > 0, where + ": X empty")
        require(not set(X) & set(Y), where + ": X and Y intersect")
        steps.append({"X": X, "Y": mask(Y), "first": count, "W": (1 << count) - 1,
                      "new": ((1 << len(X)) - 1) << count, "pos": {x: p for p, x in enumerate(X)}})
        count += len(X)
    require(type(b.get("n")) is int and b["n"] == count, "block %d: n does not match the program" % bi)
    return steps, count


def convert(cert):
    """Our v2 certificate (dict) -> (official dict, s, c). Raises ConversionError."""
    require(isinstance(cert, dict), "top level is not an object")
    require(cert.get("format") == "copylp-certificate-v2", "only format copylp-certificate-v2 is converted")
    require(cert.get("objective") == {"type": "ingleton"}, "only the Ingleton objective is converted")
    require(isinstance(cert.get("blocks"), list) and len(cert["blocks"]) > 0, "blocks must be a non-empty list")
    blocks = [read_block(b, bi) for bi, b in enumerate(cert["blocks"])]
    bound = number(cert.get("bound"))
    require(bound >= 0, "negative bound")
    rows = cert.get("multipliers")
    require(isinstance(rows, list), "multipliers must be a list")
    parsed = []
    for e in rows:
        require(isinstance(e, dict) and isinstance(e.get("row"), dict), "multiplier entry must have a row object")
        d = e["row"]
        t = d.get("type")
        require(t in ("mono", "cmi", "copy_id", "copy_ci"), "row type %r is not converted" % (t,))
        bi = d.get("block")
        require(type(bi) is int and 0 <= bi < len(blocks), "bad block index %r" % (bi,))
        parsed.append((number(e["m"]), d, bi))
    L = lcm(bound.denominator, *(m.denominator for m, _, _ in parsed))

    merged = [dict() for _ in blocks]

    def emit(bi, kind, w, args):
        if w:
            key = (kind,) + tuple(args)
            merged[bi][key] = merged[bi].get(key, 0) + w

    for m, d, bi in parsed:
        steps, n = blocks[bi]
        t = d["type"]
        w = m * L
        require(w.denominator == 1, "internal: weight not an integer")
        w = int(w)
        if t == "mono":
            i = d.get("i")
            require(type(i) is int and 0 <= i < n, "mono: bad i")
            require(w >= 0, "mono: negative multiplier")
            emit(bi, "entropy", w, (1 << i, ((1 << n) - 1) ^ (1 << i)))
        elif t == "cmi":
            i, j = d.get("i"), d.get("j")
            require(type(i) is int and type(j) is int and 0 <= i < n and 0 <= j < n and i != j, "cmi: bad i, j")
            K = var_list(d.get("K"), n, "cmi K")
            require(i not in K and j not in K, "cmi: K contains i or j")
            require(w >= 0, "cmi: negative multiplier")
            a, b = sorted((1 << i, 1 << j))
            emit(bi, "mutual", w, (a, b, mask(K)))
        else:
            k = d.get("step")
            require(type(k) is int and 0 <= k < len(steps), "%s: bad step" % t)
            st = steps[k]
            if t == "copy_id":
                S = var_list(d.get("S"), n, "copy_id S")
                T = var_list(d.get("T"), n, "copy_id T")
                require(len(S) > 0 and all(x in st["pos"] for x in S), "copy_id: S must be a non-empty subset of X")
                require(mask(T) & ~st["Y"] == 0, "copy_id: T must be a subset of Y")
                emit(bi, "exchange", -w, (k, mask(st["pos"][x] for x in S), 0, mask(T)))
            else:
                Sp, U = mask(var_list(d.get("Sp"), n, "copy_ci Sp")), mask(var_list(d.get("U"), n, "copy_ci U"))
                R = st["W"] & ~st["Y"]
                require(Sp != 0 and Sp & ~st["new"] == 0, "copy_ci: Sp must be a non-empty subset of the new variables")
                require(U & ~R == 0, "copy_ci: U must be a subset of W - Y")
                v = -w  # weight of I(Sp; U | Y)
                if U == 0 or v == 0:
                    continue
                Y = st["Y"]
                if v > 0:
                    a, b = sorted((Sp, U))
                    emit(bi, "mutual", v, (a, b, Y))
                else:
                    emit(bi, "independence", v, (k,))
                    if R & ~U:
                        a, b = sorted((Sp, R & ~U))
                        emit(bi, "mutual", -v, (a, b, Y | U))
                    if st["new"] & ~Sp:
                        a, b = sorted((st["new"] & ~Sp, R))
                        emit(bi, "mutual", -v, (a, b, Y | Sp))

    out_blocks = []
    for (steps, _), terms in zip(blocks, merged):
        keys = sorted((k for k, w in terms.items() if w != 0), key=lambda k: (TYPE_ORDER[k[0]],) + k[1:])
        out_blocks.append({
            "copies": [{"source": st["X"], "given": st["Y"]} for st in steps],
            "terms": [[k[0], terms[k]] + list(k[1:]) for k in keys],
        })
    official = {"blocks": out_blocks}
    s, c = self_check(official)
    require(s == L and c == L * bound, "internal: s, c differ from L, L * bound")
    return official, s, c


def self_check(official):
    """Expand the official terms; returns (s, c) after checking the identity (raises ConversionError)."""
    base = {}
    for bi, b in enumerate(official["blocks"]):
        firsts, count = [], 4
        for st in b["copies"]:
            firsts.append(count)
            count += len(st["source"])
        coef = {}

        def add(msk, v):
            if msk:
                coef[msk] = coef.get(msk, 0) + v

        for t in b["terms"]:
            kind, w = t[0], t[1]
            if kind == "entropy":
                X, Z = t[2:]
                add(X | Z, w), add(Z, -w)
            elif kind == "mutual":
                X, Y, Z = t[2:]
                add(X | Z, w), add(Y | Z, w), add(X | Y | Z, -w), add(Z, -w)
            else:
                j = t[2]
                src, G, first = b["copies"][j]["source"], b["copies"][j]["given"], firsts[j]
                if kind == "independence":
                    F, O = ((1 << len(src)) - 1) << first, (1 << first) - 1
                    add(F | G, w), add(O, w), add(F | O, -w), add(G, -w)
                else:
                    S, T, W = t[3:]
                    XS = mask(v for p, v in enumerate(src) if S >> p & 1)
                    FS = mask(first + p for p in range(len(src)) if S >> p & 1)
                    XT = mask(v for p, v in enumerate(src) if T >> p & 1)
                    FT = mask(first + p for p in range(len(src)) if T >> p & 1)
                    add(XS | FT | W, w), add(FS | XT | W, -w)
        for msk, v in coef.items():
            if msk > 15:
                require(v == 0, "internal: block %d keeps coefficient %d on mask %d" % (bi, v, msk))
            else:
                base[msk] = base.get(msk, 0) + v
    s, c = base.get(3, 0), base.get(15, 0)
    require(s > 0 and c >= 0, "internal: s or c out of range")
    require(all(base.get(m, 0) == s * ING.get(m, 0) for m in range(1, 15)), "internal: base is not s * Ing")
    return s, c


def dumps(official):
    return json.dumps(official, separators=(",", ":"), ensure_ascii=True).encode("utf-8")


def max_digits(obj):
    if type(obj) is int:
        return len(str(abs(obj)))
    if isinstance(obj, list):
        return max((max_digits(x) for x in obj), default=0)
    if isinstance(obj, dict):
        return max((max_digits(x) for x in obj.values()), default=0)
    return 0


def main(argv):
    if len(argv) != 2:
        print(__doc__)
        return 2
    try:
        official, s, c = convert(load_certificate(argv[0]))
    except Exception as e:  # noqa: BLE001 - any problem with the input is a refusal
        print("REFUSED  %s: %s" % (type(e).__name__, str(e)[:300]))
        return 1
    data = dumps(official)
    out = Path(argv[1])
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_bytes(data)
    per_type = Counter(t[0] for b in official["blocks"] for t in b["terms"])
    total = sum(per_type.values())
    print("written    %s" % out.name)
    print("blocks     %d" % len(official["blocks"]))
    print("terms      " + ", ".join("%s %d" % (k, per_type.get(k, 0)) for k in TYPE_ORDER) + "; total %d" % total)
    print("file size  %d bytes" % len(data))
    print("max digits %d (largest integer in the file)" % max_digits(official))
    print("s = %d" % s)
    print("c = %d" % c)
    print("c/s = %s (%.12f)" % (Fraction(c, s), c / s))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
