"""sym_to_blocks.py - turn a one-block certificate with sym rows into a four-block certificate without them.

Standard library only. Input: a one-block certificate (copylp-certificate-v1, or v2 with a single block) of
a copy program P with sym = true and objective "ingleton". Output: a copylp-certificate-v2 file with four blocks, the images tau(P) for tau in
G = {id, (AB), (CD), (AB)(CD)}, and sym = false.

Why it is valid. Let tau act on the variables of P: base variable i -> tau(i), and the copy of x made at step
k -> the copy of tau(x) made at step k of tau(P). Applied to every row and coordinate, it maps the identity
    sum_r m_r row_r(h) = bound * h(ABCD) + Ing(h)
of P to an identity of tau(P): Shannon and copy rows go to rows of the same kind, sym(sigma, S) goes to
sym(sigma, tau S) (G is abelian), and h(ABCD) and Ing are G-invariant. Averaging the four images with weight
1/4 gives an identity over the four blocks, whose only shared coordinates are the base ones. The sym part
cancels: for each sym row, sum over tau of [h(tau sigma S) - h(tau S)] = 0, because tau -> tau sigma
permutes G. Rows that involve base variables only are the same row in every block and are merged.
The primal (if present) is carried the same way: the base part is G-invariant (it satisfied the sym rows),
block tau gets the image of the private part.

Usage:  python sym_to_blocks.py IN.json OUT.json
"""
import json
import sys
from fractions import Fraction

G = ((0, 1, 2, 3), (1, 0, 2, 3), (0, 1, 3, 2), (1, 0, 3, 2))


def relabel(steps, tau):
    """Steps of tau(P) and the variable map pi (list: old index -> new index)."""
    pi = list(tau)
    out = []
    m = 4
    for st in steps:
        X, Y = st["X"], st["Y"]
        X2 = sorted(pi[x] for x in X)
        Y2 = sorted(pi[y] for y in Y)
        for x in sorted(X):  # the t-th new variable copies the t-th smallest element of X
            pi.append(m + X2.index(pi[x]))
        out.append({"X": X2, "Y": Y2})
        m += len(X)
    return out, pi


def move(row, pi):
    """Image of a row descriptor (without block index) under the variable map pi; None for sym rows."""
    t = row["type"]
    f = lambda s: sorted(pi[v] for v in s)  # noqa: E731
    if t == "mono":
        return {"type": "mono", "i": pi[row["i"]]}
    if t == "cmi":
        i, j = sorted((pi[row["i"]], pi[row["j"]]))
        return {"type": "cmi", "i": i, "j": j, "K": f(row["K"])}
    if t == "copy_id":
        return {"type": "copy_id", "step": row["step"], "S": f(row["S"]), "T": f(row["T"])}
    if t == "copy_ci":
        return {"type": "copy_ci", "step": row["step"], "Sp": f(row["Sp"]), "U": f(row["U"])}
    if t == "sym":
        return None
    raise ValueError("row type %r not supported" % t)


def base_only(row):
    if row["type"] != "cmi":
        return False
    return max([row["i"], row["j"]] + row["K"]) < 4


def as_v1(cert):
    """A one-block v2 certificate in the v1 layout (same rows, same coordinates)."""
    if cert.get("format") != "copylp-certificate-v2":
        return cert
    if len(cert["blocks"]) != 1:
        raise ValueError("expected a single block")
    b = cert["blocks"][0]
    out = dict(cert, format="copylp-certificate-v1", n=b["n"], program={"base": 4, "steps": b["steps"],
                                                                         "text": b.get("text", "")})
    out["multipliers"] = [{"m": e["m"], "row": {k: v for k, v in e["row"].items() if k != "block"}}
                          for e in cert["multipliers"]]
    if any(e["row"].get("block", 0) != 0 for e in cert["multipliers"]):
        raise ValueError("row of another block")
    if "primal" in cert:
        out["primal"] = cert["primal"]["base"] + cert["primal"]["blocks"][0]
    return out


def convert(cert):
    cert = as_v1(cert)
    if cert.get("format") != "copylp-certificate-v1" or cert.get("objective", {}).get("type") != "ingleton":
        raise ValueError("expected a one-block Ingleton certificate (v1, or v2 with one block)")
    if cert.get("exchange") or cert.get("mc"):
        raise ValueError("exchange / mc certificates are not converted")
    steps = cert["program"]["steps"]
    blocks, pis = [], []
    for tau in G:
        st, pi = relabel(steps, tau)
        blocks.append({"steps": st, "n": cert["n"]})
        pis.append(pi)
    merged = {}  # key -> [multiplier, block, row]
    for e in cert["multipliers"]:
        m = Fraction(e["m"]) / 4
        for b, pi in enumerate(pis):
            r = move(e["row"], pi)
            if r is None:
                continue
            shared = base_only(r)
            key = (None if shared else b, json.dumps(r, sort_keys=True))
            if key in merged:
                merged[key][0] += m
            else:
                merged[key] = [m, 0 if shared else b, r]
    mults = [{"m": str(m), "row": dict(r, block=b)} for m, b, r in merged.values() if m != 0]
    out = {
        "format": "copylp-certificate-v2",
        "statement": "four blocks tau(P), tau in G = <A<->B, C<->D>, sharing the base coordinates; no sym rows; "
                     "identity: bound*h(ABCD) + Ing(h) = sum multiplier*row(h)",
        "blocks": blocks,
        "sym": False,
        "exchange": False,
        "mc": False,
        "objective": {"type": "ingleton"},
        "bound": cert["bound"],
        "multipliers": mults,
    }
    if "primal" in cert:
        base, private = [], []
        for s, v in cert["primal"]:
            (base if max(s) < 4 else private).append((s, v))
        bdict = {tuple(sorted(s)): v for s, v in base}
        for tau in G:  # the base part must be G-invariant
            for s, v in base:
                if bdict.get(tuple(sorted(tau[i] for i in s)), "0") != v:
                    raise ValueError("primal base point is not G-invariant")
        out["primal"] = {"base": [[sorted(s), v] for s, v in base],
                         "blocks": [[[sorted(pi[x] for x in s), v] for s, v in private] for pi in pis]}
    out["meta"] = {"converted_from": "copylp-certificate-v1 with sym rows (sym_to_blocks.py)",
                   "program": cert["program"].get("text", "")}
    return out


def main(argv):
    if len(argv) != 3:
        print(__doc__)
        return 2
    with open(argv[1], encoding="utf-8") as f:
        cert = json.load(f)
    out = convert(cert)
    with open(argv[2], "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    print("%s: %d multipliers in %d blocks, bound %s" % (argv[2], len(out["multipliers"]), len(out["blocks"]),
                                                         out["bound"]))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
