"""catalogue_check.py - does a base point violate a catalogued non-Shannon inequality (24 relabellings)?

Catalogues are read as DATA (regular expressions only, nothing is executed):
  * DFZ 2011 (arXiv 1104.3602, nonShannon.tex, "\\item a b c d e f g h i <copy steps>"):
      a I(A;B) <= b I(A;B|C) + c I(A;C|B) + d I(B;C|A) + e I(A;B|D) + f I(A;D|B) + g I(B;D|A) + h I(C;D) + i I(C;D|A)
  * Csirmaz 2013 (arXiv 1310.4638, newineq.tex, "\\BL{c0 ... c8 <copy string>}"):
      c0 Ing + c1 I(a;b|c) + c2 I(a;b|d) + c3 I(a;c|b) + c4 I(b;c|a) + c5 I(a;d|b) + c6 I(b;d|a)
      + c7 I(c;d|a) + c8 I(c;d|b) >= 0
The point (exact fractions) is read from the primal of a certificate JSON. For every entry and permutation p
(new variable i := old variable p[i]) the inequality is evaluated exactly at the relabelled point; for each
violation the copy program is relabelled the same way (base letter i -> letter p[i]), so that it proves the
violated inequality on the original variables. Merged copies "(xy)" are not supported and are flagged.

Usage:  python catalogue_check.py --lit-dir <folder with p_1104.3602 and p_1310.4638v2> --cert <cert.json>
Writes 02_lavorazione/<date>_ricerca_v01/<date>_catalogo-hstar_v01.md and .json.
"""
from __future__ import annotations

import argparse
import itertools
import json
import re
from fractions import Fraction
from pathlib import Path

import copylp as C

TODAY = "2026-12-10"
OUT = C.OUTDIR / f"{TODAY}_ricerca_v01"


def mask(s):
    return sum(1 << "abcd".index(ch) for ch in s)


def I(h, x, y, z=""):
    g = lambda s: h.get(mask("".join(sorted(set(s)))), Fraction(0)) if s else Fraction(0)  # noqa: E731
    return g(x + z) + g(y + z) - g(x + y + z) - g(z)


def ing(h):
    return I(h, "a", "b", "c") + I(h, "a", "b", "d") + I(h, "c", "d") - I(h, "a", "b")


def dfz_value(h, c):  # rhs - lhs >= 0
    a, b, cc, d, e, f, g, hh, i = c
    return (b * I(h, "a", "b", "c") + cc * I(h, "a", "c", "b") + d * I(h, "b", "c", "a") + e * I(h, "a", "b", "d")
            + f * I(h, "a", "d", "b") + g * I(h, "b", "d", "a") + hh * I(h, "c", "d") + i * I(h, "c", "d", "a")
            - a * I(h, "a", "b"))


def cs_value(h, c):
    return (c[0] * ing(h) + c[1] * I(h, "a", "b", "c") + c[2] * I(h, "a", "b", "d") + c[3] * I(h, "a", "c", "b")
            + c[4] * I(h, "b", "c", "a") + c[5] * I(h, "a", "d", "b") + c[6] * I(h, "b", "d", "a")
            + c[7] * I(h, "c", "d", "a") + c[8] * I(h, "c", "d", "b"))


def parse_dfz(path):
    out = []
    for k, line in enumerate(re.findall(r"^\\item\s+((?:-?\d+\s+){9})(.*)$", path.read_text(encoding="latin-1"),
                                        re.M), 1):
        coefs = [int(t) for t in line[0].split()]
        steps = [s.strip().split() for s in line[1].split(".") if s.strip()]
        prog = "; ".join(f"{s[0]}={s[1]}:{s[2] if len(s) > 2 else ''}" for s in steps if len(s) >= 2)
        out.append(("DFZ", k, coefs, prog))
    return out


def parse_cs(path):
    out = []
    pat = r"\\BL\{((?:-?\d+\{\\hskip 3pt\}){8}-?\d+)\\hskip 3pt\\sf\s*(.*?)\}\\\\"
    for k, (nums, prog) in enumerate(re.findall(pat, path.read_text(encoding="latin-1")), 1):
        coefs = [int(t) for t in nums.replace("{\\hskip 3pt}", " ").split()]
        prog = prog.replace("\\allowbreak", "").split("/")[0].replace("~", "=").strip()
        prog = "; ".join(s.strip() for s in prog.split(";") if s.strip())
        out.append(("Csirmaz2013", k, coefs, prog))
    return out


def permute(h, p):
    return {m: h.get(sum(1 << p[i] for i in range(4) if m >> i & 1), Fraction(0)) for m in range(1, 16)}


def relabel_prog(prog, p):
    """Base letter i -> letter p[i] (new letters unchanged)."""
    return "".join("abcd"[p["abcd".index(ch)]] if ch in "abcd" else ch for ch in prog)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lit-dir", required=True)
    ap.add_argument("--cert", default=str(OUT / f"{TODAY}_cert-F1-best_v01.json"))
    a = ap.parse_args()
    lit = Path(a.lit_dir)
    d = json.loads(Path(a.cert).read_text(encoding="utf-8"))
    base = d["primal"]["base"] if isinstance(d["primal"], dict) else [e for e in d["primal"] if max(e[0]) < 4]
    h = {sum(1 << i for i in s): Fraction(v) for s, v in base}
    cats = parse_dfz(lit / "p_1104.3602" / "x" / "nonShannon.tex") + \
        parse_cs(lit / "p_1310.4638v2" / "x" / "newineq.tex")
    viol = []
    for src, k, coefs, prog in cats:
        f = dfz_value if src == "DFZ" else cs_value
        for p in itertools.permutations(range(4)):
            v = f(permute(h, p), coefs)
            if v < 0:
                rp = relabel_prog(prog, p)
                ok = "(" not in prog
                if ok:
                    try:
                        C.make_steps(rp)
                    except (ValueError, KeyError):
                        ok = False
                viol.append({"source": src, "entry": k, "perm": list(p), "value": str(v), "value_float": float(v),
                             "program": prog, "program_relabelled": rp, "supported": ok})
    viol.sort(key=lambda r: r["value_float"])
    n_dfz = sum(1 for c in cats if c[0] == "DFZ")
    lines = [f"# Catalogue check at the base point of `{Path(a.cert).name}`", "",
             f"Entries parsed: DFZ {n_dfz} (expected 214), Csirmaz 2013 {len(cats) - n_dfz} (expected 435); "
             "Csirmaz 2016 not available in parsable form. 24 relabellings each, exact arithmetic.", "",
             f"Violations: **{len(viol)}** (entry, permutation pairs); distinct supported relabelled programs: "
             f"{len({r['program_relabelled'] for r in viol if r['supported']})}.", ""]
    if viol:
        lines += ["| source | entry | perm | value at h* | relabelled program | supported |", "|---|---|---|---|---|---|"]
        for r in viol[:60]:
            lines.append(f"| {r['source']} | {r['entry']} | {r['perm']} | {r['value']} | `{r['program_relabelled']}` "
                         f"| {r['supported']} |")
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f"{TODAY}_catalogo-hstar_v01.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (OUT / f"{TODAY}_catalogo-hstar_v01.json").write_text(json.dumps(viol, indent=1), encoding="utf-8")
    print(f"parsed {len(cats)} entries ({n_dfz} DFZ); {len(viol)} violations")


if __name__ == "__main__":
    main()
