"""search_extend.py - one extra copy step on a parent program, every LP of the family (resumable).

Family: parent + one step copying X (|X| = --xsize, any existing variables) over Z, Z a non-empty subset of
the other variables leaving at least --min-left-out of them out. LP: reduced formulation, sym on (base),
interior point + crossover, 1 thread per worker. One JSON line per program, appended as soon as it is solved,
so an interrupted run resumes where it stopped. Records: program (literature notation), program_idx, steps,
n, value, fraction (continued-fraction guess), seconds, status, rows, cols, base (15 base coordinates).
A float value is a candidate, not a result: certificates come from multiblock.py / copylp.py.

Usage (from 98_utility):
  python search_extend.py --name F1 --parent "rs=bd:ac; tu=cd:abs; v=b:acrst; w=b:crstv" --xsize 1 --min-left-out 1
  python search_extend.py --name F1 --summarize          # writes the sorted .md summary
Files: 02_lavorazione/<date>_ricerca_v01/<date>_<name>_v01.jsonl, .log (last line DONE when finished), _sintesi .md
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
from itertools import combinations

import copylp as C

TODAY = "2026-12-10"
DIR = C.OUTDIR / f"{TODAY}_ricerca_v01"
P19 = Fraction(19, 124)
BASE_NAMES = {m: "".join("ABCD"[i] for i in range(4) if m >> i & 1) for m in range(1, 16)}


def paths(name):
    stem = DIR / f"{TODAY}_{name}_v01"
    return stem.with_suffix(".jsonl"), stem.with_suffix(".log"), DIR / f"{TODAY}_{name}_sintesi_v01.md"


LETTERS = "abcd" + C.NEW_NAMES
WIN_COPY, WIN_Z = set("vasxw"), set("bw")  # what the F1 winners looked like


def family(parent, xsize, min_left_out, max_left_out=None, order="natural"):
    """Programs parent + (X over Z), |X| = xsize, Z non-empty, min_left_out <= |others - Z| <= max_left_out.
    order 'winners': copied variables among v, a, s, x, w and Z containing b and w first, then the rest;
    within each group 4 left out first, then 3/5, 2/6, ..."""
    steps, n = C.make_steps(parent)
    base = [(s.X, s.Y) for s in steps]
    out = []
    for X in combinations(range(n), xsize):
        others = [v for v in range(n) if v not in X]
        hi = len(others) - min_left_out
        lo = 1 if max_left_out is None else max(1, len(others) - max_left_out)
        for r in range(lo, hi + 1):
            for Z in combinations(others, r):
                out.append(base + [(X, Z)])
    if order == "winners":
        def key(p):
            X, Z = p[-1]
            names_x, names_z = {LETTERS[v] for v in X}, {LETTERS[v] for v in Z}
            left = n - len(X) - len(Z)
            return (not names_x <= WIN_COPY, not WIN_Z <= names_z, abs(left - 4))
        out.sort(key=key)  # stable: natural order inside each group
    return out


def base_point(lp, x) -> dict:
    return {BASE_NAMES[m]: float(sum(a * x[p] for p, a in lp.model.expr[m].items())) for m in range(1, 16)}


def solve_one(prog):
    t0 = time.perf_counter()
    lp = C.build(prog, True, None, "reduced")
    r = C.solve(lp, "ipm", threads=1)
    rec = {"program": C.format_lit(prog), "program_idx": C.format_program(prog),
           "steps": C.program_json(prog), "n": lp.n, "rows": lp.nrows, "cols": lp.ncols, "status": r.status}
    if r.status == "Optimal":
        rec.update(value=r.value, fraction=str(C.guess_fraction(r.value)), base=base_point(lp, r.x))
    rec["seconds"] = round(time.perf_counter() - t0, 3)
    return rec


def load(jsonl):
    if not jsonl.exists():
        return []
    out = []
    with open(jsonl, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if line:
                try:
                    out.append(json.loads(line))
                except json.JSONDecodeError:  # a line cut by an interruption: solved again
                    pass
    return out


def families(a):
    """List of (parent, xsize, min_left_out, max_left_out, order): from --family 'P|x|min|max|order' (repeatable)
    or from the single-family options."""
    if not a.family:
        return [(a.parent, a.xsize, a.min_left_out, a.max_left_out, a.order)]
    out = []
    for spec in a.family:
        p, x, lo, hi, order = (spec.split("|") + [""] * 5)[:5]
        out.append((p.strip(), int(x), int(lo), int(hi) if hi.strip() else None, order.strip() or "natural"))
    return out


def run(a):
    jsonl, log, _ = paths(a.name)
    DIR.mkdir(parents=True, exist_ok=True)
    done = {r["program"] for r in load(jsonl)}
    fams = families(a)
    todo, seen = [], set(done)
    for f in fams:
        for p in family(*f):
            s = C.format_lit(p)
            if s not in seen:
                seen.add(s)
                todo.append(p)
    t0 = time.perf_counter()
    with open(log, "a", encoding="utf-8") as lg, open(jsonl, "a", encoding="utf-8") as out, \
            ProcessPoolExecutor(a.workers) as ex:
        lg.write(f"{dt.datetime.now():%H:%M:%S} start {a.name}: families {fams}; {len(done)} already solved, "
                 f"{len(todo)} to solve, {a.workers} workers\n")
        lg.flush()
        futs = [ex.submit(solve_one, p) for p in todo]
        for k, f in enumerate(as_completed(futs), 1):
            out.write(json.dumps(f.result(), separators=(",", ":")) + "\n")
            out.flush()
            if k % 100 == 0 or k == len(todo):
                lg.write(f"{dt.datetime.now():%H:%M:%S} {k}/{len(todo)} solved, {time.perf_counter() - t0:.0f}s\n")
                lg.flush()
        lg.write(f"{dt.datetime.now():%H:%M:%S} DONE\n")


def summarize(a):
    jsonl, _, md = paths(a.name)
    recs = [r for r in load(jsonl) if r.get("status") == "Optimal"]
    bad = sum(1 for r in load(jsonl) if r.get("status") != "Optimal")
    recs.sort(key=lambda r: r["value"])
    thr_frac = Fraction(a.threshold)
    thr = float(thr_frac) - 1e-9
    below = [r for r in recs if r["value"] < thr]
    times = sorted(r["seconds"] for r in recs)

    def last(r):
        s = r["steps"][-1]
        pn = r["n"] - len(s["X"])  # variables of the parent
        return "".join(LETTERS[x] for x in s["X"]), pn - len(s["X"]) - len(s["Y"])

    lines = [f"# {a.name}: one extra step — sorted summary", "",
             f"File `{jsonl.name}`: {len(recs)} LPs solved ({bad} not optimal). Values are floating point "
             "(IPM + crossover): candidates, not results.", "",
             f"- Below {thr_frac} − 1e-9: **{len(below)}**. Best: {recs[0]['value']:.12f} ≈ {recs[0]['fraction']} "
             f"(`{recs[0]['program']}`)." if recs else "- no records",
             f"- Solve time per LP (s, 1 thread, {a.workers} in parallel): median {times[len(times) // 2]:.2f}, "
             f"max {times[-1]:.2f}, total {sum(times) / 3600:.2f} CPU-h." if times else "", "",
             "## Top 30", "", "| # | value | fraction | program |", "|---|---|---|---|"]
    for k, r in enumerate(recs[:30], 1):
        lines.append(f"| {k} | {r['value']:.12f} | {r['fraction']} | `{r['program']}` |")
    for title, key in (("copied variable", lambda r: last(r)[0]), ("variables left out of Z", lambda r: last(r)[1])):
        allc, bel = Counter(key(r) for r in recs), Counter(key(r) for r in below)
        best = {}
        for r in recs:
            best.setdefault(key(r), r["value"])
        lines += ["", f"## By {title}", "", f"| group | LPs | below {thr_frac} | best value |", "|---|---|---|---|"]
        for g in sorted(allc, key=lambda g: (best[g], str(g))):
            lines.append(f"| {g} | {allc[g]} | {bel[g]} | {best[g]:.12f} |")
    md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(md)


def certify_one(args):
    prog, path = args
    from copylp_exact import certify, write_certificate
    lp = C.build(C.parse_program(prog), True, None, "reduced")
    cert = certify(lp, "ipm")
    write_certificate(cert, path)
    return prog, str(cert.bound), cert.optimum_proved


def certify_below(a, best_only=False):
    """Exact certificates (verified by verify_certificate.py) for every record below the threshold - 1e-9
    (or only for the best record)."""
    import subprocess
    import sys
    jsonl, _, md = paths(a.name)
    thr = Fraction(a.threshold)
    recs = sorted((r for r in load(jsonl) if r.get("status") == "Optimal"), key=lambda r: r["value"])
    below = recs[:1] if best_only else [r for r in recs if r["value"] < float(thr) - 1e-9]
    cdir = DIR / f"{TODAY}_certificati-{a.name}_v01"
    cdir.mkdir(parents=True, exist_ok=True)
    tasks = [(r["program"], cdir / f"{TODAY}_cert-{a.name}-{k:02d}_v01.json") for k, r in enumerate(below, 1)]
    with ProcessPoolExecutor(a.workers) as ex:
        res = list(ex.map(certify_one, tasks))
    out = subprocess.run([sys.executable, str(C.VERIFIER), *[str(p) for _, p in tasks]],
                         capture_output=True, text=True)
    verdict = [ln for ln in out.stdout.splitlines() if ln.startswith(("PASS", "FAIL"))]
    title = "the best record" if best_only else f"the candidates below {thr}"
    lines = ["", f"## Exact certificates of {title} ({dt.datetime.now():%Y-%m-%d %H:%M})", "",
             f"Folder `{cdir.name}`; verifier exit code {out.returncode} "
             f"({sum(v.startswith('PASS') for v in verdict)} PASS, {sum(v.startswith('FAIL') for v in verdict)} FAIL).",
             "", "| # | exact bound | optimum proved | verifier | program |", "|---|---|---|---|---|"]
    for k, ((prog, bound, opt), v) in enumerate(zip(res, verdict), 1):
        lines.append(f"| {k} | {bound} | {opt} | {v.split()[0]} | `{prog}` |")
    with open(md, "a", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"{len(res)} certificates, verifier exit {out.returncode}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--name", required=True)
    ap.add_argument("--parent", default="")
    ap.add_argument("--xsize", type=int, default=1)
    ap.add_argument("--min-left-out", type=int, default=1)
    ap.add_argument("--max-left-out", type=int, default=None)
    ap.add_argument("--order", choices=["natural", "winners"], default="natural")
    ap.add_argument("--family", action="append", default=[],
                    help="'PARENT|xsize|min_left_out|max_left_out|order' (repeatable; replaces the options above)")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--threshold", default="19/124", help="reference value for summaries and certificates")
    ap.add_argument("--summarize", action="store_true")
    ap.add_argument("--certify-below", action="store_true",
                    help="exact certificates for all records below the threshold, appended to the summary")
    ap.add_argument("--certify-best", action="store_true", help="exact certificate of the best record")
    a = ap.parse_args()
    if a.summarize:
        summarize(a)
    if a.certify_below or a.certify_best:
        certify_below(a, best_only=a.certify_best and not a.certify_below)
    if not (a.summarize or a.certify_below or a.certify_best):
        run(a)


if __name__ == "__main__":
    main()
