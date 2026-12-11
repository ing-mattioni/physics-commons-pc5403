"""greedy_pool.py - greedy over many candidate blocks with the cut pool, then exact multi-block certificates.

Seed: the best single program (default: the 11/72 program). Candidates, best own value first:
  * archive_search records with value < 1/6;
  * F2 records with value < 19/124 + 0.004 that improve on their parent R (value < 5/32), if the file exists;
  * F1 records with value < 19/124 (the other winners).
J(Q) is computed in parallel against the current pool (cutpool.greedy_scan); Q is added when
J(Q) < current - 1e-7. At the end: exact multi-block certificates over the final active set, without and with
mc, each checked by verify_certificate.py (only these count as results).

Usage:  python greedy_pool.py --name G3 --workers 8
Files: 02_lavorazione/<date>_ricerca_v01/<date>_<name>_v01.log/.md/.json, certificates <date>_cert-<name>*_v01.json
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction

import copylp as C
import cutpool as CP
from search_extend import DIR, TODAY, load

QSTAR = "rs=bd:ac; tu=cd:abs; v=b:acrst; w=b:crstv; x=a:bctvw"


def candidates(log, max_archive=0):
    out = []
    arch = DIR / f"{TODAY}_archivio_v01.jsonl"
    recs = sorted((r for r in load(arch) if r.get("value") is not None and r["value"] < 1 / 6 - 1e-9),
                  key=lambda r: r["value"])
    log(f"archive: {len(recs)} programs below 1/6" + (f"; J on the best {max_archive}" if max_archive else ""))
    out += [r["program"] for r in (recs[:max_archive] if max_archive else recs)]
    f2 = DIR / f"{TODAY}_F2_v01.jsonl"
    # restriction: almost every F2 record equals its parent R (5/32 < 19/124 + 0.004); keep those that improve
    # on R, i.e. value < 5/32, which are all below 19/124 + 0.004
    recs = [r for r in load(f2) if r.get("value") is not None and r["value"] < min(19 / 124 + 0.004, 5 / 32 - 1e-9)]
    out += [r["program"] for r in sorted(recs, key=lambda r: r["value"])]
    log(f"F2: {len(recs)} records below 5/32 (improving on R; all below 19/124 + 0.004)")
    f1 = DIR / f"{TODAY}_F1_v01.jsonl"
    recs = [r for r in load(f1) if r.get("value") is not None and r["value"] < 19 / 124 - 1e-9]
    out += [r["program"] for r in sorted(recs, key=lambda r: r["value"])]
    log(f"F1: {len(recs)} winners")
    return list(dict.fromkeys(p for p in out if p != QSTAR))


def certify_set(programs, mc, path, log):
    import multiblock as MB
    from copylp_exact import certify, write_certificate
    lp = MB.build_multi(programs, mc=mc)
    cert = certify(lp, "ipm")
    write_certificate(cert, path)
    out = subprocess.run([sys.executable, str(C.VERIFIER), str(path)], capture_output=True,
                         text=True)
    log(f"exact {'with mc' if mc else 'Shannon + copy lemma'}: bound {cert.bound} = {float(cert.bound):.12f}, "
        f"optimum proved {cert.optimum_proved}; verifier exit {out.returncode}: "
        f"{out.stdout.splitlines()[0] if out.stdout else out.stderr[:200]}")
    return cert.bound, out.returncode == 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--name", default="G3")
    ap.add_argument("--seed-program", default=QSTAR)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--max-candidates", type=int, default=0)
    ap.add_argument("--max-archive", type=int, default=0, help="J only for the N best archive programs")
    a = ap.parse_args()
    logf = DIR / f"{TODAY}_{a.name}_v01.log"
    lines = []

    def log(msg):
        line = f"{dt.datetime.now():%H:%M:%S} {msg}"
        lines.append(line)
        print(line, flush=True)
        with open(logf, "a", encoding="utf-8") as f:
            f.write(line + "\n")

    cands = candidates(log, a.max_archive)
    if a.max_candidates:
        cands = cands[: a.max_candidates]
    log(f"{len(cands)} distinct candidates")
    with ProcessPoolExecutor(a.workers) as ex:
        cur, active, pool, seq = CP.greedy_scan([a.seed_program], cands, DIR / f"{TODAY}_{a.name}_pool_v01.json",
                                                ex, log=log)
    log(f"final float value {cur:.12f} ~ {C.guess_fraction(cur)} with {len(active)} blocks")
    res = {}
    for mc in (False, True):
        tag = "-mc" if mc else ""
        res[mc] = certify_set(active, mc, DIR / f"{TODAY}_cert-{a.name}{tag}_v01.json", log)
    with open(DIR / f"{TODAY}_{a.name}_v01.json", "w", encoding="utf-8") as f:
        json.dump({"active": active, "float_value": cur, "sequence": seq,
                   "exact": {"shannon_copy": str(res[False][0]), "with_mc": str(res[True][0])},
                   "verifier_pass": {"shannon_copy": res[False][1], "with_mc": res[True][1]}}, f, indent=1)
    md = [f"# {a.name}: greedy with the cut pool", "",
          f"Seed `{a.seed_program}`; {len(cands)} candidates (archive < 1/6, F2 < 19/124 + 0.004, F1 winners).", "",
          "| step | value (float) | guess | added program | J |", "|---|---|---|---|---|"]
    for k, (v, q, j) in enumerate(seq):
        md.append(f"| {k} | {v:.12f} | {C.guess_fraction(v)} | {'seed' if q is None else '`' + q + '`'} | "
                  f"{'' if j is None else f'{j:.12f}'} |")
    md += ["", f"- Exact, Shannon + copy lemma only: **{res[False][0]}** = {float(Fraction(res[False][0])):.12f}, "
           f"verifier {'PASS' if res[False][1] else 'FAIL'} (`{TODAY}_cert-{a.name}_v01.json`).",
           f"- Exact, with mc: **{res[True][0]}** = {float(Fraction(res[True][0])):.12f}, verifier "
           f"{'PASS' if res[True][1] else 'FAIL'} (`{TODAY}_cert-{a.name}-mc_v01.json`).", "", "## Log", "", "```",
           *lines, "```"]
    (DIR / f"{TODAY}_{a.name}_v01.md").write_text("\n".join(md) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
