"""greedy_intersect.py - greedy intersection (multi-block LP) of the candidates of a search_extend family.

Cut = records of the family with value < 19/124 - 1e-9. S = {best}. Repeat: h* = base optimum of the joint LP
of S; screen the candidates of Cut with extension_gap(q, h*) (min uniform relaxation s of the Shannon rows
that lets h* extend to q; s > 1e-7: q cuts h*); evaluate the joint LP of S + {q} for up to 16 of the most
infeasible ones and add the best. Stop when the gain is below 1e-7, |S| = 8, or no candidate cuts h*.
Then exact multi-block certificates for the final S and for the best single program, checked with
verify_certificate.py. Files in 02_lavorazione/<date>_ricerca_v01/: <date>_<name>_greedy_v01.log/.md,
certificates <date>_cert-<name>-greedy_v01.json and <date>_cert-<name>-best_v01.json.

Usage:  python greedy_intersect.py --name F1 [--workers 8] [--max-screen 0]
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import copylp as C
import multiblock as MB
from search_extend import DIR, P19, TODAY, load, paths

TOL_GAIN, TOL_CUT, MAX_BLOCKS, MAX_EVAL = 1e-7, 1e-7, 8, 16


def gap_task(args):
    prog, hstar = args
    t0 = time.perf_counter()
    return prog, MB.extension_gap(prog, hstar), time.perf_counter() - t0


def joint_task(progs):
    t0 = time.perf_counter()
    v, h, _, _ = MB.joint(progs)
    return progs, v, h, time.perf_counter() - t0


def certify_and_verify(progs, path, log):
    from copylp_exact import certify, write_certificate
    lp = MB.build_multi(progs)
    cert = certify(lp, "ipm")
    write_certificate(cert, path)
    out = subprocess.run([sys.executable, str(C.VERIFIER), str(path)], capture_output=True,
                         text=True)
    log(f"certificate {path.name}: bound {cert.bound} = {float(cert.bound):.12f}, optimum proved "
        f"{cert.optimum_proved}, {cert.time:.1f}s; verifier: {out.stdout.splitlines()[0] if out.stdout else out.stderr}")
    return cert, out.returncode == 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--name", default="F1")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--max-screen", type=int, default=0, help="screen only the N best candidates (0 = all)")
    a = ap.parse_args()
    jsonl, _, _ = paths(a.name)
    logf = DIR / f"{TODAY}_{a.name}_greedy_v01.log"
    md = DIR / f"{TODAY}_{a.name}_greedy_v01.md"
    lines = []

    def log(msg):
        msg = f"{dt.datetime.now():%H:%M:%S} {msg}"
        lines.append(msg)
        with open(logf, "a", encoding="utf-8") as f:
            f.write(msg + "\n")

    recs = sorted((r for r in load(jsonl) if r.get("status") == "Optimal"), key=lambda r: r["value"])
    cut = [r for r in recs if r["value"] < float(P19) - 1e-9]
    log(f"{a.name}: {len(recs)} records, Cut = {len(cut)} candidates below 19/124 - 1e-9")
    if not cut:
        log("Cut is empty: no extra step improves on 19/124; greedy intersection skipped")
        md.write_text("# Greedy intersection\n\nCut is empty: no candidate below 19/124. Skipped.\n", encoding="utf-8")
        return
    pool = cut if not a.max_screen else cut[: a.max_screen]
    S = [cut[0]["program"]]
    v, hstar, _, _ = MB.joint(S)
    seq = [(1, v, S[0], None)]
    log(f"|S|=1 value {v:.12f} ~ {C.guess_fraction(v)} start {S[0]}")
    with ProcessPoolExecutor(a.workers) as ex:
        while len(S) < MAX_BLOCKS:
            t0 = time.perf_counter()
            cand = [r["program"] for r in pool if r["program"] not in S]
            gaps = list(ex.map(gap_task, [(q, hstar) for q in cand], chunksize=4))
            cutting = sorted([g for g in gaps if g[1] > TOL_CUT], key=lambda g: -g[1])
            log(f"screen: {len(cand)} candidates, {len(cutting)} cut h* (max gap "
                f"{cutting[0][1] if cutting else 0:.3e}), {time.perf_counter() - t0:.0f}s, "
                f"median LP {sorted(g[2] for g in gaps)[len(gaps) // 2]:.1f}s")
            if not cutting:
                log("stop: no candidate cuts h*")
                break
            t0 = time.perf_counter()
            trials = list(ex.map(joint_task, [S + [q] for q, _, _ in cutting[:MAX_EVAL]]))
            best = min(trials, key=lambda t: t[1])
            log(f"evaluated {len(trials)} joint LPs with {len(S) + 1} blocks in {time.perf_counter() - t0:.0f}s "
                f"(slowest {max(t[3] for t in trials):.0f}s); best {best[1]:.12f}")
            if v - best[1] < TOL_GAIN:
                log(f"stop: gain {v - best[1]:.2e} < {TOL_GAIN}")
                break
            S, v, hstar = best[0], best[1], best[2]
            seq.append((len(S), v, S[-1], next(g for g in cutting if g[0] == S[-1])[1]))
            log(f"|S|={len(S)} value {v:.12f} ~ {C.guess_fraction(v)} added {S[-1]}")
    log("final S: " + " || ".join(S))
    cert_S, ok_S = certify_and_verify(S, DIR / f"{TODAY}_cert-{a.name}-greedy_v01.json", log)
    cert_1, ok_1 = certify_and_verify([cut[0]["program"]], DIR / f"{TODAY}_cert-{a.name}-best_v01.json", log)
    out = [f"# {a.name}: greedy intersection", "",
           f"Cut: {len(cut)} candidates below 19/124 (screened: {len(pool)}). Joint LPs: reduced blocks sharing "
           "the 15 base coordinates, `sym` on, interior point + crossover.", "",
           "| blocks | value (float) | guess | added program | gap of h* |", "|---|---|---|---|---|"]
    for k, val, prog, g in seq:
        out.append(f"| {k} | {val:.12f} | {C.guess_fraction(val)} | `{prog}` | {'' if g is None else f'{g:.2e}'} |")
    out += ["", f"- Final S, exact certificate: **{cert_S.bound}** = {float(cert_S.bound):.12f}, optimum proved "
            f"{cert_S.optimum_proved}, verifier {'PASS' if ok_S else 'FAIL'}.",
            f"- Best single program `{cut[0]['program']}`: **{cert_1.bound}** = {float(cert_1.bound):.12f}, "
            f"optimum proved {cert_1.optimum_proved}, verifier {'PASS' if ok_1 else 'FAIL'}.",
            f"- Gain of the intersection over the best single program: {float(cert_1.bound - cert_S.bound):.3e}.",
            "", "## Log", "", "```", *lines, "```"]
    md.write_text("\n".join(out) + "\n", encoding="utf-8")
    log("written " + md.name)
    print(json.dumps({"final": str(cert_S.bound), "single": str(cert_1.bound)}))


if __name__ == "__main__":
    main()
