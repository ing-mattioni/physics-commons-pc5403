"""screen_cuts.py - resumable overnight screen: which programs cut off the optimum of a seed program?

1. Seed the cut pool with the seed program (default: the 185/1212 six-step program S6); log the master value
   and the size of the pool's optimal face (one LP per base parameter and direction).
2. Candidates, in order: the 32 F1 winners; the G3 candidates (best 4,000 archive programs, F2 improvers,
   F1 winners); all remaining F1 programs (P plus one fifth step, 5,100 in total).
3. J(Q) = LP value of Q with the pool rows, for every candidate (2 worker processes by default), one JSON line
   per candidate, so that an interrupted run resumes.
4. At the end: greedy (add the best cutter, rebuild the pool, re-screen the other cutters; at most 3 blocks in
   total), then the exact multi-block certificate of the final set and the verdict of verify_certificate.py.
The log ends with DONE. Floats are candidates; only the final certificate is a result.

Usage (from 98_utility):
  python screen_cuts.py --name G4 --workers 2          # run or resume
  python screen_cuts.py --name G4 --status             # one-line state at any time
Files: 02_lavorazione/<date>_ricerca_v01/<date>_<name>_v01.jsonl/.log, _pool_v01.json, cert-<name>_v01.json
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import highspy
import numpy as np

import copylp as C
import cutpool as CP
from search_extend import DIR, TODAY, load

S6 = "rs=bd:ac; tu=cd:abs; v=b:acrst; w=b:crstv; x=a:bctvw; y=a:bctvwx"
GAIN, MAX_BLOCKS = 1e-7, 3


def files(name):
    stem = DIR / f"{TODAY}_{name}"
    return (stem.with_name(stem.name + "_v01.jsonl"), stem.with_name(stem.name + "_v01.log"),
            stem.with_name(stem.name + "_pool_v01.json"), DIR / f"{TODAY}_cert-{name}_v01.json")


def candidates():
    f1 = sorted((r for r in load(DIR / f"{TODAY}_F1_v01.jsonl") if r.get("value") is not None),
                key=lambda r: (r["value"], r["program"]))
    winners = [r["program"] for r in f1 if r["value"] < 19 / 124 - 1e-9]
    import greedy_pool
    g3 = greedy_pool.candidates(lambda m: None, 4000)
    rest = [r["program"] for r in f1]
    return list(dict.fromkeys(winners + g3 + rest))


def face_size(pool):
    """Largest range of a base parameter over the master's optimal face (0: a single point)."""
    v, _, _ = pool.master()
    nb = pool.nb
    ing = np.zeros(nb)
    for p, a in pool.sub(C.NEG_INGLETON).items():
        ing[p] = float(a)
    widest = 0.0
    for j in range(nb):
        vals = []
        for sense in (highspy.ObjSense.kMinimize, highspy.ObjSense.kMaximize):
            h = CP._highs(solver="simplex")
            c = np.zeros(nb)
            c[j] = 1.0
            h.addCols(nb, c, np.full(nb, -CP.INF), np.full(nb, CP.INF), 0, np.zeros(nb, np.int32),
                      np.zeros(0, np.int32), np.zeros(0))
            h.changeObjectiveSense(sense)
            rows = [r for r in (pool.sub(row) for _, row in C.shannon_rows(4)) if r]
            CP._add_rows(h, rows, np.zeros(len(rows)), np.full(len(rows), CP.INF))
            CP._add_rows(h, [pool.sub({C.ABCD: 1})], [1.0], [1.0])
            CP._add_rows(h, [{k: ing[k] for k in range(nb) if ing[k]}], [v - 1e-9], [CP.INF])
            cuts = [{k: a[k] for k in range(nb) if a[k] != 0} for a, _ in pool.cuts]
            CP._add_rows(h, cuts, np.zeros(len(cuts)), np.full(len(cuts), CP.INF))
            h.run()
            vals.append(h.getInfo().objective_function_value)
        widest = max(widest, vals[1] - vals[0])
    return widest


def status(name):
    jsonl, log, _, _ = files(name)
    recs = [r for r in load(jsonl) if "J" in r]
    total = len(candidates())
    last = log.read_text(encoding="utf-8").splitlines()[-1] if log.exists() else "(no log)"
    seed = next((ln for ln in log.read_text(encoding="utf-8").splitlines() if "master" in ln), "") if log.exists() else ""
    ok = [r for r in recs if r["J"] == r["J"]]
    best = min(ok, key=lambda r: r["J"]) if ok else None
    ref = float(seed.split("master ")[1].split()[0]) if "master " in seed else None
    cut = [r for r in ok if ref is not None and r["J"] < ref - GAIN]
    print(f"{name}: {len(recs)}/{total} candidates screened, {len(cut)} cutters"
          + (f", best J {best['J']:.12f} ({best['program']})" if best else "") + f" | last log line: {last}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--name", default="G4")
    ap.add_argument("--seed-program", default=S6)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--status", action="store_true")
    a = ap.parse_args()
    if a.status:
        status(a.name)
        return
    jsonl, logf, poolf, certf = files(a.name)
    DIR.mkdir(parents=True, exist_ok=True)

    def log(msg):
        with open(logf, "a", encoding="utf-8") as f:
            f.write(f"{dt.datetime.now():%H:%M:%S} {msg}\n")

    # 1. seed pool (reused if present)
    if poolf.exists():
        pool = CP.Pool.load(poolf)
        log(f"resume: pool {poolf.name} with {len(pool.cuts)} cuts")
    else:
        t0 = time.perf_counter()
        pool = CP.Pool()
        CP.refine([CP.Block(a.seed_program, pool)], pool)
        pool.save(poolf)
        log(f"seed {a.seed_program}: {len(pool.cuts)} cuts in {time.perf_counter() - t0:.0f}s")
    cur = pool.master()[0]
    log(f"master {cur:.12f} ~ {C.guess_fraction(cur)}; widest range of a base parameter on the optimal face: "
        f"{face_size(pool):.2e}")
    # 2-3. screen
    cands = candidates()
    done = {r["program"] for r in load(jsonl)}
    todo = [q for q in cands if q not in done]
    log(f"{len(cands)} candidates, {len(done)} already screened, {len(todo)} to screen, {a.workers} workers")
    stamp = len(pool.cuts)
    t0 = time.perf_counter()
    with ProcessPoolExecutor(a.workers) as ex, open(jsonl, "a", encoding="utf-8") as out:
        for k, (q, j, s) in enumerate(ex.map(CP.j_task, [(q, str(poolf), stamp) for q in todo]), 1):
            out.write(json.dumps({"program": q, "J": j, "seconds": s if isinstance(s, float) else None,
                                  "error": None if isinstance(s, float) else s}) + "\n")
            out.flush()
            if j == j and j < cur - GAIN:
                log(f"CUTTER J {j:.12f} ~ {C.guess_fraction(j)}  {q}")
            if k % 100 == 0:
                log(f"{k}/{len(todo)} screened, {time.perf_counter() - t0:.0f}s")
        # 4. greedy on the cutters
        recs = [r for r in load(jsonl) if r.get("J") is not None and r["J"] == r["J"]]
        cutters = sorted((r for r in recs if r["J"] < cur - GAIN), key=lambda r: r["J"])
        log(f"screen finished: {len(recs)} values, {len(cutters)} cutters")
        if not cutters:
            log("nothing cuts the seed optimum; no greedy, no certificate")
            log("DONE")
            return
        active = [CP.Block(a.seed_program, pool)]
        todo = [r["program"] for r in cutters]
        while todo and len(active) < MAX_BLOCKS:
            res = [r for r in CP.scan(todo, pool, poolf, ex) if r[1] == r[1]]
            res.sort(key=lambda r: r[1])
            if not res or res[0][1] >= cur - GAIN:
                break
            active.append(CP.Block(res[0][0], pool))
            cur = CP.refine(active, pool)
            log(f"ADD {res[0][0]}: J {res[0][1]:.12f}; joint now {cur:.12f} ~ {C.guess_fraction(cur)}")
            todo = [r[0] for r in res[1:] if r[1] < cur - GAIN]
    # 5. exact multi-block certificate
    import multiblock as MB
    from copylp_exact import certify, write_certificate
    progs = [b.program for b in active]
    cert = certify(MB.build_multi(progs), "ipm")
    write_certificate(cert, certf)
    out = subprocess.run([sys.executable, str(C.VERIFIER), str(certf)], capture_output=True,
                         text=True)
    log(f"exact certificate of {progs}: bound {cert.bound} = {float(cert.bound):.12f}, optimum proved "
        f"{cert.optimum_proved}; verifier exit {out.returncode}: "
        f"{out.stdout.splitlines()[0] if out.stdout else out.stderr[:200]}")
    log("DONE")


if __name__ == "__main__":
    main()
