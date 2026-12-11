"""cutpool.py - pool of valid base cuts, Benders separation against copy programs, J(Q), greedy (floats).

Base parameters: the 15 base coordinates reduced by sym (orbit representatives, 8 parameters), shared by
every reduced block. A cut is a vector a with a.p >= 0 for every base point p that extends to the block it
came from.
  * master(): max -Ing on the base subject to Shannon on ABCD, (mc), sym, h(ABCD)=1 and the pool;
  * block_cuts(Q): Benders loop. At the master optimum pb, solve  min s : G x + s >= 0, base(x) = pb  over
    the reduced LP of Q; if s > 0 the reduced costs d of the fixed base columns give the cut -d.p >= 0
    (y >= 0 with G^T y = -d on the base, 0 elsewhere). Every cut is validated by maximising -a.p over the
    block with h(ABCD)=1 (must be <= 1e-8) before it enters the pool;
  * J(Q): LP(Q) with the pool rows added: an upper bound on the joint value of the active blocks plus Q;
  * greedy(candidates): add Q whenever J(Q) < current - 1e-7, then re-separate all active blocks.
Floating point only: results count only through an exact multi-block certificate (multiblock.py).

Usage:  python cutpool.py --seed-program "<prog>" --candidates file.json [--log out.log]
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import time

import highspy
import numpy as np

import copylp as C
from copylp import ABCD, GE, NEG_INGLETON, mc_rows, shannon_rows
from copylp_reduced import ReducedModel, build_reduced

INF = highspy.kHighsInf


def _highs(threads=1, solver="ipm"):
    h = highspy.Highs()
    for k, v in (("output_flag", False), ("threads", threads), ("random_seed", 0), ("solver", solver)):
        h.setOptionValue(k, v)
    if solver == "ipm":
        h.setOptionValue("run_crossover", "on")
    return h


def _add_rows(h, rows, lo, up, extra_col=None):
    """rows: list of {col: coef}; optional extra column index with coefficient 1 in every row."""
    starts, idx, val = [], [], []
    for r in rows:
        starts.append(len(idx))
        for j, a in r.items():
            idx.append(j)
            val.append(float(a))
        if extra_col is not None:
            idx.append(extra_col)
            val.append(1.0)
    if rows:
        h.addRows(len(rows), np.asarray(lo, float), np.asarray(up, float), len(idx), np.array(starts, np.int32),
                  np.array(idx, np.int32), np.array(val, float))


class Pool:
    def __init__(self, sym=True, mc=False):
        self.sym, self.mc = sym, mc
        self.model = ReducedModel([], sym)
        self.nb = len(self.model.free)
        self.masks = list(self.model.free)  # mask of each base parameter
        self.cuts = []  # (np.ndarray a, tag)

    def sub(self, form):
        return self.model.substitute(form)

    def add(self, a, tag):
        self.cuts.append((np.asarray(a, float), tag))

    def save(self, path):
        with open(path, "w", encoding="utf-8") as f:
            json.dump({"sym": self.sym, "mc": self.mc, "masks": self.masks,
                       "cuts": [[list(map(float, a)), t] for a, t in self.cuts]}, f)

    @classmethod
    def load(cls, path):
        with open(path, encoding="utf-8") as f:
            d = json.load(f)
        pool = cls(d["sym"], d["mc"])
        if pool.masks != d["masks"]:
            raise ValueError("pool file has different base parameters")
        for a, t in d["cuts"]:
            pool.add(a, t)
        return pool

    def master(self):
        h = _highs(solver="simplex")
        nb = self.nb
        cost = np.zeros(nb)
        for p, v in self.sub(NEG_INGLETON).items():
            cost[p] = float(v)
        h.addCols(nb, cost, np.full(nb, -INF), np.full(nb, INF), 0, np.zeros(nb, np.int32), np.zeros(0, np.int32),
                  np.zeros(0))
        h.changeObjectiveSense(highspy.ObjSense.kMaximize)
        rows = [r for r in (self.sub(row) for _, row in shannon_rows(4)) if r]
        _add_rows(h, rows, np.zeros(len(rows)), np.full(len(rows), INF))
        if self.mc:
            eq = [r for r in (self.sub(row) for _, row in mc_rows()) if r]
            _add_rows(h, eq, np.zeros(len(eq)), np.zeros(len(eq)))
        _add_rows(h, [self.sub({ABCD: 1})], [1.0], [1.0])
        cuts = [{j: a[j] for j in range(nb) if a[j] != 0} for a, _ in self.cuts]
        _add_rows(h, cuts, np.zeros(len(cuts)), np.full(len(cuts), INF))
        h.run()
        x = np.array(h.getSolution().col_value)
        return h.getInfo().objective_function_value, x, self.base_point(x)

    def base_point(self, x):
        return {m: float(sum(a * x[p] for p, a in self.model.expr[m].items())) for m in range(1, 16)}


class Block:
    """Reduced LP of one program, with the extension LP and the validation LP kept ready."""

    def __init__(self, program, pool: Pool):
        self.program = program if isinstance(program, str) else C.format_lit(program)
        self.lp = build_reduced(C.parse_program(program), pool.sym, None, False, pool.mc)
        if list(self.lp.model.free[:pool.nb]) != pool.masks:
            raise ValueError("base parameters differ between pool and block")
        self.nb = pool.nb
        lp = self.lp
        self.ge = [lp.row(i) for i in range(lp.nrows) if lp.sense[i] == GE]
        # extension LP: min s  s.t.  G x + s >= 0, base columns fixed (bounds set per call)
        self.ext = _highs()
        n = lp.ncols
        cost = np.zeros(n + 1)
        cost[n] = 1.0
        lo, up = np.full(n + 1, -INF), np.full(n + 1, INF)
        lo[n] = 0.0
        self.ext.addCols(n + 1, cost, lo, up, 0, np.zeros(n + 1, np.int32), np.zeros(0, np.int32), np.zeros(0))
        _add_rows(self.ext, self.ge, np.zeros(len(self.ge)), np.full(len(self.ge), INF), extra_col=n)

    def extension(self, pb):
        """(s*, d_base): s* > 0 means pb does not extend; then -d_base . p >= 0 is a valid cut."""
        idx = np.arange(self.nb, dtype=np.int32)
        self.ext.changeColsBounds(self.nb, idx, np.asarray(pb, float), np.asarray(pb, float))
        self.ext.run()
        if self.ext.modelStatusToString(self.ext.getModelStatus()) != "Optimal":
            return float("inf"), None
        return self.ext.getInfo().objective_function_value, np.array(self.ext.getSolution().col_dual[: self.nb])

    def maximise(self, c_base=None, extra=()):
        """max of a linear form over the block (h(ABCD)=1): c_base over base parameters (default -Ing), plus
        optional extra GE rows over base parameters (the pool). Returns (value, x)."""
        lp = self.lp
        c = np.array([float(v) for v in lp.c]) if c_base is None else np.zeros(lp.ncols)
        if c_base is not None:
            c[: self.nb] = c_base
        h = _highs()
        n = lp.ncols
        h.addCols(n, c, np.full(n, -INF), np.full(n, INF), 0, np.zeros(n, np.int32), np.zeros(0, np.int32),
                  np.zeros(0))
        h.changeObjectiveSense(highspy.ObjSense.kMaximize)
        rows = [lp.row(i) for i in range(lp.nrows)]
        lo = np.where(lp.sense == C.NORM, 1.0, 0.0)
        up = np.where(lp.sense == GE, INF, lo)
        _add_rows(h, rows, lo, up)
        ex = [{j: a[j] for j in range(self.nb) if a[j] != 0} for a in extra]
        _add_rows(h, ex, np.zeros(len(ex)), np.full(len(ex), INF))
        h.run()
        st = h.modelStatusToString(h.getModelStatus())
        if st != "Optimal":
            raise RuntimeError(f"block LP status {st}")
        return h.getInfo().objective_function_value, np.array(h.getSolution().col_value)


def block_cuts(block: Block, pool: Pool, max_iter=80, tol=1e-8, log=None):
    """Benders loop until the master optimum extends to the block. Returns cuts added."""
    added = 0
    for _ in range(max_iter):
        v, pb, _ = pool.master()
        s, d = block.extension(pb)
        if s <= tol:
            break
        if d is None:
            raise RuntimeError("extension LP failed")
        a = -d / max(1e-300, np.abs(d).max())
        if a @ pb >= -1e-10:
            if log:
                log(f"  cut not violated at the master point ({a @ pb:.2e}); stop")
            break
        val, _ = block.maximise(c_base=-a)  # max -a.p over the block: must be <= 1e-8
        if val > 1e-8:
            if log:
                log(f"  cut rejected by validation (max violation {val:.2e}); stop")
            break
        pool.add(a, block.program)
        added += 1
    return added


def refine(blocks, pool, log=None):
    """Re-separate every active block until a full pass adds no cut."""
    while True:
        new = sum(block_cuts(b, pool, log=log) for b in blocks)
        if new == 0:
            return pool.master()[0]


def J(block: Block, pool: Pool) -> float:
    return block.maximise(extra=[a for a, _ in pool.cuts])[0]


_POOLS = {}


def j_task(args):
    """Worker: J of one program against a pool file (pool cached per process)."""
    prog, pool_path, stamp = args
    key = (pool_path, stamp)
    if key not in _POOLS:
        _POOLS.clear()
        _POOLS[key] = Pool.load(pool_path)
    pool = _POOLS[key]
    t0 = time.perf_counter()
    try:
        return prog, J(Block(prog, pool), pool), time.perf_counter() - t0
    except Exception as e:  # noqa: BLE001
        return prog, float("nan"), str(e)[:100]


def scan(programs, pool, pool_path, ex):
    """J of many programs in parallel against the current pool (saved to pool_path)."""
    pool.save(pool_path)
    stamp = len(pool.cuts)
    return list(ex.map(j_task, [(p, str(pool_path), stamp) for p in programs], chunksize=2))


def greedy_scan(seed_programs, candidates, pool_path, ex, sym=True, mc=False, log=print, gain=1e-7,
                max_blocks=8):
    """Parallel J over all candidates; add the best one with J < current - gain, re-separate, re-scan the
    candidates that were still below the old value; stop when none is left or max_blocks is reached."""
    pool = Pool(sym, mc)
    active = [Block(p, pool) for p in seed_programs]
    cur = refine(active, pool, log)
    log(f"seed {[b.program for b in active]}: master {cur:.12f} ~ {C.guess_fraction(cur)}, {len(pool.cuts)} cuts")
    seq = [(cur, None, None)]
    todo = list(dict.fromkeys(candidates))
    while todo and len(active) < max_blocks:
        t0 = time.perf_counter()
        res = [r for r in scan(todo, pool, pool_path, ex) if r[1] == r[1]]
        res.sort(key=lambda r: r[1])
        good = [r for r in res if r[1] < cur - gain]
        log(f"scan of {len(todo)} candidates: {len(good)} with J < current - {gain} "
            f"(best J {res[0][1]:.12f}) in {time.perf_counter() - t0:.0f}s" if res else "scan: nothing")
        if not good:
            break
        q, j = good[0][0], good[0][1]
        active.append(Block(q, pool))
        cur = refine(active, pool, log)
        seq.append((cur, q, j))
        log(f"ADD {q}: J {j:.12f}; master now {cur:.12f} ~ {C.guess_fraction(cur)}, {len(pool.cuts)} cuts")
        todo = [r[0] for r in good[1:]]
    return cur, [b.program for b in active], pool, seq


def greedy(seed_programs, candidates, sym=True, mc=False, logf=None, gain=1e-7):
    def log(msg):
        line = f"{dt.datetime.now():%H:%M:%S} {msg}"
        print(line, flush=True)
        if logf:
            with open(logf, "a", encoding="utf-8") as f:
                f.write(line + "\n")

    pool = Pool(sym, mc)
    active = [Block(p, pool) for p in seed_programs]
    cur = refine(active, pool, log)
    log(f"seed {[b.program for b in active]}: master {cur:.12f} ~ {C.guess_fraction(cur)}, {len(pool.cuts)} cuts")
    seq = [(cur, [b.program for b in active])]
    for q in candidates:
        t0 = time.perf_counter()
        try:
            b = Block(q, pool)
            j = J(b, pool)
        except Exception as e:  # noqa: BLE001 - a broken candidate is logged and skipped
            log(f"skip {q}: {e}")
            continue
        if j < cur - gain:
            active.append(b)
            cur = refine(active, pool, log)
            seq.append((cur, [x.program for x in active]))
            log(f"ADD {q}: J {j:.12f}; master now {cur:.12f} ~ {C.guess_fraction(cur)}, {len(pool.cuts)} cuts")
        else:
            log(f"J {j:.12f} (no gain, {time.perf_counter() - t0:.1f}s) {q}")
    return cur, [b.program for b in active], pool, seq


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed-program", action="append", required=True)
    ap.add_argument("--candidates", help="JSON list of programs (literature notation)")
    ap.add_argument("--mc", action="store_true")
    ap.add_argument("--log", default=None)
    ap.add_argument("--out", default=None, help="JSON with the final active set")
    a = ap.parse_args()
    cands = json.loads(open(a.candidates, encoding="utf-8").read()) if a.candidates else []
    cur, active, pool, seq = greedy(a.seed_program, cands, mc=a.mc, logf=a.log)
    if a.out:
        with open(a.out, "w", encoding="utf-8") as f:
            json.dump({"value": cur, "active": active, "mc": a.mc, "sequence": seq, "cuts": len(pool.cuts)}, f,
                      indent=1)


if __name__ == "__main__":
    main()
