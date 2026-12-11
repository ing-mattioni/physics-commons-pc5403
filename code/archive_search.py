"""archive_search.py - iterated local search over copy programs with n <= 10 (own LP value, sym on).

Programs: steps copying 1 or 2 variables over a non-empty Z (never one variable over all the others),
at most 6 auxiliary variables. Values (reduced formulation, interior point) are cached by canonical form
under G (with sym, G-images have the same value) in a JSONL that doubles as the archive and makes runs
resumable. Moves: toggle one variable of a Z, change one copied variable, add a step at the end, delete a
step whose new variables are unused, swap two adjacent independent steps. Each iteration evaluates a random
sample of neighbours in parallel and moves to the best one if it is not worse (plateau moves allowed, tabu
list on canonical forms); after --patience non-improving iterations the chain is perturbed, and after
--restarts perturbations it moves to the next start. Starts: GR, R, P with each step perturbed, then (with
probability --elite) one of the 60 best cached programs, otherwise a random program.
Float values: candidates only.

Usage:  python archive_search.py --minutes 150 --workers 8
Files: 02_lavorazione/<date>_ricerca_v01/<date>_archivio_v01.jsonl and .log (last line DONE)
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import random
import time
from concurrent.futures import ProcessPoolExecutor

import copylp as C

TODAY = "2026-12-10"
DIR = C.OUTDIR / f"{TODAY}_ricerca_v01"
JSONL = DIR / f"{TODAY}_archivio_v01.jsonl"
LOG = DIR / f"{TODAY}_archivio_v01.log"
NMAX = 10
GR = "rs=bd:ac; t=c:abs; u=b:acrst"
R = "rs=bd:ac; tu=cd:abs; v=b:acrst"
P = "rs=bd:ac; tu=cd:abs; v=b:acrst; w=b:crstv"


def norm(prog):
    return tuple((tuple(sorted(X)), tuple(sorted(Y))) for X, Y in prog)


def valid(prog):
    m = 4
    for X, Y in prog:
        if not X or not Y or len(X) > 2 or set(X) & set(Y) or any(v >= m for v in X + Y):
            return False
        if len(X) == 1 and len(Y) == m - 1:  # one variable over all the others: useless
            return False
        m += len(X)
    return m <= NMAX


def nvars(prog):
    return 4 + sum(len(X) for X, _ in prog)


def renumber(prog, mapping):
    return [(tuple(mapping[v] for v in X), tuple(mapping[v] for v in Y)) for X, Y in prog]


def neighbours(prog, rng):
    prog = [tuple(map(tuple, s)) for s in prog]
    out = []
    m = 4
    for k, (X, Y) in enumerate(prog):
        for v in range(m):  # toggle v in Z
            if v in X:
                continue
            Y2 = tuple(sorted(set(Y) ^ {v}))
            out.append(prog[:k] + [(X, Y2)] + prog[k + 1:])
        for t in range(len(X)):  # change a copied variable
            for v in range(m):
                if v not in X and v not in Y:
                    X2 = tuple(sorted(X[:t] + (v,) + X[t + 1:]))
                    out.append(prog[:k] + [(X2, Y)] + prog[k + 1:])
        m += len(X)
    n = nvars(prog)
    for _ in range(6):  # add a random step at the end
        size = rng.choice((1, 2))
        if n + size > NMAX:
            continue
        X = tuple(sorted(rng.sample(range(n), size)))
        rest = [v for v in range(n) if v not in X]
        Y = tuple(sorted(rng.sample(rest, rng.randint(1, len(rest)))))
        out.append(prog + [(X, Y)])
    starts = [4]
    for X, _ in prog:
        starts.append(starts[-1] + len(X))
    for k in range(len(prog)):  # delete step k if its new variables are not used later
        new = set(range(starts[k], starts[k + 1]))
        if any(new & (set(X) | set(Y)) for X, Y in prog[k + 1:]):
            continue
        shift = starts[k + 1] - starts[k]
        mapping = {v: (v if v < starts[k] else v - shift) for v in range(n) if v not in new}
        out.append(prog[:k] + renumber(prog[k + 1:], mapping))
    for k in range(len(prog) - 1):  # swap steps k, k+1 if k+1 does not use k's new variables
        a, b = prog[k], prog[k + 1]
        newa = set(range(starts[k], starts[k + 1]))
        if newa & (set(b[0]) | set(b[1])):
            continue
        la, lb = len(a[0]), len(b[0])
        mapping = {v: v for v in range(n)}
        for v in range(starts[k], starts[k + 1]):
            mapping[v] = v + lb
        for v in range(starts[k + 1], starts[k + 2]):
            mapping[v] = v - la
        out.append(prog[:k] + [b] + [renumber([a], mapping)[0]] + renumber(prog[k + 2:], mapping))
    return [norm(p) for p in out if valid(norm(p))]


def random_program(rng):
    prog, n = [], 4
    while True:
        size = rng.choice((1, 2))
        if n + size > NMAX or (prog and rng.random() < 0.25):
            break
        X = tuple(sorted(rng.sample(range(n), size)))
        rest = [v for v in range(n) if v not in X]
        Y = tuple(sorted(rng.sample(rest, rng.randint(1, len(rest)))))
        if valid(prog + [(X, Y)]):
            prog.append((X, Y))
            n += size
    return norm(prog) if prog else norm([((2,), (0, 1))])


def evaluate(prog):
    t0 = time.perf_counter()
    lp = C.build(list(prog), True, None, "reduced")
    r = C.solve(lp, "ipm", threads=1)
    return {"canon": C.canonical(list(prog)), "program": C.format_lit(list(prog)), "steps": C.program_json(list(prog)),
            "n": lp.n, "status": r.status, "value": r.value if r.status == "Optimal" else None,
            "seconds": round(time.perf_counter() - t0, 3)}


class Cache:
    def __init__(self):
        self.val = {}
        if JSONL.exists():
            for line in JSONL.read_text(encoding="utf-8").splitlines():
                try:
                    r = json.loads(line)
                except json.JSONDecodeError:
                    continue
                self.val[tuple((tuple(x), tuple(y)) for x, y in r["canon"])] = r["value"]

    def elite(self, k=60):
        """The k best cached programs (canonical forms are programs themselves)."""
        good = sorted((v, c) for c, v in self.val.items() if v is not None)
        return [norm(c) for _, c in good[:k]]

    def key(self, prog):
        return C.canonical(list(prog))

    def evaluate_many(self, progs, ex):
        keys = {}
        for p in progs:
            keys.setdefault(self.key(p), p)
        todo = [p for k, p in keys.items() if k not in self.val]
        with open(JSONL, "a", encoding="utf-8") as f:
            for rec in ex.map(evaluate, todo):
                self.val[tuple((tuple(x), tuple(y)) for x, y in rec["canon"])] = rec["value"]
                f.write(json.dumps(rec, separators=(",", ":")) + "\n")
        return [(p, self.val[self.key(p)]) for p in progs]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--minutes", type=float, default=150)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--sample", type=int, default=24)
    ap.add_argument("--patience", type=int, default=6)
    ap.add_argument("--restarts", type=int, default=3)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--elite", type=float, default=0.7, help="probability of restarting from the 60 best programs")
    ap.add_argument("--skip-starts", action="store_true", help="do not replay the fixed starts")
    a = ap.parse_args()
    DIR.mkdir(parents=True, exist_ok=True)
    rng = random.Random(a.seed)
    cache = Cache()
    t_end = time.time() + 60 * a.minutes
    pstar = norm(C.parse_program(P))
    starts = [norm(C.parse_program(GR)), norm(C.parse_program(R))]
    starts += [p for p in neighbours(pstar, rng)][:12]
    if a.skip_starts:
        starts = []
    log = open(LOG, "a", encoding="utf-8")

    def say(msg):
        log.write(f"{dt.datetime.now():%H:%M:%S} {msg}\n")
        log.flush()

    say(f"start: {len(cache.val)} cached, {a.workers} workers, {a.minutes} min")
    best = (1.0, None)
    with ProcessPoolExecutor(a.workers) as ex:
        chain = 0
        while time.time() < t_end:
            if chain < len(starts):
                cur = starts[chain]
            elif rng.random() < a.elite:  # restart from the elite archive
                cur = rng.choice(cache.elite())
            else:
                cur = random_program(rng)
            chain += 1
            (cur, v), = cache.evaluate_many([cur], ex)
            if v is None:
                continue
            tabu, stall, restarts = [cache.key(cur)], 0, 0
            while time.time() < t_end and restarts <= a.restarts:
                nb = neighbours(cur, rng)
                rng.shuffle(nb)
                nb = [p for p in nb if cache.key(p) not in tabu][: a.sample]
                if not nb:
                    break
                res = [(p, w) for p, w in cache.evaluate_many(nb, ex) if w is not None]
                if not res:
                    break
                wbest = min(w for _, w in res)
                cand = [p for p, w in res if w <= wbest + 1e-10]
                nxt = rng.choice(cand)
                if wbest < v - 1e-10:
                    stall = 0
                else:
                    stall += 1
                if wbest <= v + 1e-10:  # improvement or plateau move
                    cur, v = nxt, wbest
                    tabu = (tabu + [cache.key(cur)])[-50:]
                if v < best[0] - 1e-10:
                    best = (v, C.format_lit(list(cur)))
                    say(f"new best {v:.12f} ~ {C.guess_fraction(v)}  {best[1]}")
                if stall >= a.patience:  # perturb: two random moves
                    for _ in range(2):
                        nbs = neighbours(cur, rng)
                        if nbs:
                            cur = rng.choice(nbs)
                    (cur, v), = cache.evaluate_many([cur], ex)
                    if v is None:
                        break
                    stall, restarts = 0, restarts + 1
            below = sum(1 for w in cache.val.values() if w is not None and w < 1 / 6 - 1e-9)
            say(f"chain {chain} done; cache {len(cache.val)}, below 1/6: {below}, best {best[0]:.12f}")
    say("DONE")


if __name__ == "__main__":
    main()
