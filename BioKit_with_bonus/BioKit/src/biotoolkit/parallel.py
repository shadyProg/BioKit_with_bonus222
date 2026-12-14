"""Bonus A - parallel exponential search (stdlib: concurrent.futures).

Every function here returns EXACTLY what its serial counterpart returns
(same solutions, same order, same counters). ``jobs <= 1`` runs the serial
core function directly, so no process pool is created.

INDEXING CONVENTION
-------------------
Same as the serial modules: motif start vectors are 1-BASED, permutation
reversals are 1-BASED inclusive, map coordinates are base pairs.

Work is split on the FIRST decision of each search (first interior site /
first motif start / BFS frontier chunk) and the partial results are merged
in the serial order, which is what guarantees exact parity.

Always call these from code guarded by ``if __name__ == "__main__":``
(the console scripts and ``python -m biotoolkit`` already are) because
worker processes may be started with the "spawn" method.
"""
import random
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations

from . import lab3_pdp_brute as L3
from . import lab5_motif_score as L5
from . import lab7_rearrangements as L7

SEED = 42


def _pool(jobs):
    return ProcessPoolExecutor(max_workers=jobs)


# ------------------------------------------------------------ brute force PDP
def _pdp_chunk(args):
    """Test every combination that starts with cand[first]."""
    cand, first, k, w, target = args
    sols, tested = [], 0
    head = cand[first]
    for rest in combinations(cand[first + 1:], k - 1):
        tested += 1
        X = sorted((0, w, head) + rest)
        if L3.delta_multiset(X) == target:
            sols.append(X)
    return sols, tested


def parallel_brute_force_pdp(L, jobs=1):
    """Parallel L3.brute_force_pdp_stats -> (solutions, candidates_tested)."""
    L = sorted(L)
    n = L3.n_from_len(len(L)) if L else None
    if jobs <= 1 or n is None or n - 2 < 1:
        return L3.brute_force_pdp_stats(L)
    w, target = L[-1], Counter(L)
    cand = sorted(v for v in set(L) if v < w)
    k = n - 2
    tasks = [(cand, i, k, w, target) for i in range(len(cand) - k + 1)]
    sols, tested = [], 0
    with _pool(jobs) as ex:
        for s, t in ex.map(_pdp_chunk, tasks):          # map keeps task order
            sols += s
            tested += t
    return sols, tested


# ---------------------------------------------------------------- motif search
def _motif_chunk(args):
    dna, l, pos = args
    fixed = [dna[0][pos - 1:pos - 1 + l]] + list(dna[1:])   # only one window
    vec, sc = L5.brute_force_motif(fixed, l)
    return ((pos,) + tuple(vec[1:]), sc) if vec else ((), -1)


def parallel_brute_force_motif(dna, l, jobs=1):
    """Parallel L5.brute_force_motif -> (1-based start vector, score)."""
    dna = [s.upper() for s in dna]
    if jobs <= 1 or len(dna) < 2 or not L5._usable(dna, l):
        return L5.brute_force_motif(dna, l)
    tasks = [(dna, l, p) for p in range(1, len(dna[0]) - l + 2)]
    best, bs = (), -1
    with _pool(jobs) as ex:
        for vec, sc in ex.map(_motif_chunk, tasks):
            if sc > bs:                    # strict: earliest first start wins ties
                best, bs = vec, sc
    return best, bs


# ------------------------------------------------------ reversal distance (BFS)
def _expand(chunk):
    out = set()
    n = len(chunk[0])
    for p in chunk:
        for i in range(1, n):
            for j in range(i + 1, n + 1):
                out.add(L7.reverse(p, i, j))
    return out


def parallel_bfs_distances(n, jobs=1):
    """Parallel L7.bfs_distances(n): level-synchronous BFS -> same dict."""
    if jobs <= 1 or n < 3:
        return L7.bfs_distances(n)
    ident = tuple(range(1, n + 1))
    dist = {ident: 0}
    frontier, d = [ident], 0
    with _pool(jobs) as ex:
        while frontier:
            size = max(1, len(frontier) // (jobs * 4))
            chunks = [frontier[i:i + size] for i in range(0, len(frontier), size)]
            d += 1
            nxt = set()
            for part in ex.map(_expand, chunks):
                nxt |= part
            frontier = sorted(p for p in nxt if p not in dist)
            for p in frontier:
                dist[p] = d
    return dist


def distance_histogram(dist):
    """{distance: number of permutations} from a bfs_distances dict."""
    return dict(sorted(Counter(dist.values()).items()))


# ------------------------------------------------------------------ benchmark
def make_pdp_instance(n, w=60):
    """Reproducible random n-site map (seed 42) -> sorted distance list L."""
    rng = random.Random(SEED)
    X = sorted([0, w] + rng.sample(range(1, w), n - 2))
    return sorted(L3.delta_multiset(X).elements())


def make_motif_instance(t=5, length=24):
    rng = random.Random(SEED)
    return ["".join(rng.choice("ACGT") for _ in range(length)) for _ in range(t)]


WORKLOADS = {
    "pdp": ("brute_force_pdp (9-site map)",
            lambda j: parallel_brute_force_pdp(make_pdp_instance(9), j)),
    "motif": ("brute_force_motif (5 seqs, l=6)",
              lambda j: parallel_brute_force_motif(make_motif_instance(5, 24), 6, j)),
    "bfs": ("reversal-distance counting (n=7)",
            lambda j: distance_histogram(parallel_bfs_distances(7, j))),
}


def benchmark(workload, jobs_list=(1, 2, 4, 8)):
    """Time a workload for each K; check parity with K=1.

    Returns [(K, seconds, speedup, parity_ok)]. Timing varies between runs
    (it is wall-clock); the RESULT compared for parity is deterministic.
    """
    fn = WORKLOADS[workload][1]
    rows, base, ref = [], None, None
    for k in jobs_list:
        t0 = time.perf_counter()
        res = fn(k)
        dt = time.perf_counter() - t0
        if ref is None:
            ref, base = res, dt
        rows.append((k, dt, base / dt if dt > 0 else float("inf"), res == ref))
    return rows


def format_benchmark(workload, rows):
    lines = [f"benchmark: {WORKLOADS[workload][0]}",
             "jobs  seconds  speedup  parity"]
    for k, dt, sp, ok in rows:
        lines.append(f"{k:>4}  {dt:7.3f}  {sp:6.2f}x  {'OK' if ok else 'MISMATCH'}")
    return "\n".join(lines)
