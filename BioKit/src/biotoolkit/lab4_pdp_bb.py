"""Lab 4: partial digest by branch and bound, and SPDP. Coordinates start at 0."""
from collections import Counter
from itertools import product

from biotoolkit.lab3_pdp_brute import distance_counter


def distances(y: int, X: list) -> Counter:
    """Distances from y to every point of X."""
    return Counter(abs(y - x) for x in X)


def partial_digest(L: list) -> tuple:
    """(sorted solutions, {"calls": .., "tested": ..})."""
    remaining = distance_counter(L)
    sols, stats = [], {"calls": 0, "tested": 0}
    if not remaining:
        return sols, stats
    w = max(remaining)
    remaining -= Counter([w])
    place(remaining, [0, w], w, sols, stats)
    sols.sort()
    return sols, stats


def place(L: Counter, X: list, w: int, sols: list, stats: dict) -> None:
    """Recursive step; appends solutions and updates stats in place."""
    stats["calls"] += 1
    if not L:
        found = sorted(X)
        if found not in sols:
            sols.append(found)
        return
    y = max(L)
    for c in sorted({y, w - y}, reverse=True):
        stats["tested"] += 1
        d = distances(c, X)
        if all(L[k] >= v for k, v in d.items()):
            place(L - d, X + [c], w, sols, stats)


def spdp(gamma: list, lam: list) -> tuple:
    """(width, candidate pairs, valid maps) for the simplified PDP."""
    g = sorted(gamma)
    if not g or len(g) % 2:
        raise ValueError("gamma must have a non-zero even number of lengths")
    half = len(g) // 2
    if half > 20:
        raise ValueError("gamma is too large (limit 40 lengths)")
    w = g[0] + g[-1]
    pairs = [(g[i], g[-1 - i]) for i in range(half)]
    want = Counter(lam)
    out = []
    for choice in product(*pairs):
        points = sorted((0, w, *choice))
        if Counter(b - a for a, b in zip(points, points[1:])) == want and points not in out:
            out.append(points)
    return w, pairs, sorted(out)
