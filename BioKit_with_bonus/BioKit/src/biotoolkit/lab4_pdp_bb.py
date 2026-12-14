"""Lab 4 - Restriction mapping by branch and bound (PLACE) and SPDP.

Owner: <Mari>   Reviewer: <Shady>   (record this in contract.md)

INDEXING CONVENTION
-------------------
No sequence indices. Maps are sorted lists of site COORDINATES in base pairs.
Multisets are collections.Counter (multiplicities are checked, not just
membership).

EDGE-CASE CONTRACT
------------------
* Empty L -> partial_digest returns ([], {"calls": 0, "tested": 0}).
* Invalid L (length not n(n-1)/2) -> no solutions, no crash.
* spdp: empty / odd-length gamma, or pairs that do not all sum to w
  -> (w, pairs, []) with no crash.
* Never modifies the caller's L or X (copies via Counter subtraction / list +).
"""
from collections import Counter
from itertools import product


def distances(y, X):
    """Counter of |y - x| for every x in X."""
    return Counter(abs(y - x) for x in X)


def partial_digest(L):
    """PLACE algorithm. Returns (solutions, stats).

    stats = {"calls": recursive calls, "tested": candidate placements tested}
    (y and w-y counted separately, once if equal).
    """
    stats = {"calls": 0, "tested": 0}
    L = Counter(L)
    if not L:
        return [], stats
    w = max(L)
    L[w] -= 1
    if L[w] == 0:
        del L[w]
    sols = []
    place(L, [0, w], w, sols, stats)
    return sols, stats


def place(L, X, w, sols, stats):
    """Recursive PLACE step. Appends sorted solutions to `sols`."""
    stats["calls"] += 1
    if not L:
        sols.append(sorted(X))
        return
    y = max(L)
    for c in sorted({y, w - y}, reverse=True):
        stats["tested"] += 1
        d = distances(c, X)
        if all(L[k] >= v for k, v in d.items()):
            place(L - d, X + [c], w, sols, stats)


def spdp(gamma, lam):
    """Simplified PDP. Returns (w, pairs, maps).

    gamma: short digest (2N values), lam: long-digest fragment lengths.
    pairs = (gamma_i, gamma_{2N-i+1}) each summing to w; one point is chosen
    from each pair and maps whose fragments equal lam are kept (deduplicated).
    """
    g = sorted(gamma)
    if not g or len(g) % 2:
        return (g[0] + g[-1] if g else 0), [], []
    N, w = len(g) // 2, g[0] + g[-1]
    pairs = [(g[i], g[-1 - i]) for i in range(N)]
    if any(a + b != w for a, b in pairs):
        return w, pairs, []
    target, out = Counter(lam), []
    for ch in product(*pairs):
        pts = sorted((0, w, *ch))
        if Counter(b - a for a, b in zip(pts, pts[1:])) == target and pts not in out:
            out.append(pts)
    return w, pairs, out
