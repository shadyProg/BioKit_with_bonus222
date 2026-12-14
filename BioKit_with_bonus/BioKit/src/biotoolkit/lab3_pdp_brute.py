"""Lab 3 - Restriction mapping by brute force (Partial Digest Problem).

Owner: <Farah>   Reviewer: <Mari>   (record this in contract.md)

INDEXING CONVENTION
-------------------
No sequence indices here. Maps X are sorted lists of site COORDINATES
(0 = left end, w = right end, in base pairs); L is a multiset of distances.
All multisets are collections.Counter (never set: a set loses duplicates).

EDGE-CASE CONTRACT
------------------
* Empty L -> brute_force_pdp returns [] (no crash).
* len(L) not of the form n(n-1)/2 -> n_from_len returns None and
  brute_force_pdp returns [].
* len(L) == 1 (n = 2) -> [[0, w]].
* Always returns ALL solutions (mirror images / homometric sets included).
"""
from collections import Counter
from itertools import combinations
from math import isqrt


def delta_multiset(X):
    """Counter of |a - b| over all unordered pairs of X."""
    return Counter(abs(a - b) for a, b in combinations(X, 2))


def n_from_len(m):
    """n if m == n(n-1)/2 (n >= 2), else None."""
    if m < 1:
        return None
    n = (1 + isqrt(1 + 8 * m)) // 2
    return n if n * (n - 1) // 2 == m else None


def brute_force_pdp_stats(L):
    """Return (solutions, candidates_tested).

    Improved brute force: w = max(L); choose the n-2 interior sites among the
    DISTINCT values of L smaller than w; keep X whose delta multiset == L.
    """
    L = sorted(L)
    if not L:
        return [], 0
    n = n_from_len(len(L))
    if n is None:
        return [], 0
    w, target = L[-1], Counter(L)
    cand = sorted(v for v in set(L) if v < w)
    sols, tested = [], 0
    for inner in combinations(cand, n - 2):
        tested += 1
        X = sorted((0, w) + inner)
        if delta_multiset(X) == target:
            sols.append(X)
    return sols, tested


def brute_force_pdp(L):
    """All sorted maps X with delta_multiset(X) == Counter(L)."""
    return brute_force_pdp_stats(L)[0]


def mirror(X):
    """Mirror image: sorted(w - x for x in X), w = max(X). Empty -> []."""
    if not X:
        return []
    w = max(X)
    return sorted(w - x for x in X)
