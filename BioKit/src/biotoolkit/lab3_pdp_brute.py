"""Lab 3: partial digest problem by brute force. Coordinates start at 0."""
import math
from collections import Counter
from itertools import combinations

from biotoolkit import _validate

MAX_COMBINATIONS = 2_000_000


def delta_multiset(X: list) -> Counter:
    """All pairwise distances, with multiplicity."""
    return Counter(abs(a - b) for a, b in combinations(X, 2))


def n_from_len(m: int):
    """n such that m == n(n-1)/2, else None."""
    if m < 0:
        return None
    n = (1 + math.isqrt(1 + 8 * m)) // 2
    return n if n * (n - 1) // 2 == m else None


def distance_counter(L) -> Counter:
    """Copy a list or Counter of distances; they must be positive integers."""
    counts = +Counter(L)
    if not all(_validate.is_int(v) and v > 0 for v in counts):
        raise ValueError("distances must be positive integers")
    return counts


def search_space(L) -> tuple:
    """(candidate points, points still to choose, combinations to test)."""
    target = distance_counter(L)
    n = n_from_len(sum(target.values()))
    if not target or n is None:
        return [], 0, 0
    w = max(target)
    cand = sorted(v for v in target if v < w)
    return cand, n - 2, math.comb(len(cand), n - 2)


def brute_force_pdp(L: list) -> list:
    """Every point set whose distance multiset is L, sorted."""
    target = distance_counter(L)
    cand, k, total = search_space(target)
    if total == 0:
        return []
    if total > MAX_COMBINATIONS:
        raise ValueError(f"brute force too large: {total} combinations")
    w = max(target)
    out = []
    for inner in combinations(cand, k):
        points = sorted((0, w) + inner)
        if delta_multiset(points) == target:
            out.append(points)
    return sorted(out)


def mirror(X: list) -> list:
    """Reflect the map: w - x for every point."""
    if not X:
        return []
    w = max(X)
    return sorted(w - x for x in X)
