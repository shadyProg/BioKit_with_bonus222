"""Lab 7 - Genome rearrangements and simple greedy sorting.

Owner: <Mari>   Reviewer: <Shady>   (record this in contract.md)

INDEXING CONVENTION
-------------------
reverse(p, i, j) and the moves returned by simple_reversal_sort use
**1-BASED, inclusive** positions (rho(i, j)). Permutations are tuples
(hashable, needed as BFS dictionary keys).

EDGE-CASE CONTRACT
------------------
* Empty and length-1 permutations never crash: sorting returns [] and
  bfs_distances(1) == {(1,): 0}, bfs_distances(0) == {(): 0}.
* A tuple that is not a permutation of 1..n raises ValueError.
* reverse raises ValueError for a range outside 1 <= i <= j <= n.
"""
from collections import deque


def _check(p):
    if sorted(p) != list(range(1, len(p) + 1)):
        raise ValueError(f"not a permutation of 1..{len(p)}: {tuple(p)}")


def reverse(p, i, j):
    """rho(i, j): NEW tuple with block i..j (1-BASED, inclusive) reversed."""
    n = len(p)
    if not (1 <= i <= j <= n):
        raise ValueError(f"invalid reversal range ({i}, {j}) for n={n}")
    p = list(p)
    return tuple(p[:i - 1] + p[i - 1:j][::-1] + p[j:])


def simple_reversal_sort(p):
    """SimpleReversalSort. Returns [((i, j), permutation_after), ...]."""
    p = tuple(p)
    _check(p)
    steps = []
    for k in range(1, len(p) + 1):
        if p[k - 1] != k:
            j = p.index(k) + 1
            p = reverse(p, k, j)
            steps.append(((k, j), p))
    return steps


def bfs_distances(n, prefix_only=False):
    """Exact reversal distance of every permutation of size n (dict)."""
    ident = tuple(range(1, n + 1))
    dist = {ident: 0}
    q = deque([ident])
    while q:
        p = q.popleft()
        for i in ([1] if prefix_only else range(1, n)):
            for j in range(i + 1, n + 1):
                r = reverse(p, i, j)
                if r not in dist:
                    dist[r] = dist[p] + 1
                    q.append(r)
    return dist


def pancake_sort(p):
    """Prefix-reversal sort. Returns the list of flip sizes."""
    p = tuple(p)
    _check(p)
    flips = []
    for size in range(len(p), 1, -1):
        m = p.index(size) + 1
        if m == size:
            continue
        if m != 1:
            p = reverse(p, 1, m)
            flips.append(m)
        p = reverse(p, 1, size)
        flips.append(size)
    return flips
