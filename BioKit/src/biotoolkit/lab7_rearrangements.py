"""Lab 7: reversals and pancake sorting. Reversal endpoints are 1-based inclusive."""
from collections import deque

from biotoolkit import _validate

MAX_BFS_N = 9


def _flip(p: tuple, i: int, j: int) -> tuple:
    return p[:i - 1] + p[i - 1:j][::-1] + p[j:]


def reverse(p: tuple, i: int, j: int) -> tuple:
    """Reverse positions i..j."""
    p = _validate.permutation(p)
    if not (_validate.is_int(i) and _validate.is_int(j) and 1 <= i <= j <= len(p)):
        raise ValueError(f"need 1 <= i <= j <= {len(p)}")
    return _flip(p, i, j)


def simple_reversal_sort(p: tuple) -> list:
    """[((i, j), permutation after the move), ...]."""
    p, steps = _validate.permutation(p), []
    for k in range(1, len(p) + 1):
        if p[k - 1] != k:
            j = p.index(k) + 1
            p = _flip(p, k, j)
            steps.append(((k, j), p))
    return steps


def bfs_distances(n: int, prefix_only: bool = False) -> dict:
    """Exact distance from the identity for every permutation of 1..n."""
    if not _validate.is_int(n) or not 1 <= n <= MAX_BFS_N:
        raise ValueError(f"BFS needs n from 1 to {MAX_BFS_N}")
    identity = tuple(range(1, n + 1))
    dist = {identity: 0}
    queue = deque([identity])
    while queue:
        p = queue.popleft()
        for i in ([1] if prefix_only else range(1, n)):
            for j in range(i + 1, n + 1):
                r = _flip(p, i, j)
                if r not in dist:
                    dist[r] = dist[p] + 1
                    queue.append(r)
    return dist


def pancake_sort(p: tuple) -> list:
    """Prefix-flip lengths in execution order."""
    p, flips = _validate.permutation(p), []
    for size in range(len(p), 1, -1):
        m = p.index(size) + 1
        if m == size:
            continue
        if m != 1:
            p = _flip(p, 1, m)
            flips.append(m)
        p = _flip(p, 1, size)
        flips.append(size)
    return flips
