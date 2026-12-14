"""Lab 6 - Algorithms for finding regulatory motifs (Median String).

Owner: <Farah>   Reviewer: <Doha>   (record this in contract.md)

INDEXING CONVENTION
-------------------
nearest_windows returns **1-BASED** start positions (None for a sequence
shorter than the word). Everything else is position-free.

EDGE-CASE CONTRACT
------------------
* Sequences shorter than the word/motif length are IGNORED by
  total_distance (they contribute 0). If l <= 0 or no sequence is long
  enough, brute_force_median -> ("", 0) and median_string_bb -> ("", 0, 0, 0).
* Lowercase input is uppercased.
* hamming compares only the overlapping part (zip) - callers pass equal lengths.
"""
from itertools import product

ALPHABET = "ACGT"


def hamming(a, b):
    """Number of differing positions."""
    return sum(x != y for x, y in zip(a, b))


def total_distance(w, dna):
    """Sum over sequences of the MIN Hamming distance to any window."""
    l = len(w)
    return sum(min(hamming(w, s[i:i + l]) for i in range(len(s) - l + 1))
               for s in dna if len(s) >= l)


def _clean(dna, l):
    dna = [s.upper() for s in dna]
    use = [s for s in dna if len(s) >= l]
    return use if (l > 0 and use) else []


def brute_force_median(dna, l):
    """Exhaustive median string -> (pattern, total distance)."""
    use = _clean(dna, l)
    if not use:
        return "", 0
    best = min(("".join(w) for w in product(ALPHABET, repeat=l)),
               key=lambda w: total_distance(w, use))
    return best, total_distance(best, use)


def nearest_windows(v, dna):
    """1-BASED start of the closest window in each sequence."""
    l, out = len(v), []
    for s in dna:
        s = s.upper()
        if len(s) < l:
            out.append(None)
            continue
        d = [hamming(v, s[i:i + l]) for i in range(len(s) - l + 1)]
        out.append(d.index(min(d)) + 1)
    return out


def median_string_bb(dna, l):
    """Branch and bound with bypassing.

    Returns (pattern, total_distance, vertices_visited, leaves_examined).
    A prefix is bypassed when its total distance is already >= the best.
    """
    use = _clean(dna, l)
    if not use:
        return "", 0, 0, 0
    best = [None, float("inf")]
    visited = [0]
    leaves = [0]

    def visit(p):
        visited[0] += 1
        td = total_distance(p, use) if p else 0
        if p and td >= best[1]:
            return
        if len(p) == l:
            leaves[0] += 1
            best[0], best[1] = p, td
            return
        for c in ALPHABET:
            visit(p + c)

    visit("")
    return best[0], best[1], visited[0], leaves[0]
