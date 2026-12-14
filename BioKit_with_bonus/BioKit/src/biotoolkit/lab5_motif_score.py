"""Lab 5 - Finding regulatory motifs: scoring.

Owner: <Shady>   Reviewer: <Rahma>   (record this in contract.md)

INDEXING CONVENTION
-------------------
* consensus_score takes a start vector `s` that is **1-BASED**
  (slice seq[p-1 : p-1+l]).
* brute_force_motif returns a **1-BASED** start vector.

EDGE-CASE CONTRACT
------------------
* Lowercase accepted (uppercased). Non-ACGT symbols are ignored when counting.
* Empty list of sites: profile -> empty rows, consensus -> "", score -> 0.
* consensus: ties are broken alphabetically (A < C < G < T) -> deterministic.
* greedy_motif_search / brute_force_motif: if l <= 0, dna is empty, or ANY
  sequence is shorter than l (motif length exceeds shortest sequence) they
  return [] / ((), 0) instead of crashing.
* consensus_score raises ValueError for a start vector of the wrong length
  or a position outside 1..len(seq)-l+1 (documented, deliberate).
"""
from math import log2

BASES = "ACGT"
_IDX = {b: i for i, b in enumerate(BASES)}


def profile(substrings):
    """dict base -> list of counts per column."""
    subs = [s.upper() for s in substrings]
    if not subs:
        return {b: [] for b in BASES}
    l = min(len(s) for s in subs)
    return {b: [sum(s[i] == b for s in subs) for i in range(l)] for b in BASES}


def consensus(substrings):
    """Most frequent base per column (ties: alphabetical)."""
    p = profile(substrings)
    l = len(p["A"])
    return "".join(max(BASES, key=lambda b: p[b][i]) for i in range(l))


def score(substrings):
    """Sum over columns of the largest count."""
    p = profile(substrings)
    return sum(max(p[b][i] for b in BASES) for i in range(len(p["A"])))


def info_content(counts):
    """2 - H bits for one column of counts (zero counts skipped; empty -> 0.0)."""
    t = sum(counts)
    if t == 0:
        return 0.0
    return 2 + sum((c / t) * log2(c / t) for c in counts if c > 0)


def consensus_score(dna, s, l):
    """Score of the l-mers starting at 1-BASED positions s[i] in dna[i]."""
    if len(s) != len(dna):
        raise ValueError("start vector length must equal number of sequences")
    subs = []
    for seq, p in zip(dna, s):
        if l <= 0 or p < 1 or p + l - 1 > len(seq):
            raise ValueError(f"start {p} invalid for length {len(seq)} and l={l}")
        subs.append(seq[p - 1:p - 1 + l])
    return score(subs)


def windows(s, l):
    """All l-mers of s (0-based slicing internally)."""
    return [s[i:i + l] for i in range(len(s) - l + 1)] if l > 0 else []


def _usable(dna, l):
    return bool(dna) and l > 0 and all(len(s) >= l for s in dna)


def greedy_motif_search(dna, l):
    """Listing 5-1 greedy search. Returns the chosen list of l-mers."""
    dna = [s.upper() for s in dna]
    if not _usable(dna, l):
        return []
    if len(dna) == 1:
        return [windows(dna[0], l)[0]]
    bp = max(((a, b) for a in windows(dna[0], l) for b in windows(dna[1], l)),
             key=lambda ab: score(list(ab)))
    ch = list(bp)
    for s in dna[2:]:
        ch.append(max(windows(s, l), key=lambda w: score(ch + [w])))
    return ch


def brute_force_motif(dna, l, prune=True):
    """Best start vector over ALL start vectors -> (1-BASED vector, score).

    The first maximiser in itertools.product order wins (same as the lab
    model answer). With prune=True an EXACT bound (partial score + l per
    remaining sequence <= best) skips subtrees that cannot beat the best, so
    the result is identical but far faster. prune=False is the literal
    exhaustive loop (use for small instances / verification).
    """
    dna = [s.upper() for s in dna]
    if not _usable(dna, l):
        return (), 0
    t = len(dna)
    if not prune:
        from itertools import product
        best, bs = (), -1
        for sv in product(*[range(1, len(s) - l + 2) for s in dna]):
            sc = consensus_score(dna, sv, l)
            if sc > bs:
                best, bs = sv, sc
        return best, bs
    wins = [[[_IDX.get(c, -1) for c in s[i:i + l]] for i in range(len(s) - l + 1)]
            for s in dna]
    counts = [[0, 0, 0, 0] for _ in range(l)]
    colmax = [0] * l
    best = [-1, ()]
    cur = []

    def rec(k, total):
        if k == t:
            if total > best[0]:
                best[0], best[1] = total, tuple(cur)
            return
        if total + l * (t - k) <= best[0]:
            return
        for pos, w in enumerate(wins[k], start=1):
            saved = []
            gain = 0
            for c, b in enumerate(w):
                if b >= 0:
                    counts[c][b] += 1
                    if counts[c][b] > colmax[c]:
                        saved.append((c, colmax[c]))
                        colmax[c] = counts[c][b]
                        gain += 1
            cur.append(pos)
            rec(k + 1, total + gain)
            cur.pop()
            for c, old in saved:
                colmax[c] = old
            for c, b in enumerate(w):
                if b >= 0:
                    counts[c][b] -= 1

    rec(0, 0)
    return best[1], best[0]
