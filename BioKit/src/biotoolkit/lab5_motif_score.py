"""Lab 5: profiles, consensus and motif search. Start positions are 1-based."""
import math
from collections import Counter
from itertools import product

from biotoolkit import _validate

MAX_START_VECTORS = 2_000_000


def _motifs(motifs: list) -> list:
    motifs = _validate.dna_list(motifs, "motifs")
    if len(set(map(len, motifs))) != 1:
        raise ValueError("all motifs must have equal length")
    return motifs


def _score(motifs: list) -> int:
    # Unvalidated inner step: it runs once per candidate during searches.
    return sum(max(map(column.count, "ACGT")) for column in zip(*motifs))


def profile(motifs: list) -> dict:
    """Base counts per column."""
    columns = list(zip(*_motifs(motifs)))
    return {b: [c.count(b) for c in columns] for b in "ACGT"}


def consensus(motifs: list) -> str:
    """Most frequent base per column; ties keep the first one seen."""
    return "".join(Counter(c).most_common(1)[0][0] for c in zip(*_motifs(motifs)))


def score(motifs: list) -> int:
    """Sum of column maxima."""
    return _score(_motifs(motifs))


def info_content(counts: list) -> float:
    """Information content (bits) of one column of A, C, G, T counts."""
    if any(c < 0 for c in counts) or sum(counts) <= 0 or len(counts) > 4:
        raise ValueError("counts must be up to 4 non-negative numbers with a positive sum")
    total = sum(counts)
    return 2 + sum((c / total) * math.log2(c / total) for c in counts if c > 0)


def extract(dna: list, starts: list, l: int) -> list:
    """The l-mers at the given 1-based start positions."""
    dna = _validate.dna_list(dna)
    _validate.motif_length(dna, l)
    if len(starts) != len(dna):
        raise ValueError("need exactly one start position per sequence")
    for seq, p in zip(dna, starts):
        if not _validate.is_int(p) or not 1 <= p <= len(seq) - l + 1:
            raise ValueError(f"start position {p} is out of range")
    return [seq[p - 1:p - 1 + l] for seq, p in zip(dna, starts)]


def consensus_score(dna: list, starts: list, l: int) -> int:
    """Score of the l-mers at 1-based starts."""
    return _score(extract(dna, starts, l))


def windows(s: str, l: int) -> list:
    """All l-mers of s."""
    return [s[i:i + l] for i in range(len(s) - l + 1)]


def greedy_motif_search(dna: list, l: int) -> list:
    """One motif per sequence, chosen greedily."""
    dna = _validate.dna_list(dna)
    _validate.motif_length(dna, l)
    if len(dna) == 1:
        return [dna[0][:l]]
    chosen = list(max(product(windows(dna[0], l), windows(dna[1], l)), key=_score))
    for s in dna[2:]:
        chosen.append(max(windows(s, l), key=lambda w: _score(chosen + [w])))
    return chosen


def start_vector_count(dna: list, l: int) -> int:
    """How many start vectors brute force would test."""
    dna = _validate.dna_list(dna)
    _validate.motif_length(dna, l)
    return math.prod(len(s) - l + 1 for s in dna)


def brute_force_motif(dna: list, l: int) -> tuple:
    """(best 1-based start vector, score); ties keep the first."""
    total = start_vector_count(dna, l)
    if total > MAX_START_VECTORS:
        raise ValueError(f"brute force too large: {total} start vectors")
    dna = _validate.dna_list(dna)
    options = [list(enumerate(windows(s, l), 1)) for s in dna]
    best = max(product(*options), key=lambda picks: _score([w for _, w in picks]))
    return tuple(p for p, _ in best), _score([w for _, w in best])
