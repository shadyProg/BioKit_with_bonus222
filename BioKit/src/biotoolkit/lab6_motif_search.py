"""Lab 6: median string. Window start positions are 1-based."""
from itertools import product

from biotoolkit import _validate

ALPHABET = "ACGT"
MAX_MEDIAN_LENGTH = 10


def _mismatches(a: str, b: str) -> int:
    return sum(x != y for x, y in zip(a, b))


def _total(w: str, dna: list) -> int:
    l = len(w)
    return sum(min(_mismatches(w, s[i:i + l]) for i in range(len(s) - l + 1)) for s in dna)


def _prepare(dna: list, l: int) -> list:
    dna = _validate.dna_list(dna)
    _validate.motif_length(dna, l)
    if l > MAX_MEDIAN_LENGTH:
        raise ValueError(f"median string search is limited to length {MAX_MEDIAN_LENGTH}")
    return dna


def hamming(a: str, b: str) -> int:
    """Number of differing positions of two equal-length strings."""
    if len(a) != len(b):
        raise ValueError("hamming needs strings of equal length")
    return _mismatches(a.upper(), b.upper())


def total_distance(w: str, dna: list) -> int:
    """Sum over sequences of the best window distance to w."""
    w, dna = _validate.dna(w, "word"), _validate.dna_list(dna)
    _validate.motif_length(dna, len(w))
    return _total(w, dna)


def brute_force_median(dna: list, l: int) -> tuple:
    """(median string, total distance)."""
    dna = _prepare(dna, l)
    distance, best = min((_total("".join(w), dna), "".join(w))
                         for w in product(ALPHABET, repeat=l))
    return best, distance


def nearest_windows(v: str, dna: list) -> list:
    """1-based start of the first nearest window in each sequence."""
    v, dna = _validate.dna(v, "word"), _validate.dna_list(dna)
    _validate.motif_length(dna, len(v))
    out = []
    for s in dna:
        d = [_mismatches(v, s[i:i + len(v)]) for i in range(len(s) - len(v) + 1)]
        out.append(d.index(min(d)) + 1)
    return out


def median_string_bb(dna: list, l: int) -> tuple:
    """(median, distance, vertices visited, leaves examined)."""
    dna = _prepare(dna, l)
    best, best_distance = "", float("inf")
    visited = leaves = 0

    def visit(prefix: str) -> None:
        nonlocal best, best_distance, visited, leaves
        visited += 1
        distance = _total(prefix, dna) if prefix else 0
        if prefix and distance >= best_distance:
            return
        if len(prefix) == l:
            leaves += 1
            best, best_distance = prefix, distance
            return
        for c in ALPHABET:
            visit(prefix + c)

    visit("")
    return best, best_distance, visited, leaves
