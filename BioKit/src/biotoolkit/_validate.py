"""Shared input validation, so each rule is written once."""

DNA = "ACGT"


def is_int(value) -> bool:
    return isinstance(value, int) and not isinstance(value, bool)


def dna(seq: str, name: str = "sequence") -> str:
    """Return seq uppercased; raise ValueError unless it only has A, C, G, T."""
    if not isinstance(seq, str):
        raise ValueError(f"{name} must be a string")
    seq = seq.upper()
    bad = sorted(set(seq) - set(DNA))
    if bad:
        raise ValueError(f"invalid nucleotide(s) in {name}: {', '.join(map(repr, bad))}")
    return seq


def nucleic(seq: str) -> str:
    """Accept DNA or RNA (not mixed) and return it as uppercase DNA."""
    if not isinstance(seq, str):
        raise ValueError("sequence must be a string")
    seq = seq.upper()
    if "T" in seq and "U" in seq:
        raise ValueError("sequence mixes T and U")
    return dna(seq.replace("U", "T"))


def dna_list(seqs, name: str = "sequences") -> list:
    """A non-empty list of non-empty DNA strings."""
    if not isinstance(seqs, (list, tuple)) or not seqs:
        raise ValueError(f"{name} must be a non-empty list of DNA strings")
    out = [dna(s, name) for s in seqs]
    if not all(out):
        raise ValueError(f"{name} must not contain empty strings")
    return out


def motif_length(seqs: list, l: int) -> None:
    if not is_int(l) or l < 1:
        raise ValueError("motif length must be a positive integer")
    shortest = min(map(len, seqs))
    if l > shortest:
        raise ValueError(f"motif length {l} exceeds shortest sequence length {shortest}")


def permutation(p) -> tuple:
    if not isinstance(p, (list, tuple)) or not p:
        raise ValueError("permutation must be a non-empty list of integers")
    p = tuple(p)
    if not all(is_int(x) for x in p) or sorted(p) != list(range(1, len(p) + 1)):
        raise ValueError(f"not a permutation of 1..{len(p)}: {p}")
    return p
