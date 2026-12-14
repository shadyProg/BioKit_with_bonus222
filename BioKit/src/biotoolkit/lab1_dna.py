"""Lab 1: DNA basics. Restriction-site positions are 1-based;
most_gc_rich_window returns a 0-based start."""
from biotoolkit import _validate

_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def complement(seq: str) -> str:
    """Watson-Crick complement."""
    return _validate.dna(seq).translate(_COMPLEMENT)


def reverse_complement(seq: str) -> str:
    """Reverse complement."""
    return complement(seq)[::-1]


def gc_content(seq: str) -> float:
    """Fraction of G and C; 0.0 for an empty sequence."""
    seq = _validate.dna(seq)
    return (seq.count("G") + seq.count("C")) / len(seq) if seq else 0.0


def hydrogen_bonds(seq: str) -> int:
    """2 bonds per A/T and 3 per G/C."""
    seq = _validate.dna(seq)
    return 2 * len(seq) + seq.count("G") + seq.count("C")


def is_palindromic_site(site: str) -> bool:
    """True if the site equals its reverse complement."""
    site = _validate.dna(site, "site")
    return site == reverse_complement(site)


def find_sites(seq: str, site: str) -> list:
    """All overlapping matches of site, as 1-based start positions."""
    seq, site = _validate.dna(seq), _validate.dna(site, "site")
    if not site:
        raise ValueError("site must not be empty")
    positions, start = [], seq.find(site)
    while start != -1:
        positions.append(start + 1)
        start = seq.find(site, start + 1)
    return positions


def most_gc_rich_window(seq: str, w: int = 20) -> tuple:
    """(0-based start, window, GC fraction); ties keep the first window."""
    seq = _validate.dna(seq)
    if not _validate.is_int(w) or w < 1 or w > len(seq):
        raise ValueError(f"window must be between 1 and the sequence length ({len(seq)})")
    start = max(range(len(seq) - w + 1), key=lambda i: gc_content(seq[i:i + w]))
    return start, seq[start:start + w], gc_content(seq[start:start + w])


def parse_fasta(text: str) -> dict:
    """Map each record ID to its uppercase sequence, in file order."""
    records, current = {}, None
    for number, line in enumerate(text.splitlines(), 1):
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            fields = line[1:].split()
            if not fields:
                raise ValueError(f"FASTA line {number}: header has no ID")
            current = fields[0]
            if current in records:
                raise ValueError(f"FASTA line {number}: duplicate ID {current!r}")
            records[current] = []
        elif current is None:
            raise ValueError(f"FASTA line {number}: sequence data before first header")
        else:
            records[current].append(_validate.dna(line, f"FASTA line {number}"))
    return {name: "".join(parts) for name, parts in records.items()}


def storage_mb(n_bases: int, bits: int = 2) -> float:
    """Megabytes (1e6 bytes) needed to store n_bases."""
    if n_bases < 0 or bits < 1:
        raise ValueError("n_bases must be >= 0 and bits >= 1")
    return n_bases * bits / 8 / 1e6
