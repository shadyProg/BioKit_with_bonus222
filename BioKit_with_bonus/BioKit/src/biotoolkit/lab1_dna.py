"""Lab 1 - DNA as a string.

Owner: <Rahma>   Reviewer: <Doha>   (record this in contract.md)

INDEXING CONVENTION
-------------------
* find_sites returns **1-based** start positions (biological convention).
* most_gc_rich_window returns a **0-based** start index (Python convention),
  exactly as in the lab model answer.
Nothing here reads stdin or prints.

EDGE-CASE CONTRACT
------------------
* Lowercase bases are accepted and normalised to uppercase.
* Characters outside A/C/G/T (e.g. N) never crash: complement() leaves them
  unchanged; gc_content() counts them in the denominator but not as G/C;
  hydrogen_bonds() ignores them (0 bonds).
* Empty sequence: complement/reverse_complement -> "", gc_content -> 0.0,
  hydrogen_bonds -> 0, find_sites -> [].
"""

COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


def complement(seq):
    """Base-by-base complement (NOT reversed). Unknown symbols pass through."""
    return "".join(COMPLEMENT.get(b, b) for b in seq.upper())


def reverse_complement(seq):
    """Partner strand read 5'->3'."""
    return complement(seq)[::-1]


def gc_content(seq):
    """Fraction of G/C in seq (exact fraction, not rounded). Empty -> 0.0."""
    seq = seq.upper()
    if not seq:
        return 0.0
    return (seq.count("G") + seq.count("C")) / len(seq)


def hydrogen_bonds(seq):
    """A-T = 2 bonds, C-G = 3 bonds. Other symbols contribute 0."""
    return sum(2 if b in "AT" else 3 if b in "CG" else 0 for b in seq.upper())


def is_palindromic_site(s):
    """True when s equals its own reverse complement (empty -> False)."""
    s = s.upper()
    return bool(s) and s == reverse_complement(s)


def find_sites(seq, site):
    """1-BASED start positions of every occurrence (overlaps allowed).

    Empty site or empty seq -> [].
    """
    seq, site = seq.upper(), site.upper()
    if not site or len(site) > len(seq):
        return []
    return [i + 1 for i in range(len(seq) - len(site) + 1)
            if seq[i:i + len(site)] == site]


def most_gc_rich_window(seq, w=20):
    """Return (start_index, window, gc) -- start_index is 0-BASED.

    Ties: the first (leftmost) window wins. If len(seq) < w the whole
    sequence is treated as the single window: (0, seq, gc_content(seq)).
    """
    seq = seq.upper()
    if len(seq) < w or w <= 0:
        return 0, seq, gc_content(seq)
    best_i, best = 0, -1.0
    for i in range(len(seq) - w + 1):
        g = gc_content(seq[i:i + w])
        if g > best:
            best_i, best = i, g
    return best_i, seq[best_i:best_i + w], best


def parse_fasta(text):
    """Parse FASTA text -> {name: sequence} (name = first word after '>').

    Multi-line records are joined, bases uppercased, blank lines ignored,
    lines before the first header ignored. A header with no name gets "".
    Duplicate names: the later record overwrites the earlier one.
    """
    recs, name, buf = {}, None, []
    for line in text.strip().splitlines():
        line = line.strip()
        if line.startswith(">"):
            if name is not None:
                recs[name] = "".join(buf)
            parts = line[1:].split()
            name, buf = (parts[0] if parts else ""), []
        elif line and name is not None:
            buf.append(line.upper())
    if name is not None:
        recs[name] = "".join(buf)
    return recs


def storage_mb(n_bases, bits=2):
    """Megabytes (1 MB = 10^6 bytes) for n_bases at `bits` bits per base."""
    return n_bases * bits / 8 / 1e6
