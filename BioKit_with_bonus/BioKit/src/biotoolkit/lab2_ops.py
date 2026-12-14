"""Lab 2 - Operations to analyze DNA.

Owner: <Doha>   Reviewer: <Farah>   (record this in contract.md)

INDEXING CONVENTION
-------------------
No position is returned by this module. digest() takes `cut_offset` = number
of bases after the START of the site at which the cut occurs (EcoRI G^AATTC
-> 1). Sequence strings are handled 0-based internally.

EDGE-CASE CONTRACT
------------------
* Lowercase input accepted (normalised to uppercase).
* translate(): starts at the first AUG; if there is NO AUG returns "".
  An incomplete trailing codon is ignored. A codon containing a non-ACGU
  symbol is translated as "X". Reading stops at the first stop codon.
* classify(): never raises; identical sequences -> "Silent".
* pcr_copies/cycles_needed: efficiency <= 0 means no growth, so
  cycles_needed returns None when target > 1 (instead of looping forever).
* digest(): empty seq or empty site -> []; zero-cut (site absent) -> [seq];
  zero-length fragments (cut at position 0 or at len(seq)) are not reported.
"""

BASES = "TCAG"
AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {a + b + c: AMINO[16 * i + 4 * j + k]
               for i, a in enumerate(BASES)
               for j, b in enumerate(BASES)
               for k, c in enumerate(BASES)}


def transcribe(dna):
    """Coding-strand DNA -> mRNA (T becomes U)."""
    return dna.upper().replace("T", "U")


def translate(mrna):
    """Protein from the first AUG up to (not including) the first stop."""
    dna = mrna.upper().replace("U", "T")
    start = dna.find("ATG")
    if start == -1:
        return ""
    out = []
    for i in range(start, len(dna) - 2, 3):
        aa = CODON_TABLE.get(dna[i:i + 3], "X")
        if aa == "*":
            break
        out.append(aa)
    return "".join(out)


def classify(orig, mut):
    """Return 'Silent', 'Missense', 'Nonsense' or 'Frameshift'."""
    po, pm = translate(orig), translate(mut)
    diff = len(mut) - len(orig)
    if diff != 0 and diff % 3 != 0:
        return "Frameshift"
    if po == pm:
        return "Silent"
    if len(pm) < len(po) and po.startswith(pm):
        return "Nonsense"
    return "Missense"


def pcr_copies(cycles, efficiency=1.0):
    """(1 + efficiency) ** cycles, as a float."""
    return float((1 + efficiency) ** cycles)


def cycles_needed(target, efficiency=1.0):
    """Smallest n with pcr_copies(n, efficiency) >= target (None if impossible)."""
    if target <= 1:
        return 0
    if efficiency <= 0:
        return None
    n = 0
    while pcr_copies(n, efficiency) < target:
        n += 1
    return n


def digest(seq, site, cut_offset):
    """Cut seq at every occurrence of site, cut_offset bases after the site
    start. Returns fragment STRINGS (overlapping sites all counted)."""
    seq, site = seq.upper(), site.upper()
    if not seq or not site:
        return []
    cuts, start = [], seq.find(site)
    while start != -1:
        cuts.append(start + cut_offset)
        start = seq.find(site, start + 1)
    pieces, prev = [], 0
    for c in cuts + [len(seq)]:
        if c > prev:                      # skip empty fragments
            pieces.append(seq[prev:c])
            prev = c
    return pieces


def copy_sequential(s, n):
    """2**n copies one at a time -> (copies, operations = 2**n)."""
    return [s for _ in range(2 ** n)], 2 ** n


def copy_doubling(s, n):
    """2**n copies by doubling the pool -> (copies, rounds = n)."""
    pool = [s]
    for _ in range(n):
        pool = pool + pool
    return pool, n
