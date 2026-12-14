"""Lab 2: transcription, translation, mutations, PCR, digestion."""
import math

from biotoolkit import _validate
from biotoolkit.lab1_dna import find_sites

_BASES = "TCAG"
_AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {a + b + c: _AMINO[16 * i + 4 * j + k]
               for i, a in enumerate(_BASES)
               for j, b in enumerate(_BASES)
               for k, c in enumerate(_BASES)}


def transcribe(dna: str) -> str:
    """DNA to mRNA (T becomes U)."""
    return _validate.dna(dna).replace("T", "U")


def translate(mrna: str) -> str:
    """Translate from the first AUG/ATG to the first stop or last full codon."""
    seq = _validate.nucleic(mrna)
    start = seq.find("ATG")
    if start == -1:
        return ""
    out = []
    for i in range(start, len(seq) - 2, 3):
        aa = CODON_TABLE[seq[i:i + 3]]
        if aa == "*":
            break
        out.append(aa)
    return "".join(out)


def classify(orig: str, mut: str) -> str:
    """Frameshift, Silent, Nonsense or Missense (Lab 2 decision order)."""
    po, pm = translate(orig), translate(mut)
    if (len(mut) - len(orig)) % 3 != 0:
        return "Frameshift"
    if po == pm:
        return "Silent"
    if len(pm) < len(po) and po.startswith(pm):
        return "Nonsense"
    return "Missense"


def pcr_copies(cycles: int, efficiency: float = 1.0) -> float:
    """(1 + efficiency) ** cycles."""
    if not _validate.is_int(cycles) or cycles < 0:
        raise ValueError("cycles must be a non-negative integer")
    if not 0 <= efficiency <= 1:
        raise ValueError("efficiency must be between 0 and 1")
    return float(1 + efficiency) ** cycles


def cycles_needed(target: float, efficiency: float = 1.0) -> int:
    """Smallest n >= 0 with pcr_copies(n, efficiency) >= target."""
    if not math.isfinite(target):
        raise ValueError("target must be finite")
    if target <= 1:
        return 0
    if not 1e-6 <= efficiency <= 1:
        raise ValueError("efficiency must be between 1e-6 and 1 to reach the target")
    n = max(0, math.floor(math.log(target) / math.log1p(efficiency)) - 2)
    while pcr_copies(n, efficiency) < target:
        n += 1
    return n


def digest(seq: str, site: str, cut_offset: int) -> list:
    """Fragment strings after cutting cut_offset bases into every site."""
    seq, site = _validate.dna(seq), _validate.dna(site, "site")
    positions = find_sites(seq, site)
    if not _validate.is_int(cut_offset) or not 1 <= cut_offset <= len(site):
        raise ValueError(f"cut offset must be an integer from 1 to {len(site)}")
    bounds = [0] + [p - 1 + cut_offset for p in positions] + [len(seq)]
    return [seq[a:b] for a, b in zip(bounds, bounds[1:]) if b > a]


def _check_rounds(n: int) -> None:
    if not _validate.is_int(n) or not 0 <= n <= 20:
        raise ValueError("n must be an integer from 0 to 20")


def copy_sequential(s: str, n: int) -> tuple:
    """(2**n copies of s, number of copy operations)."""
    _check_rounds(n)
    return [s] * 2 ** n, 2 ** n


def copy_doubling(s: str, n: int) -> tuple:
    """(2**n copies of s, number of doubling rounds)."""
    _check_rounds(n)
    pool = [s]
    for _ in range(n):
        pool = pool + pool
    return pool, n
