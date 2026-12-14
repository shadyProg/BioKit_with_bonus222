"""End-to-end pipeline: the SINGLE source of truth for report.txt.

run_pipeline() builds the report string; REPL and CLI only read the input,
call it, and write the returned string. No algorithm logic lives here -
every computation is a call into a lab module.

Owner: <Shady>   Reviewer: <Farah>

INDEXING: positions printed in section [2] are 1-based; motif start vectors
are 1-based; reversals p(i,j) are 1-based. See contract.md.

DETERMINISM: no timestamps, absolute paths, hostnames or locale formatting;
all multisets/solutions are sorted; no randomness is used (seed 42 would be
used if it were).
"""
from pathlib import Path, PurePosixPath

from .lab1_dna import parse_fasta, gc_content, find_sites, most_gc_rich_window
from .lab2_ops import digest
from .lab3_pdp_brute import delta_multiset, brute_force_pdp_stats, mirror
from .lab4_pdp_bb import partial_digest
from .lab5_motif_score import (consensus, score, consensus_score,
                               greedy_motif_search, brute_force_motif)
from .lab6_motif_search import median_string_bb
from . import parallel as _par
from .lab7_rearrangements import (simple_reversal_sort, bfs_distances,
                                  pancake_sort)

# ---- embedded copies of data/ files (so the report never depends on cwd) ----
MOTIF_LABEL = "data/motif_example.txt"
MOTIF_EXAMPLE = [
    "AAAGACAATTACGTACTTACATAACATACACGTC",
    "GCACGAAACTTGTTGGCACGTACGTCCAGTGTGA",
    "TTAACCTACATAGGGTTAAGTAAGTGTGATGCAT",
    "CACGTCCGTTTTACTTGCTGTGTCCACCCCATCG",
    "CTGGCATTTACGTACGTTTATTACACTCAGAAAC",
]
MOTIF_STARTS = (11, 18, 4, 2, 10)
MOTIF_L = 8
PERMUTATION_LABEL = "data/permutation.txt"
DEFAULT_PERMUTATION = (6, 1, 2, 3, 4, 5)

# Spec rule: stage 5 uses the input FASTA when it has >= 2 sequences, else
# the built-in motif example. Set to False to ALWAYS use the example (this
# reproduces the sample report in the project PDF exactly).
USE_INPUT_FASTA_FOR_MOTIFS = True
MAX_BRUTE_PDP_N = 8      # brute-force PDP skipped above this many sites
MAX_BFS_N = 8            # BFS distance skipped above this permutation size
MAX_MEDIAN_L = 10        # median string skipped above this motif length


# --------------------------- small shared helpers ---------------------------
def parse_int_list(tokens):
    """'6 1 2' / '(6, 1, 2)' / ['6', '1,2'] -> [6, 1, 2]."""
    if isinstance(tokens, str):
        tokens = [tokens]
    text = " ".join(tokens)
    for ch in "(),[]":
        text = text.replace(ch, " ")
    return [int(x) for x in text.split()]


def parse_sequences(text):
    """FASTA text or one-sequence-per-line text -> list of uppercase strings."""
    if not text.strip():
        return []
    if text.lstrip().startswith(">"):
        return list(parse_fasta(text).values())
    return [ln.strip().upper() for ln in text.splitlines()
            if ln.strip() and not ln.startswith("#")]


def read_text(path):
    return Path(path).read_text(encoding="utf-8")


def input_label(path):
    """Display-only label: relative paths kept (posix style), absolute ->
    file name only (reports must never contain absolute paths)."""
    p = Path(path)
    return p.name if p.is_absolute() else PurePosixPath(*p.parts).as_posix()


def _f3(x):
    return f"{x:.3f}"


def _ratio(x):
    return f"{x:.3f}".rstrip("0").rstrip(".")


# ------------------------------- the stages --------------------------------
def _stage1(records, window):
    lines = ["[1] FASTA summary", "name length GC"]
    if not records:
        lines.append("(no records)")
        return lines
    for name, seq in records.items():
        lines.append(f"{name} {len(seq)} {_f3(gc_content(seq))}")
    lines.append(f"gc window (w={window}, 0-based start, gc):")
    for name, seq in records.items():
        i, win, g = most_gc_rich_window(seq, window)
        lines.append(f"{name} {i} {win} {_f3(g)}")
    return lines


def _stages234(records, enzyme, cut_offset, jobs=1):
    s2 = ["[2] Restriction sites (1-based)"]
    s3 = ["[3] Digest fragments"]
    s4 = ["[4] Partial digest reconstruction"]
    if not records:
        for s in (s2, s3, s4):
            s.append("(no records)")
        return s2, s3, s4
    name, seq = next(iter(records.items()))
    pos = find_sites(seq, enzyme) if enzyme else []
    s2 += [f"record: {name}", f"enzyme: {enzyme}", f"positions: {pos}"]
    frags = digest(seq, enzyme, cut_offset) if enzyme else ([seq] if seq else [])
    s3.append(f"lengths: {[len(f) for f in frags]}")

    cuts = [p - 1 + cut_offset for p in pos]
    X = sorted({0, len(seq), *[c for c in cuts if 0 < c < len(seq)]})
    if len(X) < 2:
        s4.append("skipped (sequence too short)")
        return s2, s3, s4
    L = sorted(delta_multiset(X).elements())
    s4 += [f"sites X (from [2]): {X}", f"L = sorted Delta X: {L}", "brute_force_pdp"]
    if len(X) <= MAX_BRUTE_PDP_N:
        bsols, tested = _par.parallel_brute_force_pdp(L, jobs)
        s4 += [f"candidates tested: {tested}", f"solutions: {sorted(bsols)}"]
    else:
        s4.append(f"skipped (n={len(X)} > {MAX_BRUTE_PDP_N})")
    sols, st = partial_digest(L)
    sols = sorted(sols)
    s4 += ["partial_digest", f"recursive calls: {st['calls']}",
           f"candidates tested: {st['tested']}", f"solutions: {sols}"]
    if X in sols:
        s4.append("reconstructed: yes (X is among the solutions)")
    else:
        s4.append("reconstructed: NO (X is not among the solutions)")
    m = mirror(X)
    s4.append(f"mirror image of X: {m} ({'in' if m in sols else 'not in'} solutions)")
    return s2, s3, s4


def _stage5(records, label, motif_len, jobs=1):
    lines = ["[5] Motif analysis"]
    seqs = list(records.values())
    if USE_INPUT_FASTA_FOR_MOTIFS and len(seqs) >= 2:
        dna, l, starts = seqs, motif_len, None
        lines.append(f"source: {label} ({len(dna)} sequences)")
    else:
        dna, l, starts = MOTIF_EXAMPLE, MOTIF_L, MOTIF_STARTS
        lines.append(f"source: {MOTIF_LABEL} ({len(dna)} sequences)")
    shortest = min(len(s) for s in dna)
    if l < 1 or shortest < l:
        lines.append(f"scoring skipped (motif length {l} vs shortest sequence {shortest})")
    else:
        if starts is None:
            starts = (1,) * len(dna)
        lines.append(f"start vector: {tuple(starts)}")
        subs = [s[p - 1:p - 1 + l] for s, p in zip(dna, starts)]
        lines.append(f"consensus: {consensus(subs)}")
        lines.append(f"consensus score: {consensus_score(dna, starts, l)}")
        lines.append(f"greedy score: {score(greedy_motif_search(dna, l))}")
        lines.append(f"brute-force score: {_par.parallel_brute_force_motif(dna, l, jobs)[1]}")
    lm = motif_len
    if lm < 1 or lm > MAX_MEDIAN_L or min(len(s) for s in dna) < lm:
        lines.append(f"median string: skipped (motif_len={lm}; need 1..{MAX_MEDIAN_L} "
                     f"and <= shortest sequence)")
    else:
        pat, td, vis, lv = median_string_bb(dna, lm)
        lines += [f"median string: {pat}", f"total distance: {td}",
                  f"vertices visited: {vis} / {(4 ** (lm + 1) - 1) // 3}",
                  f"leaves examined: {lv} / {4 ** lm}"]
    return lines


def _stage6(permutation, jobs=1):
    lines = ["[6] Rearrangement demo"]
    if permutation is None:
        perm, src = DEFAULT_PERMUTATION, PERMUTATION_LABEL
    else:
        perm, src = tuple(permutation), "--permutation"
    lines += [f"source: {src}", f"permutation: {perm}"]
    n = len(perm)
    if sorted(perm) != list(range(1, n + 1)):
        lines.append(f"invalid permutation (must be a permutation of 1..{n}); stage skipped")
        return lines
    steps = simple_reversal_sort(perm)
    d = _par.parallel_bfs_distances(n, jobs)[perm] if n <= MAX_BFS_N else None
    lines.append(f"BFS exact distance: {d}" if d is not None
                 else f"BFS exact distance: skipped (n={n} > {MAX_BFS_N})")
    lines.append("simple_reversal_sort:")
    lines.append(" ".join(f"p({i},{j})" for (i, j), _ in steps) or "(already sorted)")
    lines.append(f"steps: {len(steps)}")
    if d is None:
        lines.append("approximation ratio: skipped")
    elif d == 0:
        lines.append("approximation ratio: n/a (already sorted)")
    else:
        lines.append(f"approximation ratio: {len(steps)} / {d} = {_ratio(len(steps) / d)}")
    lines.append(f"pancake_sort((3,1,4,2)): {pancake_sort((3, 1, 4, 2))}")
    return lines


def run_pipeline(fasta_text, enzyme, cut_offset=1, motif_len=4, window=20,
                 permutation=None, input_label="input.fasta", jobs=1):
    """Return the full deterministic report as a string.

    jobs > 1 uses the parallel search of Bonus A; the report is byte-identical.
    """
    enzyme = enzyme.upper().strip()
    records = parse_fasta(fasta_text)
    head = ["BioKit report", "=============", f"input: {input_label}",
            f"enzyme={enzyme} cut_offset={cut_offset} motif_len={motif_len} window={window}",
            f"records: {len(records)}"]
    s2, s3, s4 = _stages234(records, enzyme, cut_offset, jobs)
    sections = [head, _stage1(records, window), s2, s3, s4,
                _stage5(records, input_label, motif_len, jobs), _stage6(permutation, jobs),
                ["end of report"]]
    return "\n\n".join("\n".join(s) for s in sections) + "\n"
