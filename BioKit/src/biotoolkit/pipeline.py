"""Six-stage report. Restriction-site and motif positions are 1-based.

Stages 2-4 analyse the first FASTA record. Exponential steps that would be too
large for a live run are reported as "skipped" instead of hanging.
"""
import re
from pathlib import Path

from biotoolkit import _validate
from biotoolkit import lab1_dna as l1
from biotoolkit import lab2_ops as l2
from biotoolkit import lab3_pdp_brute as l3
from biotoolkit import lab4_pdp_bb as l4
from biotoolkit import lab5_motif_score as l5
from biotoolkit import lab6_motif_search as l6
from biotoolkit import lab7_rearrangements as l7

DATA_DIR = Path(__file__).resolve().parents[2] / "data"
EXAMPLE_STARTS = (11, 18, 4, 2, 10)
MAX_POINTS = 30


def _fixture(name: str) -> str:
    path = DATA_DIR / name
    if not path.is_file():
        raise ValueError(f"missing data file data/{name}")
    return path.read_text(encoding="utf-8-sig")


def parse_permutation(text: str) -> tuple:
    """Read integers separated by spaces or commas, with optional brackets."""
    tokens = [t for t in re.split(r"[\s,()\[\]]+", text) if t]
    if not all(t.isdigit() for t in tokens):
        raise ValueError(f"permutation must contain only integers: {text.strip()!r}")
    return _validate.permutation([int(t) for t in tokens])


def _digest_stages(seq: str, enzyme: str, cut_offset: int) -> list:
    positions = l1.find_sites(seq, enzyme)
    lengths = [len(f) for f in l2.digest(seq, enzyme, cut_offset)]
    X = sorted({0, len(seq), *positions}) if seq else []
    return [
        ["[2] Restriction sites (1-based)", f"enzyme: {enzyme}", f"positions: {positions}"],
        ["[3] Digest fragments", f"lengths: {lengths}"],
        _pdp_stage(X),
    ]


def _pdp_stage(X: list) -> list:
    out = ["[4] Partial digest reconstruction", f"sites X (from [2]): {X}"]
    if len(X) > MAX_POINTS:
        return out + [f"skipped: {len(X)} points exceeds the limit of {MAX_POINTS}"]
    L = sorted(l3.delta_multiset(X).elements())
    total = l3.search_space(L)[2]
    out += [f"L = sorted Delta X: {L}", "brute_force_pdp", f"candidates tested: {total}"]
    if total > l3.MAX_COMBINATIONS:
        out.append("solutions: skipped (too many combinations)")
    else:
        out.append(f"solutions: {l3.brute_force_pdp(L)}")
    sols, stats = l4.partial_digest(L)
    pairs = [f"{s} <-> {l3.mirror(s)}" for s in sols if s <= l3.mirror(s)]
    found = "yes (X is among the solutions)" if X in sols else "no"
    return out + [
        "partial_digest",
        f"recursive calls: {stats['calls']}",
        f"candidates tested: {stats['tested']}",
        f"solutions: {sols}",
        f"mirror pairs: {'; '.join(pairs) or 'none'}",
        f"reconstructed: {found}",
    ]


def _motif_stage(records: dict, motif_len: int) -> list:
    if len(records) >= 2:
        dna, source = list(records.values()), "input FASTA"
        starts = (1,) * len(dna)
    else:
        dna = list(l1.parse_fasta(_fixture("motif_example.txt")).values())
        source = "data/motif_example.txt"
        fits = len(dna) == len(EXAMPLE_STARTS) and all(
            p <= len(s) - motif_len + 1 for s, p in zip(dna, EXAMPLE_STARTS))
        starts = EXAMPLE_STARTS if fits else (1,) * len(dna)
    motifs = l5.extract(dna, starts, motif_len)
    out = [
        "[5] Motif analysis",
        f"source: {source} ({len(dna)} sequences)",
        f"start vector: {starts}",
        f"consensus: {l5.consensus(motifs)}",
        f"consensus score: {l5.score(motifs)}",
        f"greedy score: {l5.score(l5.greedy_motif_search(dna, motif_len))}",
    ]
    if l5.start_vector_count(dna, motif_len) > l5.MAX_START_VECTORS:
        out.append("brute-force score: skipped (search space too large)")
    else:
        out.append(f"brute-force score: {l5.brute_force_motif(dna, motif_len)[1]}")
    if motif_len > l6.MAX_MEDIAN_LENGTH:
        return out + [f"median string: skipped (length over {l6.MAX_MEDIAN_LENGTH})"]
    median, distance, visited, leaves = l6.median_string_bb(dna, motif_len)
    vertices = sum(4 ** i for i in range(motif_len + 1))
    return out + [
        f"median string: {median}",
        f"total distance: {distance}",
        f"vertices visited: {visited} / {vertices}",
        f"leaves examined: {leaves} / {4 ** motif_len}",
    ]


def _rearrangement_stage(permutation) -> list:
    if permutation is None:
        perm, source = parse_permutation(_fixture("permutation.txt")), "data/permutation.txt"
    else:
        perm, source = _validate.permutation(permutation), "--permutation"
    steps = l7.simple_reversal_sort(perm)
    exact = l7.bfs_distances(len(perm))[perm] if len(perm) <= l7.MAX_BFS_N else None
    if exact is None:
        distance = f"skipped (n > {l7.MAX_BFS_N})"
        ratio = "not available"
    else:
        distance = str(exact)
        value = len(steps) / exact if exact else 1.0
        ratio = f"{len(steps)} / {exact} = {value:.3g}" if exact else "1.0"
    moves = " ".join(f"p({i},{j})" for (i, j), _ in steps) or "(already sorted)"
    return [
        "[6] Rearrangement demo",
        f"source: {source}",
        f"permutation: {perm}",
        f"BFS exact distance: {distance}",
        "simple_reversal_sort:",
        moves,
        f"steps: {len(steps)}",
        f"approximation ratio: {ratio}",
        f"pancake_sort({perm}): {l7.pancake_sort(perm)}",
    ]


def run_pipeline(fasta_text: str, enzyme: str, cut_offset: int = 1, motif_len: int = 4,
                 window: int = 20, permutation: tuple = None,
                 input_label: str = "input.fasta") -> str:
    """Return the deterministic report. window must be >= 1 (shown in the header)."""
    records = l1.parse_fasta(fasta_text)
    if not records:
        raise ValueError("FASTA input has no records")
    enzyme = _validate.dna(enzyme, "enzyme")
    if not _validate.is_int(window) or window < 1:
        raise ValueError("window must be a positive integer")
    header = [
        "BioKit report",
        "=============",
        f"input: {input_label}",
        f"enzyme={enzyme} cut_offset={cut_offset} motif_len={motif_len} window={window}",
        f"records: {len(records)}",
    ]
    summary = ["[1] FASTA summary", "name length GC"]
    summary += [f"{n} {len(s)} {l1.gc_content(s):.3f}" for n, s in records.items()]
    sections = [header, summary]
    sections += _digest_stages(next(iter(records.values())), enzyme, cut_offset)
    sections += [_motif_stage(records, motif_len), _rearrangement_stage(permutation),
                 ["end of report"]]
    return "\n\n".join("\n".join(s) for s in sections) + "\n"
