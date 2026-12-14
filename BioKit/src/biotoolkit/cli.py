"""Subcommand interface. It only parses input and formats output."""
import argparse
import sys
from pathlib import Path

from biotoolkit import lab1_dna as l1
from biotoolkit import lab2_ops as l2
from biotoolkit import lab3_pdp_brute as l3
from biotoolkit import lab4_pdp_bb as l4
from biotoolkit import lab5_motif_score as l5
from biotoolkit import lab6_motif_search as l6
from biotoolkit import lab7_rearrangements as l7
from biotoolkit import pipeline

ERRORS = (ValueError, TypeError, ArithmeticError, OSError, RecursionError, MemoryError)


def _read(path: str) -> str:
    return Path(path).read_text(encoding="utf-8-sig")


def cmd_fasta(a):
    for name, seq in l1.parse_fasta(_read(a.fasta)).items():
        print(f"{name} length={len(seq)} gc={l1.gc_content(seq):.3f}")
        if a.window is not None:
            start, window, gc = l1.most_gc_rich_window(seq, a.window)
            print(f"  richest window (0-based start {start}): {window} gc={gc:.3f}")


def cmd_translate(a):
    print(f"mRNA: {l2.transcribe(a.dna)}")
    print(f"protein: {l2.translate(a.dna)}")


def cmd_mutate(a):
    print(l2.classify(a.orig, a.mut))


def cmd_digest(a):
    print(f"positions (1-based): {l1.find_sites(a.seq, a.enzyme)}")
    print(f"lengths: {[len(f) for f in l2.digest(a.seq, a.enzyme, a.cut_offset)]}")


def cmd_pdp_brute(a):
    print(f"solutions: {l3.brute_force_pdp(a.distances)}")


def cmd_pdp_bb(a):
    sols, stats = l4.partial_digest(a.distances)
    print(f"solutions: {sols}\ncalls: {stats['calls']}\ntested: {stats['tested']}")


def cmd_motif_score(a):
    if a.starts is None:
        motifs, length = a.sequences, None
    else:
        length = a.length if a.length is not None else 0
        motifs = l5.extract(a.sequences, a.starts, length)
        print(f"consensus_score: {l5.consensus_score(a.sequences, a.starts, length)}")
    counts = l5.profile(motifs)
    for base, row in counts.items():
        print(f"{base}: {row}")
    print(f"consensus: {l5.consensus(motifs)}\nscore: {l5.score(motifs)}")
    content = [round(l5.info_content(list(col)), 3) for col in zip(*counts.values())]
    print(f"information content: {content}")


def cmd_motif_search(a):
    print(f"greedy: {l5.greedy_motif_search(a.sequences, a.length)}")
    print(f"brute force motif: {l5.brute_force_motif(a.sequences, a.length)}")
    print(f"brute force median: {l6.brute_force_median(a.sequences, a.length)}")
    print(f"median (branch and bound): {l6.median_string_bb(a.sequences, a.length)}")


def cmd_reversals(a):
    perm = pipeline.parse_permutation(" ".join(a.permutation))
    for (i, j), result in l7.simple_reversal_sort(perm):
        print(f"p({i},{j}) -> {result}")
    print(f"exact distance: {l7.bfs_distances(len(perm))[perm]}")


def cmd_pancake(a):
    print(l7.pancake_sort(pipeline.parse_permutation(" ".join(a.permutation))))


def cmd_pipeline(a):
    perm = None
    if a.permutation is not None:
        perm = pipeline.parse_permutation(" ".join(a.permutation))
    report = pipeline.run_pipeline(
        _read(a.fasta), a.enzyme, cut_offset=a.cut_offset, motif_len=a.motif_len,
        window=a.window, permutation=perm, input_label=Path(a.fasta).name)
    # Bytes, so Windows does not turn "\n" into "\r\n".
    Path(a.output).write_bytes(report.encode("utf-8"))
    print(report, end="")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="toolkit", description="BioKit command line")
    sub = parser.add_subparsers(dest="command", required=True)

    def add(name, func, help_text):
        p = sub.add_parser(name, help=help_text, description=help_text)
        p.set_defaults(func=func)
        return p

    p = add("fasta", cmd_fasta, "summarise a FASTA file")
    p.add_argument("--fasta", required=True)
    p.add_argument("--window", type=int)
    add("translate", cmd_translate, "transcribe and translate").add_argument("dna")
    p = add("mutate", cmd_mutate, "classify a mutation")
    p.add_argument("orig")
    p.add_argument("mut")
    p = add("digest", cmd_digest, "restriction digest of a sequence")
    p.add_argument("seq")
    p.add_argument("--enzyme", required=True)
    p.add_argument("--cut-offset", type=int, default=1)
    for name, func in (("pdp-brute", cmd_pdp_brute), ("pdp-bb", cmd_pdp_bb)):
        add(name, func, "solve a partial digest").add_argument("distances", type=int, nargs="*")
    p = add("motif-score", cmd_motif_score, "score motifs, or l-mers at --starts")
    p.add_argument("sequences", nargs="+")
    p.add_argument("--starts", type=int, nargs="+")
    p.add_argument("--length", type=int)
    p = add("motif-search", cmd_motif_search, "greedy, brute force and median search")
    p.add_argument("sequences", nargs="+")
    p.add_argument("--length", type=int, required=True)
    for name, func in (("reversals", cmd_reversals), ("pancake", cmd_pancake)):
        add(name, func, f"{name} on a permutation").add_argument("permutation", nargs="+")
    p = add("pipeline", cmd_pipeline, "run all six stages and write the report")
    p.add_argument("--fasta", required=True)
    p.add_argument("--enzyme", required=True)
    p.add_argument("--cut-offset", type=int, default=1)
    p.add_argument("--motif-len", type=int, default=4)
    p.add_argument("--window", type=int, default=20)
    p.add_argument("--permutation", nargs="+")
    p.add_argument("--output", default="report.txt")
    return parser


def run(argv: list) -> int:
    """Run one command; return an exit status instead of raising."""
    try:
        args = build_parser().parse_args(argv)
        args.func(args)
    except SystemExit as exc:  # argparse --help or usage error
        return int(exc.code or 0)
    except ERRORS as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    return 0


def main(argv: list = None) -> None:
    sys.exit(run(sys.argv[1:] if argv is None else argv))


if __name__ == "__main__":
    main()
