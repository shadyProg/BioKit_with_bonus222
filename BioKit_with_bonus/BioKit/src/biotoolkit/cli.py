"""Subcommand CLI (`toolkit`). Thin layer: parse args, call lab functions."""
import argparse
import sys
from pathlib import Path

from . import (lab1_dna as L1, lab2_ops as L2, lab3_pdp_brute as L3,
               lab4_pdp_bb as L4, lab5_motif_score as L5,
               lab6_motif_search as L6, lab7_rearrangements as L7)
from . import parallel as PAR
from .pipeline import (run_pipeline, read_text, parse_int_list,
                       input_label, parse_sequences, MAX_BFS_N)


def _first_record(args):
    if getattr(args, "seq", None):
        return args.seq.upper()
    recs = L1.parse_fasta(read_text(args.fasta))
    return next(iter(recs.values()), "")


def cmd_fasta(a):
    print("name length GC")
    for n, s in L1.parse_fasta(read_text(a.file)).items():
        print(f"{n} {len(s)} {L1.gc_content(s):.3f}")


def cmd_translate(a):
    print(L2.translate(a.seq))


def cmd_mutate(a):
    print(L2.classify(a.original.upper(), a.mutated.upper()))


def cmd_digest(a):
    seq = _first_record(a)
    frags = L2.digest(seq, a.enzyme, a.cut_offset)
    print("positions:", L1.find_sites(seq, a.enzyme))
    print("lengths:", [len(f) for f in frags])


def cmd_pdp_brute(a):
    sols, tested = PAR.parallel_brute_force_pdp(a.L, a.jobs)
    print("candidates tested:", tested)
    print("solutions:", sorted(sols))


def cmd_pdp_bb(a):
    sols, st = L4.partial_digest(a.L)
    print("recursive calls:", st["calls"])
    print("candidates tested:", st["tested"])
    print("solutions:", sorted(sols))


def cmd_motif_score(a):
    dna = parse_sequences(read_text(a.file))
    starts = a.starts or [1] * len(dna)
    subs = [s[p - 1:p - 1 + a.l] for s, p in zip(dna, starts)]
    print("l-mers:", subs)
    print("consensus:", L5.consensus(subs))
    print("consensus score:", L5.consensus_score(dna, starts, a.l))
    if a.search:
        print("greedy score:", L5.score(L5.greedy_motif_search(dna, a.l)))
        print("brute-force:", PAR.parallel_brute_force_motif(dna, a.l, a.jobs))


def cmd_motif_search(a):
    dna = parse_sequences(read_text(a.file))
    pat, td, vis, lv = L6.median_string_bb(dna, a.l)
    print("median string:", pat)
    print("total distance:", td)
    print(f"vertices visited: {vis} / {(4 ** (a.l + 1) - 1) // 3}")
    print(f"leaves examined: {lv} / {4 ** a.l}")


def cmd_reversals(a):
    steps = L7.simple_reversal_sort(a.perm)
    print("steps:", " ".join(f"p({i},{j})" for (i, j), _ in steps) or "(already sorted)")
    print("count:", len(steps))
    if len(a.perm) <= MAX_BFS_N:
        print("BFS exact distance:", PAR.parallel_bfs_distances(len(a.perm), a.jobs)[tuple(a.perm)])


def cmd_pancake(a):
    print("flips:", L7.pancake_sort(a.perm))


def cmd_bench(a):
    for w in (a.workload,) if a.workload != "all" else tuple(PAR.WORKLOADS):
        print(PAR.format_benchmark(w, PAR.benchmark(w, a.jobs_list)))
        print()


def cmd_gui(a):
    from . import gui
    return gui.main()


def cmd_pipeline(a):
    text = read_text(a.fasta)
    report = run_pipeline(text, a.enzyme, a.cut_offset, a.motif_len, a.window,
                          a.permutation, input_label(a.fasta), a.jobs)
    Path(a.out).write_text(report, encoding="utf-8", newline="\n")
    print(f"wrote {a.out}")


def build_parser():
    p = argparse.ArgumentParser(prog="toolkit", description="BioKit subcommand CLI")
    sub = p.add_subparsers(dest="command", required=True)

    def add(name, fn, help_):
        sp = sub.add_parser(name, help=help_)
        sp.set_defaults(func=fn)
        return sp

    sp = add("fasta", cmd_fasta, "length and GC per FASTA record")
    sp.add_argument("file")
    sp = add("translate", cmd_translate, "translate DNA/mRNA from first AUG")
    sp.add_argument("seq")
    sp = add("mutate", cmd_mutate, "classify a given mutation (does not generate one)")
    sp.add_argument("original"); sp.add_argument("mutated")
    sp = add("digest", cmd_digest, "restriction digest of a sequence or FASTA record 1")
    g = sp.add_mutually_exclusive_group(required=True)
    g.add_argument("--seq"); g.add_argument("--fasta")
    sp.add_argument("--enzyme", default="GAATTC")
    sp.add_argument("--cut-offset", type=int, default=1)
    for name, fn, h in (("pdp-brute", cmd_pdp_brute, "brute-force partial digest"),
                        ("pdp-bb", cmd_pdp_bb, "PLACE partial digest")):
        sp = add(name, fn, h)
        sp.add_argument("L", nargs="+", type=int)
    sp = add("motif-score", cmd_motif_score, "consensus and score of a start vector")
    sp.add_argument("file"); sp.add_argument("-l", type=int, default=8)
    sp.add_argument("--starts", nargs="+", type=int)
    sp.add_argument("--search", action="store_true", help="also run greedy and brute force")
    sp = add("motif-search", cmd_motif_search, "median string branch and bound")
    sp.add_argument("file"); sp.add_argument("-l", type=int, default=4)
    sp = add("reversals", cmd_reversals, "simple reversal sort + exact distance")
    sp.add_argument("perm", nargs="+", type=int)
    sp = add("pancake", cmd_pancake, "pancake (prefix reversal) sort")
    sp.add_argument("perm", nargs="+", type=int)
    sp = add("pipeline", cmd_pipeline, "full six-stage analysis -> report.txt")
    sp.add_argument("--fasta", required=True)
    sp.add_argument("--enzyme", required=True)
    sp.add_argument("--cut-offset", type=int, default=1)
    sp.add_argument("--motif-len", type=int, default=4)
    sp.add_argument("--window", type=int, default=20)
    sp.add_argument("--permutation", nargs="+", type=str)
    sp.add_argument("--out", default="report.txt")
    sp = add("bench", cmd_bench, "benchmark serial vs parallel search (Bonus A)")
    sp.add_argument("--workload", choices=["pdp", "motif", "bfs", "all"], default="all")
    sp.add_argument("--jobs-list", nargs="+", type=int, default=[1, 2, 4, 8])
    add("gui", cmd_gui, "Tkinter visualisation (Bonus B)")
    for name in ("pdp-brute", "motif-score", "reversals", "pipeline"):
        sub.choices[name].add_argument("--jobs", type=int, default=1, metavar="K",
                                       help="worker processes for the exponential search (default 1 = serial)")
    return p


def main(argv=None):
    parser = build_parser()
    a = parser.parse_args(argv)
    if getattr(a, "permutation", None) is not None:
        try:
            a.permutation = parse_int_list(a.permutation)
        except ValueError:
            parser.error("--permutation expects integers")
    try:
        rc = a.func(a)
    except (OSError, ValueError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 1
    return rc or 0


if __name__ == "__main__":
    sys.exit(main())
