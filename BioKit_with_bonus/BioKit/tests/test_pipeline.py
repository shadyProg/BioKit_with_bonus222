"""Pipeline, REPL, CLI and determinism tests."""
import contextlib
import io
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from biotoolkit import cli, pipeline, repl                 # noqa: E402

FASTA_PATH = ROOT / "data" / "example.fasta"
FASTA_TEXT = FASTA_PATH.read_text(encoding="utf-8")


def report(text=FASTA_TEXT, enzyme="GAATTC", **kw):
    return pipeline.run_pipeline(text, enzyme, input_label="data/example.fasta", **kw)


class TestPipeline(unittest.TestCase):
    def test_six_sections_in_order(self):
        r = report()
        idx = [r.index(h) for h in ("[1] FASTA summary", "[2] Restriction sites",
                                    "[3] Digest fragments", "[4] Partial digest",
                                    "[5] Motif analysis", "[6] Rearrangement demo")]
        self.assertEqual(idx, sorted(idx))
        self.assertTrue(r.startswith("BioKit report\n=============\n"))
        self.assertTrue(r.endswith("end of report\n"))

    def test_reference_values(self):
        r = report()
        for needle in ("seq1 58 0.517", "seq2 26 0.077", "positions: [18]",
                       "lengths: [18, 40]", "sites X (from [2]): [0, 18, 58]",
                       "L = sorted Delta X: [18, 40, 58]", "recursive calls: 3",
                       "solutions: [[0, 18, 58], [0, 40, 58]]",
                       "reconstructed: yes (X is among the solutions)",
                       "BFS exact distance: 2", "steps: 5",
                       "p(1,2) p(2,3) p(3,4) p(4,5) p(5,6)",
                       "approximation ratio: 5 / 2 = 2.5",
                       "pancake_sort((3,1,4,2)): [3, 4, 2, 3]"):
            self.assertIn(needle, r)

    def test_motif_example_source_matches_reference(self):
        old = pipeline.USE_INPUT_FASTA_FOR_MOTIFS
        pipeline.USE_INPUT_FASTA_FOR_MOTIFS = False
        try:
            r = report()
        finally:
            pipeline.USE_INPUT_FASTA_FOR_MOTIFS = old
        for needle in ("source: data/motif_example.txt (5 sequences)",
                       "start vector: (11, 18, 4, 2, 10)", "consensus: ACGTACGT",
                       "consensus score: 36", "greedy score: 36", "brute-force score: 36"):
            self.assertIn(needle, r)

    def test_deterministic(self):
        self.assertEqual(report(), report())

    def test_committed_report_is_current(self):
        committed = (ROOT / "report.txt").read_text(encoding="utf-8")
        self.assertEqual(report(), committed)

    def test_data_files_match_embedded_defaults(self):
        txt = (ROOT / "data" / "motif_example.txt").read_text().split()
        self.assertEqual(txt, pipeline.MOTIF_EXAMPLE)
        perm = tuple(int(x) for x in (ROOT / "data" / "permutation.txt").read_text().split())
        self.assertEqual(perm, pipeline.DEFAULT_PERMUTATION)

    def test_no_absolute_paths_in_label(self):
        self.assertEqual(pipeline.input_label(str(FASTA_PATH)), "example.fasta")
        self.assertEqual(pipeline.input_label("data/example.fasta"), "data/example.fasta")

    def test_edge_lowercase_fasta(self):
        self.assertEqual(report(FASTA_TEXT.lower()).split("[1]")[1],
                         report().split("[1]")[1])

    def test_edge_zero_site_enzyme(self):
        r = report(enzyme="CCCCCC")
        self.assertIn("positions: []", r)
        self.assertIn("lengths: [58]", r)
        self.assertIn("sites X (from [2]): [0, 58]", r)

    def test_edge_empty_and_long_motif(self):
        self.assertIn("records: 0", report(""))
        r = report(motif_len=40)
        self.assertIn("skipped", r)

    def test_edge_permutations(self):
        self.assertIn("steps: 0", report(permutation=(1,)))
        self.assertIn("invalid permutation", report(permutation=(1, 3)))
        self.assertIn("n/a (already sorted)", report(permutation=(1, 2, 3)))


class TestInterfaces(unittest.TestCase):
    def test_repl_and_cli_write_identical_bytes(self):
        with tempfile.TemporaryDirectory() as d:
            o1, o2 = Path(d, "cli.txt"), Path(d, "repl.txt")
            fa = FASTA_PATH.as_posix()
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(cli.main(["pipeline", "--fasta", fa, "--enzyme", "GAATTC",
                                           "--motif-len", "4", "--window", "20",
                                           "--out", str(o1)]), 0)
            out, _ = repl.Repl().execute(
                f'pipeline("{fa}", "GAATTC", motif_len=4, window=20, out="{o2.as_posix()}")')
            self.assertIn("wrote", out)
            self.assertEqual(o1.read_bytes(), o2.read_bytes())

    def test_repl_basics(self):
        r = repl.Repl()
        self.assertEqual(r.execute('set seq = "ATGCGTTAGC"'), (None, True))
        self.assertEqual(r.execute("reverse_complement(seq)"), ("'GCTAACGCAT'", True))
        self.assertEqual(r.execute("find_sites(seq, 'GC')")[0], "[3, 9]")
        self.assertEqual(r.execute("pdp_brute([2,2,3,3,4,5,6,7,8,10])")[0],
                         "[[0, 2, 4, 7, 10], [0, 3, 6, 8, 10]]")
        self.assertIn("seq", r.execute("ls")[0])
        self.assertIn("reverse_complement", r.execute("help")[0])
        self.assertIn("gc_content(", r.execute("help gc_content")[0])
        self.assertEqual(r.execute("quit"), (None, False))

    def test_repl_errors_do_not_crash(self):
        r = repl.Repl()
        self.assertEqual(r.execute("foo(1)"),
                         ("error: unknown command 'foo'. try 'help'.", True))
        self.assertEqual(r.execute("foo"),
                         ("error: unknown command 'foo'. try 'help'.", True))
        for bad in ("gc_content()", "gc_content(1)", "1 +", "__import__('os')",
                    "gc_content(x)", "set help = 1"):
            out, keep = r.execute(bad)
            self.assertTrue(keep)
            self.assertTrue(out.startswith("error:"), bad)

    def test_cli_subcommands(self):
        for argv in (["fasta", str(FASTA_PATH)], ["translate", "AUGGCUUGGGGCUAA"],
                     ["mutate", "AUGGCUUGGGGCUAA", "AUGGCCUGGGGCUAA"],
                     ["digest", "--fasta", str(FASTA_PATH)],
                     ["pdp-brute", "1", "2", "3"], ["pdp-bb", "1", "2", "3"],
                     ["motif-score", str(ROOT / "data/motif_example.txt"), "-l", "8",
                      "--starts", "11", "18", "4", "2", "10", "--search"],
                     ["motif-search", str(ROOT / "data/motif_example.txt"), "-l", "4"],
                     ["reversals", "6", "1", "2", "3", "4", "5"],
                     ["pancake", "3", "1", "4", "2"]):
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(cli.main(argv), 0, argv)


if __name__ == "__main__":
    unittest.main()


class TestReplAssignment(unittest.TestCase):
    def test_bare_assignment_and_set(self):
        r = repl.Repl()
        r.execute('seq = "ATGCGTTAGC"')
        r.execute('set sites = find_sites("AAGAATTC", "GAATTC")')
        self.assertEqual(r.vars["seq"], "ATGCGTTAGC")
        self.assertEqual(r.vars["sites"], [3])
        self.assertEqual(r.execute("reverse_complement(seq)")[0], "'GCTAACGCAT'")
        self.assertIn("unknown command 'foo'", r.execute("foo()")[0])
