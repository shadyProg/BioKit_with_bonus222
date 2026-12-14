import contextlib
import io
import os
import tempfile
import unittest
from pathlib import Path

from biotoolkit import cli, repl
from biotoolkit.pipeline import DATA_DIR, run_pipeline

FASTA = DATA_DIR / "example.fasta"
ARGS = ["--fasta", str(FASTA), "--enzyme", "GAATTC", "--motif-len", "4", "--window", "20"]


def quiet(func, *args):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        result = func(*args)
    return result, out.getvalue(), err.getvalue()


class Pipeline(unittest.TestCase):
    def report(self, fasta, enzyme="GAATTC", **kwargs):
        return run_pipeline(fasta, enzyme, **kwargs)

    def test_repl_and_cli_are_byte_identical(self):
        with tempfile.TemporaryDirectory() as tmp:
            a, b = os.path.join(tmp, "a.txt"), os.path.join(tmp, "b.txt")
            self.assertEqual(quiet(cli.run, ["pipeline", *ARGS, "--output", a])[0], 0)
            line = f'pipeline --fasta "{FASTA}" ' + " ".join(ARGS[2:]) + f' --output "{b}"'
            quiet(repl.execute, line, {})
            self.assertEqual(Path(a).read_bytes(), Path(b).read_bytes())
            committed = DATA_DIR.parent / "report.txt"
            self.assertEqual(Path(a).read_bytes(), committed.read_bytes())

    def test_sections_and_values(self):
        text = self.report(FASTA.read_text())
        for expected in ("seq1 58 0.517", "seq2 26 0.077", "positions: [18]",
                         "lengths: [18, 40]", "recursive calls: 3",
                         "BFS exact distance: 2", "steps: 5", "end of report"):
            self.assertIn(expected, text)

    def test_lowercase_matches_uppercase(self):
        text = FASTA.read_text()
        self.assertEqual(self.report(text.lower().replace("sample", "x"), "gaattc"),
                         self.report(text))

    def test_zero_sites_and_single_record_fallback(self):
        text = self.report(">a\nATATATATAT\n")
        self.assertIn("positions: []", text)
        self.assertIn("lengths: [10]", text)
        self.assertIn("source: data/motif_example.txt (5 sequences)", text)
        self.assertIn("reconstructed: yes", text)

    def test_large_inputs_are_skipped_not_hung(self):
        many = ">a\n" + "GAATTC" * 40 + "\n>b\n" + "ACGT" * 60 + "\n>c\n" + "ACGT" * 60 + "\n"
        text = self.report(many, permutation=tuple(range(1, 13)))
        self.assertIn("exceeds the limit", text)
        self.assertIn("brute-force score: skipped", text)
        self.assertIn("BFS exact distance: skipped", text)

    def test_sorted_permutation_ratio(self):
        self.assertIn("approximation ratio: 1.0", self.report(">a\nACGTACGT\n", permutation=(1,)))

    def test_errors_are_clean(self):
        for kwargs in ({"fasta": ""}, {"fasta": ">a\nACNN"}, {"fasta": ">a\nACGT\n>b\nAC\n"},
                       {"fasta": ">a\nACGTACGT", "cut_offset": 9},
                       {"fasta": ">a\nACGTACGT", "permutation": (2, 3)}):
            with self.subTest(**kwargs), self.assertRaises(ValueError):
                self.report(**kwargs)
        status, _, err = quiet(cli.run, ["pipeline", "--fasta", "nope", "--enzyme", "GAATTC"])
        self.assertEqual(status, 1)
        self.assertTrue(err.startswith("error:"))


class Interfaces(unittest.TestCase):
    def test_repl(self):
        session = {}
        quiet(repl.execute, 'set seq = "ATGC"', session)
        quiet(repl.execute, "r = reverse_complement(seq)", session)
        self.assertEqual(session, {"seq": "ATGC", "r": "GCAT"})
        self.assertIn("seq", quiet(repl.execute, "ls", session)[1])
        self.assertIn("find_sites", quiet(repl.execute, "help", session)[1])
        self.assertIn("seq: str", quiet(repl.execute, "help find_sites", session)[1])
        self.assertFalse(repl.execute("quit", session))

    def test_repl_rejects_unsafe_or_unknown(self):
        for line in ("foo", "foo()", "seq.upper()", "__import__('os')",
                     "open('x')", "2**100", "complement(seq=1)", "("):
            with self.subTest(line=line), self.assertRaises(ValueError):
                repl.execute(line, {"seq": "A"})

    def test_every_cli_subcommand(self):
        cases = [
            ["fasta", "--fasta", str(FASTA), "--window", "10"],
            ["translate", "ATGGCT"], ["mutate", "ATGGCT", "ATGGCC"],
            ["digest", "TTGAATTCAA", "--enzyme", "GAATTC"],
            ["pdp-brute", "2", "2", "4"], ["pdp-bb", "2", "2", "4"],
            ["motif-score", "ACG", "ATG"],
            ["motif-score", "ACGT", "ACGT", "--starts", "1", "2", "--length", "2"],
            ["motif-search", "ACGT", "ACGA", "--length", "2"],
            ["reversals", "3", "1", "2"], ["pancake", "3,1,4,2"],
        ]
        for argv in cases:
            with self.subTest(cmd=argv[0]):
                status, out, err = quiet(cli.run, argv)
                self.assertEqual((status, err), (0, ""))
                self.assertTrue(out)


if __name__ == "__main__":
    unittest.main()
