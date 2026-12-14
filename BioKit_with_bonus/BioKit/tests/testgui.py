"""Tests for Bonus A (parallel search) and Bonus B (GUI data + drawing)."""
import contextlib
import io
import sys
import tempfile
import types
import unittest
from pathlib import Path
 
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
 
from biotoolkit import (cli, gui, lab3_pdp_brute as L3, lab5_motif_score as L5,  # noqa: E402
                        lab7_rearrangements as L7, parallel as P, pipeline)
 
SMALL = ["GGCACGTCAATA", "CGGTTCAATGCC", "CTACTGCATGCT", "CTTGTGGTTCAT"]
L_EX = [2, 2, 3, 3, 4, 5, 6, 7, 8, 10]
FASTA = (ROOT / "data" / "example.fasta").read_text()
 
 
class TestParallelParity(unittest.TestCase):
    def test_pdp_matches_serial(self):
        for jobs in (1, 2, 3):
            self.assertEqual(P.parallel_brute_force_pdp(L_EX, jobs),
                             L3.brute_force_pdp_stats(L_EX))
        self.assertEqual(P.parallel_brute_force_pdp(L_EX, 2)[0],
                         [[0, 2, 4, 7, 10], [0, 3, 6, 8, 10]])
        self.assertEqual(P.parallel_brute_force_pdp(L_EX, 2)[1], 35)
 
    def test_pdp_edge_cases(self):
        self.assertEqual(P.parallel_brute_force_pdp([], 2), ([], 0))
        self.assertEqual(P.parallel_brute_force_pdp([1, 2, 4, 5, 7], 2), ([], 0))
        self.assertEqual(P.parallel_brute_force_pdp([5], 2)[0], [[0, 5]])
 
    def test_motif_matches_serial(self):
        self.assertEqual(P.parallel_brute_force_motif(SMALL, 4, 2), ((6, 4, 5, 8), 14))
        dna = P.make_motif_instance(4, 14)
        self.assertEqual(P.parallel_brute_force_motif(dna, 5, 3),
                         L5.brute_force_motif(dna, 5))
        self.assertEqual(P.parallel_brute_force_motif(["ACG"], 8, 2), ((), 0))
 
    def test_bfs_matches_serial(self):
        for n in (1, 3, 5, 6):
            self.assertEqual(P.parallel_bfs_distances(n, 2), L7.bfs_distances(n))
        self.assertEqual(P.distance_histogram(P.parallel_bfs_distances(6, 2)),
                         {0: 1, 1: 15, 2: 129, 3: 389, 4: 184, 5: 2})
 
    def test_instances_are_reproducible(self):
        self.assertEqual(P.make_pdp_instance(6), P.make_pdp_instance(6))
        self.assertEqual(P.make_motif_instance(3, 10), P.make_motif_instance(3, 10))
 
    def test_benchmark_reports_parity(self):
        rows = P.benchmark("bfs", (1, 2))
        self.assertEqual([r[0] for r in rows], [1, 2])
        self.assertTrue(all(r[3] for r in rows))
        self.assertIn("parity", P.format_benchmark("bfs", rows))
 
 
class TestJobsInterfaces(unittest.TestCase):
    def test_pipeline_identical_with_jobs(self):
        serial = pipeline.run_pipeline(FASTA, "GAATTC", input_label="data/example.fasta")
        par = pipeline.run_pipeline(FASTA, "GAATTC", input_label="data/example.fasta", jobs=2)
        self.assertEqual(serial, par)
 
    def test_cli_jobs_flag(self):
        outs = []
        for jobs in ("1", "2"):
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                self.assertEqual(cli.main(["pdp-brute", *map(str, L_EX), "--jobs", jobs]), 0)
            outs.append(buf.getvalue())
        self.assertEqual(outs[0], outs[1])
        self.assertIn("candidates tested: 35", outs[0])
 
    def test_cli_pipeline_jobs_byte_identical(self):
        with tempfile.TemporaryDirectory() as d:
            files = []
            for jobs in ("1", "2"):
                out = Path(d) / f"r{jobs}.txt"
                with contextlib.redirect_stdout(io.StringIO()):
                    cli.main(["pipeline", "--fasta", str(ROOT / "data/example.fasta"),
                              "--enzyme", "GAATTC", "--jobs", jobs, "--out", str(out)])
                files.append(out.read_bytes())
            self.assertEqual(files[0], files[1])
 
 
class TestGuiData(unittest.TestCase):
    SEQ = ("ATGCGTTAGCGGCCATTGAATTCAAGCTTGGGGCCCGATATATTAGCGCGCGCGAATT")
 
    def test_restriction_map(self):
        d = gui.restriction_map_data(self.SEQ, "GAATTC")
        self.assertEqual(d["length"], 58)
        self.assertEqual(d["sites"], [18])
        self.assertEqual(d["cuts"], [18])
        self.assertEqual(d["fragments"], [18, 40])      # same as the pipeline report
 
    def test_restriction_map_edge_cases(self):
        self.assertEqual(gui.restriction_map_data(self.SEQ, "CCCCCC")["fragments"], [58])
        self.assertEqual(gui.restriction_map_data("", "GAATTC")["fragments"], [])
        self.assertEqual(gui.restriction_map_data(self.SEQ.lower(), "gaattc")["cuts"], [18])
 
    def test_gc_plot(self):
        pts = gui.gc_plot_data(self.SEQ, 20)
        self.assertEqual(len(pts), 39)
        self.assertEqual(pts[0][0], 1)
        best = max(pts, key=lambda p: p[1])
        self.assertEqual(best[0], 18)                   # 1-based == 0-based 17 + 1
        self.assertAlmostEqual(best[1], 0.6, places=3)
        self.assertEqual(gui.gc_plot_data("ACGT", 20), [])
 
    def test_motif_logo(self):
        cols = gui.motif_logo_data(["ACGT"] * 3, 4, starts=(1, 1, 1))
        self.assertEqual(len(cols), 4)
        self.assertEqual(cols[0], [("A", 2.0)])         # fully conserved column = 2 bits
        mixed = gui.motif_logo_data(["AAAA", "CCCC"], 4, starts=(1, 1))
        self.assertAlmostEqual(sum(h for _, h in mixed[0]), 1.0, places=3)
        self.assertEqual(gui.motif_logo_data(["AC", "AC"], 8), [])
 
    def test_permutation_diagram(self):
        st = gui.permutation_diagram_data((6, 1, 2, 3, 4, 5))
        self.assertEqual(st[0], (None, (6, 1, 2, 3, 4, 5)))
        self.assertEqual(len(st) - 1, 5)                # same 5 steps as the pipeline
        self.assertEqual(st[-1][1], (1, 2, 3, 4, 5, 6))
        self.assertEqual([mv for mv, _ in st[1:]], [(1, 2), (2, 3), (3, 4), (4, 5), (5, 6)])
 
 
class TestGuiEdges(unittest.TestCase):
    def test_cut_at_sequence_end_keeps_its_marker(self):
        d = gui.restriction_map_data("AAGG", "GG", 2)
        self.assertEqual((d["sites"], d["cuts"], d["fragments"]), ([3], [4], [4]))
 
    def test_downsample_keeps_extremes(self):
        points = [(i, 0.5) for i in range(1000)]
        points[123], points[877] = (123, 1.0), (877, 0.0)
        small = gui.downsample(points, 50)
        self.assertLessEqual(len(small), 100)
        self.assertIn((123, 1.0), small)
        self.assertIn((877, 0.0), small)
        self.assertEqual(small, sorted(small))
 
    def test_logo_column_without_acgt(self):
        self.assertEqual(gui.motif_logo_data(["N", "N"], 1, starts=(1, 1)), [[]])
 
 
class _Rec:
    """Records canvas calls; accepts any widget method."""
    def __init__(self, *a, **k):
        self.calls = []
 
    def __getattr__(self, name):
        def f(*a, **k):
            self.calls.append(name)
            return None
        return f
 
 
class _Var:
    def __init__(self, value=""):
        self.value = value
 
    def get(self):
        return self.value
 
    def set(self, v):
        self.value = v
 
 
class TestGuiDrawing(unittest.TestCase):
    """Runs the drawing code against a stub tkinter (works without a display)."""
 
    def setUp(self):
        tk = types.ModuleType("tkinter")
        tk.StringVar = _Var
        tk.Canvas = _Rec
        tk.Tk = _Rec
        ttk = types.ModuleType("tkinter.ttk")
        for n in ("Frame", "Label", "Entry", "Button", "Notebook", "Scrollbar", "Style"):
            setattr(ttk, n, _Rec)
        tk.ttk, tk.filedialog, tk.messagebox = ttk, _Rec(), _Rec()
        self._saved = {k: sys.modules.get(k) for k in ("tkinter", "tkinter.ttk")}
        sys.modules["tkinter"], sys.modules["tkinter.ttk"] = tk, ttk
 
    def tearDown(self):
        for k, v in self._saved.items():
            if v is None:
                sys.modules.pop(k, None)
            else:
                sys.modules[k] = v
 
    def test_all_views_draw(self):
        app = gui.BioKitApp()
        app.v["fasta"].set(str(ROOT / "data" / "example.fasta"))
        app.draw_all()
        self.assertEqual(app.status.get(), "sequence length 58")
        for key in ("map", "gc", "logo", "perm"):
            self.assertIn("create_rectangle" if key != "gc" else "create_line",
                          app.canvas[key].calls, key)
 
    def test_one_bad_field_does_not_block_other_views(self):
        app = gui.BioKitApp()
        app.v["fasta"].set(str(ROOT / "data" / "example.fasta"))
        app.v["window"].set("abc")
        app.draw_all()
        self.assertTrue(app.status.get().startswith("error: GC window"))
        self.assertIn("create_rectangle", app.canvas["map"].calls)
        self.assertIn("create_rectangle", app.canvas["logo"].calls)
 
    def test_bad_input_does_not_crash(self):
        app = gui.BioKitApp()
        app.v["fasta"].set("/no/such/file.fasta")
        app.draw_all()
        self.assertTrue(app.status.get().startswith("error"))
        app.v["perm"].set("1 1 2")
        app.draw_perm()
 
 
if __name__ == "__main__":
    unittest.main()
 