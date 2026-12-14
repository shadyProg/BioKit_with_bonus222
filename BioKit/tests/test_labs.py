import unittest
from collections import Counter

from biotoolkit import lab1_dna as l1
from biotoolkit import lab2_ops as l2
from biotoolkit import lab3_pdp_brute as l3
from biotoolkit import lab4_pdp_bb as l4
from biotoolkit import lab5_motif_score as l5
from biotoolkit import lab6_motif_search as l6
from biotoolkit import lab7_rearrangements as l7
from biotoolkit.pipeline import DATA_DIR

SAMPLE = "ATGCGTTAGCGGCCATTGAATTCAAGCTTGGGGCCCGATATATTAGCGCGCGCGAATT"
PDP = [2, 2, 3, 3, 4, 5, 6, 7, 8, 10]
MAPS = [[0, 2, 4, 7, 10], [0, 3, 6, 8, 10]]


class Lab1(unittest.TestCase):
    def test_complements(self):
        self.assertEqual(l1.complement("ATGCGTTAGC"), "TACGCAATCG")
        self.assertEqual(l1.reverse_complement("atgcgttagc"), "GCTAACGCAT")

    def test_counts(self):
        self.assertEqual(l1.gc_content("ATGCGTTAGC"), 0.5)
        self.assertEqual(l1.gc_content(""), 0.0)
        self.assertEqual(l1.hydrogen_bonds("ATGC"), 10)
        self.assertTrue(l1.is_palindromic_site("GAATTC"))
        self.assertFalse(l1.is_palindromic_site("GATT"))
        self.assertEqual(l1.storage_mb(4_000_000), 1.0)

    def test_sites(self):
        self.assertEqual(l1.find_sites(SAMPLE, "GAATTC"), [18])
        self.assertEqual(l1.find_sites(SAMPLE, "AAGCTT"), [24])
        self.assertEqual(l1.find_sites(SAMPLE, "GGCC"), [11, 32])
        self.assertEqual(l1.find_sites("AAAA", "AA"), [1, 2, 3])
        self.assertEqual(l1.find_sites("", "AA"), [])

    def test_window(self):
        self.assertEqual(l1.most_gc_rich_window("ATGCGCAT", 4), (2, "GCGC", 1.0))
        for bad in (0, 9):
            with self.assertRaises(ValueError):
                l1.most_gc_rich_window("ATGCGCAT", bad)

    def test_fasta(self):
        self.assertEqual(l1.parse_fasta(">a x\nac\n\ngt\n>b\nTT\n"), {"a": "ACGT", "b": "TT"})
        for bad in ("ACGT", ">a\nAC\n>a\nGT", ">\nAC", ">a\nACNT"):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                l1.parse_fasta(bad)

    def test_invalid_input(self):
        for call in (l1.complement, l1.gc_content, l1.hydrogen_bonds):
            with self.assertRaises(ValueError):
                call("ACGN")
        with self.assertRaises(ValueError):
            l1.find_sites("ACGT", "")


class Lab2(unittest.TestCase):
    def test_translation(self):
        self.assertEqual(l2.transcribe("atgt"), "AUGU")
        self.assertEqual(l2.translate("AUGGCUUGGGGUUAA"), "MAWG")
        # The spec prints MAWG for this input, but UUG is leucine.
        self.assertEqual(l2.translate("AUGGCUUUGGGGUAA"), "MALG")
        self.assertEqual(l2.translate("CCCC"), "")
        self.assertEqual(l2.translate("ATGGC"), "M")
        self.assertEqual(l2.translate(""), "")
        for bad in ("ATGNNN", "AUGT"):
            with self.assertRaises(ValueError):
                l2.translate(bad)

    def test_classify(self):
        base = "ATGGCTTGGGGTTAA"
        self.assertEqual(l2.classify(base, "ATGGCCTGGGGTTAA"), "Silent")
        self.assertEqual(l2.classify(base, "ATGGATTGGGGTTAA"), "Missense")
        self.assertEqual(l2.classify(base, "ATGGCTTGAGGTTAA"), "Nonsense")
        self.assertEqual(l2.classify(base, "ATGGCTTGGGGTAA"), "Frameshift")

    def test_pcr(self):
        self.assertEqual(l2.pcr_copies(30, 1.0), 1073741824.0)
        self.assertEqual(l2.cycles_needed(10 ** 6), 20)
        self.assertEqual(l2.cycles_needed(1, 0), 0)
        with self.assertRaises(ValueError):
            l2.cycles_needed(10, 0)

    def test_digest(self):
        pieces = l2.digest("TTGAATTCAGGGGAATTCCCT", "GAATTC", 1)
        self.assertEqual(pieces, ["TTG", "AATTCAGGGG", "AATTCCCT"])
        self.assertEqual(l2.digest("ACGT", "GAATTC", 1), ["ACGT"])
        self.assertEqual(l2.digest("", "GAATTC", 1), [])
        self.assertEqual(l2.digest("AAGG", "GG", 2), ["AAGG"])
        for offset in (0, 7):
            with self.assertRaises(ValueError):
                l2.digest("ACGT", "GAATTC", offset)

    def test_copies(self):
        self.assertEqual(l2.copy_sequential("A", 3), (["A"] * 8, 8))
        self.assertEqual(l2.copy_doubling("A", 3), (["A"] * 8, 3))


class Lab3And4(unittest.TestCase):
    def test_triangular(self):
        self.assertEqual(l3.n_from_len(10), 5)
        self.assertIsNone(l3.n_from_len(5))

    def test_delta_keeps_multiplicity(self):
        self.assertEqual(l3.delta_multiset([0, 2, 4]), Counter({2: 2, 4: 1}))

    def test_brute_force(self):
        self.assertEqual(l3.brute_force_pdp(PDP), MAPS)
        self.assertEqual(l3.brute_force_pdp(Counter(PDP)), MAPS)
        self.assertEqual(l3.mirror(MAPS[0]), [0, 3, 6, 8, 10])
        self.assertEqual(l3.brute_force_pdp([]), [])
        self.assertEqual(l3.brute_force_pdp([1, 2]), [])

    def test_branch_and_bound(self):
        self.assertEqual(l4.partial_digest(PDP), (MAPS, {"calls": 7, "tested": 10}))
        self.assertEqual(l4.partial_digest([]), ([], {"calls": 0, "tested": 0}))
        self.assertEqual(l4.partial_digest([1, 2])[0], [])
        self.assertEqual(l4.distances(2, [0, 4]), Counter({2: 2}))
        with self.assertRaises(ValueError):
            l4.partial_digest([0, -1])

    def test_spdp(self):
        width, pairs, maps = l4.spdp([2, 12, 4, 10, 5, 9], [2, 2, 5, 5])
        self.assertEqual((width, pairs), (14, [(2, 12), (4, 10), (5, 9)]))
        self.assertEqual(maps, [[0, 2, 4, 9, 14], [0, 5, 10, 12, 14]])


class Lab5And6(unittest.TestCase):
    SITES = ["ACGTACGT"] * 3 + ["ACGTTCGT", "ACGAACGT"]
    DNA = ["ATGCGTAC", "ATGCGTTC", "ATGTGTAC"]

    @classmethod
    def setUpClass(cls):
        text = (DATA_DIR / "motif_example.txt").read_text()
        cls.fixture = list(l1.parse_fasta(text).values())

    def test_profile_and_score(self):
        motifs = ["ACG", "ATG", "ACT"]
        self.assertEqual(l5.profile(motifs), {"A": [3, 0, 0], "C": [0, 2, 0],
                                              "G": [0, 0, 2], "T": [0, 1, 1]})
        self.assertEqual(l5.consensus(motifs), "ACG")
        self.assertEqual(l5.score(motifs), 7)
        self.assertAlmostEqual(l5.info_content([3, 1, 0, 0]), 1.189, places=3)

    def test_fixture_score(self):
        self.assertEqual(l5.consensus_score(self.fixture, (11, 18, 4, 2, 10), 8), 36)

    def test_searches(self):
        self.assertEqual(l5.greedy_motif_search(self.DNA, 4), ["ATGC", "ATGC", "ATGT"])
        self.assertEqual(l5.brute_force_motif(self.DNA, 4), ((1, 1, 1), 11))
        self.assertEqual(l5.greedy_motif_search(["ACGT"], 2), ["AC"])

    def test_median(self):
        self.assertEqual(l6.median_string_bb(self.fixture, 4)[:3], ("ACGT", 0, 33))
        self.assertEqual(l6.brute_force_median(self.fixture, 4), ("ACGT", 0))
        self.assertEqual(l6.hamming("ACGT", "AGGA"), 2)
        self.assertEqual(l6.total_distance("AAA", ["AAT", "CCC"]), 4)
        self.assertEqual(l6.nearest_windows("GT", ["ACGTGT", "GTAA"]), [3, 1])

    def test_bad_input(self):
        calls = [
            lambda: l6.hamming("ACGT", "A"),
            lambda: l5.brute_force_motif(["ACG", "ACG"], 5),
            lambda: l5.greedy_motif_search(["ACG"], 0),
            lambda: l6.median_string_bb(["ACG"], 5),
            lambda: l6.brute_force_median([], 2),
            lambda: l5.profile(["AC", "A"]),
            lambda: l5.consensus([]),
            lambda: l5.consensus_score(["ACGT"], [0], 2),
            lambda: l5.consensus_score(["ACGT"], [1, 1], 2),
        ]
        for i, call in enumerate(calls):
            with self.subTest(case=i), self.assertRaises(ValueError):
                call()


class Lab7(unittest.TestCase):
    def test_reverse(self):
        self.assertEqual(l7.reverse((1, 2, 3, 4, 5, 6), 2, 4), (1, 4, 3, 2, 5, 6))
        with self.assertRaises(ValueError):
            l7.reverse((1, 2), 0, 2)

    def test_simple_sort_trace(self):
        self.assertEqual(l7.simple_reversal_sort((6, 1, 2, 3, 4, 5)), [
            ((1, 2), (1, 6, 2, 3, 4, 5)), ((2, 3), (1, 2, 6, 3, 4, 5)),
            ((3, 4), (1, 2, 3, 6, 4, 5)), ((4, 5), (1, 2, 3, 4, 6, 5)),
            ((5, 6), (1, 2, 3, 4, 5, 6))])

    def test_bfs(self):
        d = l7.bfs_distances(6)
        self.assertEqual((d[(6, 1, 2, 3, 4, 5)], max(d.values()), len(d)), (2, 5, 720))
        self.assertEqual(l7.bfs_distances(3, prefix_only=True)[(1, 3, 2)], 3)

    def test_pancake_and_length_one(self):
        self.assertEqual(l7.pancake_sort((3, 1, 4, 2)), [3, 4, 2, 3])
        self.assertEqual(l7.pancake_sort((1,)), [])
        self.assertEqual(l7.simple_reversal_sort((1,)), [])
        self.assertEqual(l7.bfs_distances(1), {(1,): 0})

    def test_invalid(self):
        for bad in ((), (1, 3), (1, 1), (0, 1), (1.0, 2.0)):
            for func in (l7.pancake_sort, l7.simple_reversal_sort):
                with self.subTest(p=bad, func=func.__name__), self.assertRaises(ValueError):
                    func(bad)
        with self.assertRaises(ValueError):
            l7.bfs_distances(10)


if __name__ == "__main__":
    unittest.main()
