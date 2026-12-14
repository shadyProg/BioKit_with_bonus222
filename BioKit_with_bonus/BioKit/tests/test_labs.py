"""Regression tests for Labs 1-7 (stdlib unittest only)."""
import random
import sys
import unittest
from collections import Counter
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from biotoolkit.lab1_dna import *                       # noqa: E402,F401,F403
from biotoolkit.lab2_ops import *                       # noqa: E402,F401,F403
from biotoolkit.lab3_pdp_brute import *                 # noqa: E402,F401,F403
from biotoolkit.lab3_pdp_brute import brute_force_pdp_stats  # noqa: E402
from biotoolkit.lab4_pdp_bb import *                    # noqa: E402,F401,F403
from biotoolkit.lab5_motif_score import (               # noqa: E402
    profile, consensus, score, info_content, consensus_score,
    greedy_motif_search, brute_force_motif)
from biotoolkit.lab6_motif_search import (              # noqa: E402
    hamming, total_distance, brute_force_median, nearest_windows,
    median_string_bb)
from biotoolkit.lab7_rearrangements import (            # noqa: E402
    reverse, simple_reversal_sort, bfs_distances, pancake_sort)

SEQ = "ATGCGTTAGCGGCCATTGAATTCAAGCTTGGGGCCCGATATATTAGCGCGCGCGAATT"
FASTA = """>seq1 test
ATGCGTTAGCGGCCATTGAATTCAAGCTTGG
GGCCCGATATATTAGCGCGCGCGAATT
>seq2
TTTTAAAATATATATAGAATTCAAAA
"""
L0 = [2, 2, 3, 3, 4, 5, 6, 7, 8, 10]
A = [0, 1, 4, 10, 12, 17]
B = [0, 1, 8, 11, 13, 17]
DNA5 = ["AAAGACAATTACGTACTTACATAACATACACGTC",
        "GCACGAAACTTGTTGGCACGTACGTCCAGTGTGA",
        "TTAACCTACATAGGGTTAAGTAAGTGTGATGCAT",
        "CACGTCCGTTTTACTTGCTGTGTCCACCCCATCG",
        "CTGGCATTTACGTACGTTTATTACACTCAGAAAC"]
SMALL = ["GGCACGTCAATA", "CGGTTCAATGCC", "CTACTGCATGCT", "CTTGTGGTTCAT"]


class TestLab1(unittest.TestCase):
    def test_complement(self):
        self.assertEqual(complement("ATGCGTTAGC"), "TACGCAATCG")
        self.assertEqual(reverse_complement("ATGCGTTAGC"), "GCTAACGCAT")
        self.assertEqual(reverse_complement("GATTACAGG"), "CCTGTAATC")

    def test_gc(self):
        self.assertAlmostEqual(gc_content("ATGCGTTAGC"), 0.5, places=3)
        self.assertAlmostEqual(gc_content("GATTACAGG"), 0.444, places=3)
        self.assertEqual(gc_content(""), 0.0)

    def test_misc(self):
        self.assertEqual(hydrogen_bonds("GATTACA"), 16)
        self.assertEqual(storage_mb(3.1e9), 775.0)
        self.assertEqual([is_palindromic_site(s) for s in ("GAATTC", "GGCC", "GAATTG")],
                         [True, True, False])

    def test_sites(self):
        self.assertEqual(find_sites(SEQ, "GAATTC"), [18])
        self.assertEqual(find_sites(SEQ, "AAGCTT"), [24])
        self.assertEqual(find_sites(SEQ, "GGCC"), [11, 32])
        self.assertEqual(find_sites("AAAA", "AA"), [1, 2, 3])
        self.assertEqual(find_sites(SEQ.lower(), "gaattc"), [18])

    def test_window(self):
        self.assertEqual(most_gc_rich_window(SEQ, 20), (17, "GAATTCAAGCTTGGGGCCCG", 0.6))

    def test_fasta(self):
        r = parse_fasta(FASTA)
        self.assertEqual((len(r["seq1"]), len(r["seq2"])), (58, 26))
        self.assertAlmostEqual(gc_content(r["seq1"]), 0.517, places=3)
        self.assertAlmostEqual(gc_content(r["seq2"]), 0.077, places=3)
        self.assertEqual(parse_fasta(">a\nacgt\n")["a"], "ACGT")

    def test_edges(self):
        self.assertEqual(complement(""), "")
        self.assertEqual(complement("ANT"), "TNA")
        self.assertEqual(parse_fasta(""), {})


class TestLab2(unittest.TestCase):
    def test_translate(self):
        self.assertEqual(translate("AUGGCUUGGGGCUAA"), "MAWG")
        self.assertEqual(translate("AUGUUUGGCAAAUGA"), "MFGK")
        self.assertEqual(translate("GGAUGGCUUGGGGCUAA"), "MAWG")
        self.assertEqual(translate("GGGCCC"), "")
        self.assertEqual(translate("AUGGC"), "M")
        self.assertEqual(translate(""), "")

    def test_classify(self):
        o = "AUGGCUUGGGGCUAA"
        self.assertEqual(classify(o, "AUGGCCUGGGGCUAA"), "Silent")
        self.assertEqual(classify(o, "AUGGAUUGGGGCUAA"), "Missense")
        self.assertEqual(classify(o, "AUGGCUUGAGGCUAA"), "Nonsense")
        self.assertEqual(classify(o, "AUGAGCUUGGGGCUAA"), "Frameshift")

    def test_pcr(self):
        self.assertEqual(pcr_copies(30, 1.0), 1073741824.0)
        self.assertEqual(cycles_needed(1e6, 1.0), 20)
        self.assertEqual(cycles_needed(1e9, 0.9), 33)
        self.assertIsNone(cycles_needed(10, 0))

    def test_digest(self):
        f = lambda s: [len(x) for x in digest(s, "GAATTC", 1)]
        self.assertEqual(f("TTGAATTCAAGGGAATTCCCT"), [3, 10, 8])
        self.assertEqual(f("TTGAATTCAGGGGAATTCCCT"), [3, 10, 8])
        self.assertEqual(f("AAGAATTCTTGAATTCGG"), [3, 8, 7])
        self.assertEqual(digest("AAAA", "GAATTC", 1), ["AAAA"])
        self.assertEqual(digest("", "GAATTC", 1), [])

    def test_duplication(self):
        self.assertEqual(copy_sequential("A", 10)[1], 1024)
        c, r = copy_doubling("A", 10)
        self.assertEqual((len(c), r), (1024, 10))


class TestLab3(unittest.TestCase):
    def test_delta(self):
        self.assertEqual(sorted(delta_multiset([0, 2, 4, 7, 10]).elements()), L0)
        self.assertEqual(sorted(delta_multiset([0, 3, 5, 9]).elements()), [2, 3, 4, 5, 6, 9])

    def test_n_from_len(self):
        self.assertEqual(n_from_len(10), 5)
        self.assertIsNone(n_from_len(5))
        self.assertIsNone(n_from_len(0))

    def test_brute(self):
        sols, tested = brute_force_pdp_stats(L0)
        self.assertEqual(sols, [[0, 2, 4, 7, 10], [0, 3, 6, 8, 10]])
        self.assertEqual(tested, 35)
        self.assertEqual(brute_force_pdp([1, 2, 3]), [[0, 1, 3], [0, 2, 3]])
        self.assertEqual(brute_force_pdp([3, 5, 5, 8, 9, 14, 14, 17, 19, 22]),
                         [[0, 3, 8, 17, 22], [0, 5, 14, 19, 22]])

    def test_mirror_homometric(self):
        self.assertEqual(mirror([0, 3, 6, 8, 10]), [0, 2, 4, 7, 10])
        self.assertEqual(delta_multiset(A), delta_multiset(B))
        self.assertNotEqual(mirror(A), B)
        self.assertEqual(len(brute_force_pdp(list(delta_multiset(A).elements()))), 4)

    def test_edges(self):
        self.assertEqual(brute_force_pdp([]), [])
        self.assertEqual(brute_force_pdp([1, 2, 4, 5, 7]), [])
        self.assertEqual(brute_force_pdp([7]), [[0, 7]])
        self.assertEqual(mirror([]), [])


class TestLab4(unittest.TestCase):
    def test_distances(self):
        self.assertEqual(distances(5, [0, 2, 7, 10]), Counter({5: 2, 3: 1, 2: 1}))

    def test_place_running_example(self):
        sols, st = partial_digest(L0)
        self.assertEqual(sorted(sols), [[0, 2, 4, 7, 10], [0, 3, 6, 8, 10]])
        self.assertEqual((st["calls"], st["tested"]), (7, 10))

    def test_place_small(self):
        sols, st = partial_digest([1, 2, 3])
        self.assertEqual(sorted(sols), [[0, 1, 3], [0, 2, 3]])
        self.assertEqual((st["calls"], st["tested"]), (3, 2))

    def test_place_homometric(self):
        L = list(delta_multiset(A).elements())
        sols, st = partial_digest(L)
        self.assertEqual(len(sols), 4)
        self.assertEqual((st["calls"], st["tested"]), (17, 26))
        self.assertEqual(brute_force_pdp_stats(L)[1], 1001)

    def test_input_not_modified(self):
        L = list(L0)
        partial_digest(L)
        self.assertEqual(L, L0)

    def test_parity_with_brute_force(self):
        random.seed(42)
        for n in range(5, 9):
            X = sorted([0, 40] + random.sample(range(1, 40), n - 2))
            L = sorted(delta_multiset(X).elements())
            sols, _ = partial_digest(L)
            self.assertEqual(sorted(sols), sorted(brute_force_pdp(L)))
            self.assertIn(X, sols)

    def test_spdp(self):
        w, pairs, maps = spdp([2, 4, 5, 9, 10, 12], [2, 2, 5, 5])
        self.assertEqual(w, 14)
        self.assertEqual(pairs, [(2, 12), (4, 10), (5, 9)])
        self.assertEqual(sorted(maps), [[0, 2, 4, 9, 14], [0, 5, 10, 12, 14]])

    def test_edges(self):
        self.assertEqual(partial_digest([])[0], [])
        self.assertEqual(partial_digest([1, 2, 4, 5, 7])[0], [])
        self.assertEqual(spdp([], [])[2], [])
        self.assertEqual(spdp([1, 2, 3], [1])[2], [])


class TestLab5(unittest.TestCase):
    SITES = ["AGGTACTT", "CCATACGT", "ACGTTAGT", "ACGTCCAT", "CCGTACGG"]

    def test_warmup(self):
        self.assertEqual(consensus(self.SITES), "ACGTACGT")
        self.assertEqual(score(self.SITES), 30)

    def test_hand_exercise(self):
        s = ["ACGT", "ACCT", "TCGT", "ACGA"]
        self.assertEqual(consensus(s), "ACGT")
        self.assertEqual(score(s), 13)
        p = profile(s)
        self.assertEqual(p["A"], [3, 0, 0, 1])
        self.assertEqual(p["C"], [0, 4, 1, 0])
        self.assertEqual(p["G"], [0, 0, 3, 0])
        self.assertEqual(p["T"], [1, 0, 0, 3])

    def test_info_content(self):
        self.assertAlmostEqual(info_content([3, 1, 1, 0]), 0.629, places=3)
        self.assertAlmostEqual(info_content([5, 0, 0, 0]), 2.0, places=3)
        self.assertAlmostEqual(info_content([5, 5, 5, 5]), 0.0, places=3)
        self.assertEqual(info_content([0, 0, 0, 0]), 0.0)
        p = profile(self.SITES)
        bits = [round(info_content([p[b][i] for b in "ACGT"]), 2) for i in range(8)]
        self.assertEqual(bits, [1.03, 1.28, 1.28, 2.0, 0.63, 1.28, 0.63, 1.28])

    def test_consensus_score_1based(self):
        s = (11, 18, 4, 2, 10)
        self.assertEqual(consensus_score(DNA5, s, 8), 36)
        subs = [d[p - 1:p + 7] for d, p in zip(DNA5, s)]
        self.assertEqual(subs, ["ACGTACTT", "ACGTACGT", "ACCTACAT", "ACGTCCGT", "ACGTACGT"])
        with self.assertRaises(ValueError):
            consensus_score(DNA5, (0, 1, 1, 1, 1), 8)

    def test_greedy_vs_optimal(self):
        g = greedy_motif_search(SMALL, 4)
        self.assertEqual(g, ["TCAA", "TCAA", "TGCA", "TCAT"])
        self.assertEqual(score(g), 13)
        self.assertEqual(brute_force_motif(SMALL, 4), ((6, 4, 5, 8), 14))
        self.assertEqual(brute_force_motif(SMALL, 4, prune=False), ((6, 4, 5, 8), 14))

    def test_pruned_equals_exhaustive_random(self):
        random.seed(42)
        for _ in range(5):
            d = ["".join(random.choice("ACGT") for _ in range(9)) for _ in range(3)]
            self.assertEqual(brute_force_motif(d, 4), brute_force_motif(d, 4, prune=False))

    def test_planted_five(self):
        self.assertEqual(brute_force_motif(DNA5, 8), ((11, 18, 4, 2, 10), 36))
        self.assertEqual(score(greedy_motif_search(DNA5, 8)), 36)

    def test_edges(self):
        self.assertEqual(consensus([]), "")
        self.assertEqual(score([]), 0)
        self.assertEqual(greedy_motif_search(["ACG", "ACGTT"], 4), [])
        self.assertEqual(brute_force_motif(["ACG", "ACGTT"], 4), ((), 0))
        self.assertEqual(brute_force_motif([], 4), ((), 0))


class TestLab6(unittest.TestCase):
    D = ["ACGTTTGACCGA", "TTACGTAGGCAT", "GGACGTCTATTC", "CCATACGTAGGA"]

    def test_hamming(self):
        self.assertEqual(hamming("AAAAAA", "ACAAAC"), 2)
        self.assertEqual(hamming("ACGTAC", "AGGTCC"), 2)
        self.assertEqual(total_distance("AC", ["GGACTT", "TTCAGG"]), 1)

    def test_median(self):
        self.assertEqual(brute_force_median(self.D, 4), ("ACGT", 0))
        self.assertEqual(nearest_windows("ACGT", self.D), [1, 3, 3, 5])
        self.assertEqual(median_string_bb(self.D, 4), ("ACGT", 0, 33, 4))

    def test_equivalence_theorem(self):
        random.seed(42)
        for _ in range(3):
            d = ["".join(random.choice("ACGT") for _ in range(10)) for _ in range(3)]
            best = max(consensus_score(d, s, 4) for s in product(range(1, 8), repeat=3))
            _, td = brute_force_median(d, 4)
            self.assertEqual(best, 3 * 4 - td)

    def test_planted_motif(self):
        random.seed(42)
        motif = "ACGTGCAT"

        def mut(m):
            m = list(m)
            i = random.randrange(len(m))
            m[i] = random.choice([c for c in "ACGT" if c != m[i]])
            return "".join(m)
        dna = []
        for _ in range(10):
            s = [random.choice("ACGT") for _ in range(60)]
            p = random.randrange(0, 53)
            s[p:p + 8] = mut(motif)
            dna.append("".join(s))
        pat, td, vis, leaves = median_string_bb(dna, 8)
        self.assertLessEqual(td, 10)                 # planted distance is 10
        self.assertEqual(total_distance(pat, dna), td)
        self.assertLess(vis, (4 ** 9 - 1) // 3)

    def test_edges(self):
        self.assertEqual(median_string_bb(["ACG"], 4), ("", 0, 0, 0))
        self.assertEqual(brute_force_median([], 4), ("", 0))
        self.assertEqual(nearest_windows("ACGT", ["AC"]), [None])


class TestLab7(unittest.TestCase):
    def test_reverse(self):
        self.assertEqual(reverse((1, 2, 3, 4, 5, 6, 7, 8), 3, 5), (1, 2, 5, 4, 3, 6, 7, 8))
        self.assertEqual(reverse((1, 2, 3, 4, 5, 6), 2, 5), (1, 5, 4, 3, 2, 6))
        with self.assertRaises(ValueError):
            reverse((1, 2, 3), 0, 2)

    def test_simple_sort(self):
        st = simple_reversal_sort((6, 1, 2, 3, 4, 5))
        self.assertEqual(len(st), 5)
        self.assertEqual(st[0], ((1, 2), (1, 6, 2, 3, 4, 5)))
        self.assertEqual(st[-1][1], (1, 2, 3, 4, 5, 6))
        self.assertEqual([m for m, _ in simple_reversal_sort((2, 3, 4, 5, 1))], [(1, 5), (2, 5)])

    def test_bfs(self):
        d = bfs_distances(6)
        self.assertEqual(len(d), 720)
        self.assertEqual(max(d.values()), 5)
        self.assertEqual(d[(6, 1, 2, 3, 4, 5)], 2)
        self.assertEqual(bfs_distances(5)[(2, 3, 4, 5, 1)], 2)
        self.assertEqual(sorted(Counter(bfs_distances(4).values()).items()),
                         [(0, 1), (1, 6), (2, 15), (3, 2)])
        self.assertEqual(sorted(Counter(bfs_distances(5).values()).items()),
                         [(0, 1), (1, 10), (2, 52), (3, 55), (4, 2)])

    def test_approximation_ratio(self):
        for n, ratio in ((3, 1.0), (4, 1.5), (5, 2.0)):
            d = bfs_distances(n)
            worst = max(len(simple_reversal_sort(p)) / v for p, v in d.items() if v > 0)
            self.assertEqual(worst, ratio)

    def test_pancake(self):
        self.assertEqual(pancake_sort((3, 1, 4, 2)), [3, 4, 2, 3])
        self.assertEqual([max(bfs_distances(n, prefix_only=True).values()) for n in range(1, 8)],
                         [0, 1, 3, 4, 5, 7, 8])

    def test_edges(self):
        self.assertEqual(simple_reversal_sort((1,)), [])
        self.assertEqual(pancake_sort((1,)), [])
        self.assertEqual(simple_reversal_sort(()), [])
        self.assertEqual(bfs_distances(1), {(1,): 0})
        with self.assertRaises(ValueError):
            simple_reversal_sort((1, 3))


if __name__ == "__main__":
    unittest.main()
