import unittest
from concurrent.futures import ThreadPoolExecutor

import bitfront as bf


class PairwiseTests(unittest.TestCase):
    def test_modes_and_inclusive_cutoffs(self):
        for mode, target, span in [
            ("global", "ACGATAC", (0, 7)),
            ("prefix", "ACGATACGG", (0, 7)),
            ("suffix", "TTACGATAC", (2, 9)),
            ("infix", "TTACGATACGG", (2, 9)),
        ]:
            with self.subTest(mode=mode):
                q = b"ACGTAC"
                hit = bf.align(q, target, mode=mode, max_distance=1)
                self.assertEqual((hit.query, hit.target, hit.score), ((0, 6), span, 1))
                self.assertEqual((hit.edits, hit.cigar), (1, "3=1D3="))
                placement = bf.locate(q, target, mode=mode)
                self.assertEqual((placement.query, placement.target, placement.score), ((0, 6), span, 1))
                self.assertEqual(bf.distance(q, target, mode=mode, max_distance=1), 1)
                for op in (bf.distance, bf.locate, bf.align):
                    self.assertIsNone(op(q, target, mode=mode, max_distance=0))
                with self.assertRaises(AttributeError):
                    hit.score = 2

    def test_literal_bytes_and_empty_inputs(self):
        self.assertEqual(bf.distance(b"\xff\0", b"\xff"), 1)
        self.assertEqual(bf.distance("a", b"A"), 1)
        self.assertEqual(bf.align("", "AA").cigar, "2D")
        self.assertEqual(bf.align("AA", "").cigar, "2I")
        self.assertEqual(bf.align("", "").cigar, "")
        self.assertEqual(bf.locate("", "AC").target, (0, 2))
        self.assertEqual(bf.distance("", "AC", mode="infix"), 0)

    def test_parallel_batches_preserve_order_and_misses(self):
        targets = ["TTACGATACGG", b"ACGTAC", "", b"A"] * 64
        scores = bf.distance_many("ACGTAC", iter(targets), mode="infix", max_distance=1)
        self.assertEqual(scores, [1, 0, None, None] * 64)
        hits = bf.align_many(b"ACGTAC", (t for t in targets), mode="infix", max_distance=1)
        self.assertEqual([h and h.cigar for h in hits], ["3=1D3=", "6=", None, None] * 64)
        self.assertEqual(bf.distance_many("T", []), [])
        self.assertEqual(bf.align_many(b"", []), [])

    def test_rejects_ambiguous_coordinates_and_bad_batches(self):
        with self.assertRaises(ValueError):
            bf.align("Aé", "A")
        with self.assertRaises(TypeError):
            bf.distance(bytearray(b"A"), "A")
        with self.assertRaises(ValueError):
            bf.locate("A", "A", mode="local")
        with self.assertRaises(OverflowError):
            bf.distance("A", "A", max_distance=-1)
        for op in (bf.align_many, bf.distance_many):
            with self.assertRaises(TypeError):
                op("A", "AT")
            with self.assertRaises(ValueError):
                op("A", ["A", "Ω"])
            with self.assertRaises(ValueError):
                op("A", [], mode="unknown")


class AlignerTests(unittest.TestCase):
    def test_affine_reuse_cutoffs_and_free_ends(self):
        aligner = bf.AffineAligner(mismatch=2, gap_open=3, gap_extend=1)
        q, t = "ACGTAC", "TTACGATACGG"
        saved = aligner.align(q, t, mode="infix", max_score=4)
        self.assertEqual(aligner.score(q, t, mode="infix"), 4)
        self.assertEqual(aligner.locate(q, t, mode="infix", max_score=4).target, (2, 9))
        for op in (aligner.score, aligner.locate, aligner.align):
            self.assertIsNone(op(q, t, mode="infix", max_score=3))
        overlap = aligner.align("GATTACA", b"TTAGCAGGG", free_ends=(2, 0, 0, 3))
        self.assertEqual((overlap.score, overlap.query, overlap.target), (4, (2, 7), (0, 6)))
        self.assertEqual((saved.score, saved.edits, saved.cigar), (4, 1, "3=1D3="))

    def test_two_piece_pricing_for_short_and_long_gaps(self):
        affine = bf.AffineAligner(2, 3, 2, second_gap=(7, 1))
        self.assertEqual(affine.score("ACGTAC", "ACGATAC"), 5)
        self.assertEqual(affine.align("ACGTAC", "ACGAAAAAATAC").score, 13)
        local = bf.LocalAligner(2, 6, 4, 2, second_gap=(24, 1))
        q = "A" * 64 + "C" * 64 + "G" * 64
        t = q[:64] + "T" + q[64:128] + "T" * 32 + q[128:]
        self.assertEqual(local.align(q, t, min_score=322).cigar, "64=1D64=32D64=")
        self.assertEqual(local.score(q, t), 322)
        self.assertIsNone(local.locate(q, t, min_score=323))

    def test_local_ranges_and_similarity_threshold(self):
        q, t = "xxABCDEFy", b"zABC!DEFww"
        self.assertEqual(bf.local_score(q, t), 10)
        self.assertEqual(bf.local_locate(q, t).target, (1, 8))
        hit = bf.local_align(q, t, min_score=10)
        self.assertEqual((hit.query, hit.target, hit.cigar), ((2, 8), (1, 8), "3=1D3="))
        for op in (bf.local_score, bf.local_locate, bf.local_align):
            self.assertIsNone(op(q, t, min_score=11))
        self.assertEqual(bf.local_align("AC", "TT").query, (0, 0))
        local = bf.LocalAligner(reward=2, mismatch=6, gap_open=5, gap_extend=3)
        q, t = "xABCDEFGHIJKLy", b"zABCDEF!GHIJKLw"
        self.assertEqual(local.locate(q, t).query, (1, 13))
        self.assertEqual(local.align(q, t).score, 16)
        self.assertIsNone(local.score(q, t, min_score=17))

    def test_invalid_penalties_free_ends_and_overflow(self):
        with self.assertRaises(ValueError):
            bf.AffineAligner(0, 1, 1)
        with self.assertRaises(ValueError):
            bf.LocalAligner(reward=0)
        with self.assertRaises(ValueError):
            bf.LocalAligner(second_gap=(3, 0))
        a = bf.AffineAligner(2, 3, 1)
        with self.assertRaises(ValueError):
            a.score("A", "A", mode="suffix", free_ends=(0, 0, 0, 0))
        with self.assertRaises(ValueError):
            a.align("A", "A", free_ends=(2, 0, 0, 0))
        with self.assertRaises(OverflowError):
            bf.LocalAligner(reward=1 << 63).score("AA", "AA")

    def test_shared_workspace_across_python_threads(self):
        a = bf.AffineAligner(2, 3, 1)
        inputs = ["ACGTAC", "ACGATAC", "ACCTAC", ""] * 32
        with ThreadPoolExecutor(max_workers=4) as workers:
            scores = list(workers.map(lambda target: a.score("ACGTAC", target), inputs))
        self.assertEqual(scores, [0, 4, 2, 9] * 32)
