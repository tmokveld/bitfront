import os
import sys
import unittest

import bitfront


class BuildTests(unittest.TestCase):
    def test_public_names_come_from_one_build(self):
        fast = sys.modules.get("bitfront._v3._native")
        used = fast or sys.modules["bitfront._native"]
        for name in bitfront.__all__:
            self.assertIs(getattr(bitfront, name), getattr(used, name), name)
        self.assertIsInstance(bitfront.align("ACGT", "ACT"), bitfront.Alignment)

    def test_graph_alignment_in_selected_build(self):
        # Cover both packed widths and carry the cheaper second gap
        # across a strip boundary, including on the baseline wheel.
        a = bitfront.GraphAligner(6, 0, 3, second_gap=(4, 1))
        for n in (119, 120):
            g = bitfront.PoaGraph(b"A" * n)
            q = b"A" * 63 + b"X" * 8 + b"A" * (n - 63)
            with self.subTest(length=len(q)):
                self.assertEqual(a.score(q, g), 12)
                self.assertIsNone(a.align(q, g, max_score=11))
                hit = a.align(q, g, max_score=12)
                self.assertIsInstance(hit, bitfront.GraphAlignment)
                self.assertEqual((hit.score, hit.cigar), (12, f"63=8I{n - 63}="))
                self.assertEqual(hit.walk, list(range(1, n + 1)))

    @unittest.skipUnless("BITFRONT_EXPECT" in os.environ, "set by CI to baseline or v3")
    def test_expected_build_is_used(self):
        fast = sys.modules.get("bitfront._v3._native")
        self.assertEqual("v3" if fast else "baseline", os.environ["BITFRONT_EXPECT"])
        self.assertFalse(sys.modules["bitfront._native"]._AVX2)
        if fast:
            self.assertTrue(fast._AVX2)


if __name__ == "__main__":
    unittest.main()
