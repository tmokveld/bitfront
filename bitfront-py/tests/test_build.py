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

    @unittest.skipUnless("BITFRONT_EXPECT" in os.environ, "set by CI to baseline or v3")
    def test_expected_build_is_used(self):
        fast = sys.modules.get("bitfront._v3._native")
        self.assertEqual("v3" if fast else "baseline", os.environ["BITFRONT_EXPECT"])
        self.assertFalse(sys.modules["bitfront._native"]._AVX2)
        if fast:
            self.assertTrue(fast._AVX2)


if __name__ == "__main__":
    unittest.main()
