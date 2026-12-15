import unittest

import bitfront


class SearcherTests(unittest.TestCase):
    def test_panel_outlives_patterns_and_hits_outlive_panel(self):
        panel = bitfront.Searcher(p.encode() for p in ("aac", "AT", "AAC"))
        self.assertTrue(panel.contains("gtt"))
        hits = panel.search_many(iter(("gttAAC", b"", "at", b"AAN")))
        del panel

        # Duplicates retain their indices; a palindrome has no second strand.
        self.assertEqual(
            [(h.text_index, h.pattern_index, h.strand, h.start, h.end) for h in hits],
            [
                (0, 0, "+", 3, 6),
                (0, 0, "-", 0, 3),
                (0, 2, "+", 3, 6),
                (0, 2, "-", 0, 3),
                (2, 1, "+", 0, 2),
            ],
        )
        reverse = hits[1]
        self.assertIsInstance(reverse, bitfront.Hit)
        self.assertEqual((reverse.pattern, reverse.score, reverse.cigar), ((0, 3), 0, "3="))
        with self.assertRaises(AttributeError):
            reverse.score = 42

    def test_misses_and_record_boundaries(self):
        panel = bitfront.Searcher(["AAC"])
        self.assertEqual(panel.search_many([]), [])
        self.assertEqual(panel.search_many(["AA", b"C"]), [])
        self.assertEqual(panel.search(""), [])
        self.assertFalse(panel.contains(b"AAN"))
        self.assertTrue(bitfront.Searcher(["AAC"], max_n_frac=1 / 3).contains("aan"))

    def test_alphabet_and_strand_selection(self):
        self.assertTrue(bitfront.Searcher(["AAC"]).contains("arc"))
        dna = bitfront.Searcher([b"AAC"], alphabet="dna")
        self.assertFalse(dna.contains("arc"))
        self.assertTrue(dna.contains("gtt"))
        self.assertFalse(bitfront.Searcher(["AAC"], reverse_complement=False).contains("gtt"))
        literal = bitfront.Searcher([b"a\x00\xff"], alphabet="literal")
        self.assertTrue(literal.contains(b"a\x00\xff"))
        self.assertFalse(literal.contains(b"A\x00\xff"))
        folded = bitfront.Searcher(["aac"], alphabet="literal", ignore_case=True)
        self.assertTrue(folded.contains("AAC"))
        self.assertFalse(folded.contains("GTT"))

    def test_selection_modes_on_overlapping_hits(self):
        for mode, ends in [("minima", [5]), ("best", [3]), ("all", [3, 4, 5])]:
            with self.subTest(mode=mode):
                panel = bitfront.Searcher(["AAA"], mode=mode)
                self.assertEqual([h.end for h in panel.search("AAAAA")], ends)

    def test_distinct_paths_at_the_same_end(self):
        panel = bitfront.Searcher(["GATTC"], 1, alphabet="literal", mode="alignments")
        self.assertCountEqual(
            [(h.start, h.end, h.score, h.cigar) for h in panel.search(b"GATC")],
            [(0, 4, 1, "3=1I1="), (0, 4, 1, "2=1I2=")],
        )

    def test_invalid_panel_or_settings(self):
        for patterns, options in [
            ([], {}),
            ([""], {}),
            (["AA", "T"], {"max_distance": 1}),
            (["AA"], {"max_distance": -1}),
            (["AA"], {"alphabet": "rna"}),
            (["AA"], {"mode": "first"}),
            (["AA"], {"max_n_frac": float("nan")}),
            (["AA"], {"max_n_frac": 1 + 1e-12}),
            (["AN"], {"alphabet": "dna"}),
            (["?"], {"alphabet": "literal", "reverse_complement": True}),
        ]:
            with self.subTest(patterns=patterns, options=options), self.assertRaises(ValueError):
                bitfront.Searcher(patterns, **options)
        with self.assertRaises(OverflowError):
            bitfront.Searcher(["AA"], 1 << 100)

    def test_rejects_bare_sequences_and_invalid_items(self):
        panel = bitfront.Searcher(["AC"])
        for invalid in ("AC", b"AC", ["AC", 42]):
            with self.subTest(invalid=invalid):
                with self.assertRaises(TypeError):
                    bitfront.Searcher(invalid)
                with self.assertRaises(TypeError):
                    panel.search_many(invalid)
        with self.assertRaises(TypeError):
            panel.contains(["AC"])
        with self.assertRaises(ValueError):
            panel.search("Aé")
