import unittest
from pathlib import Path

import bitfront as bf

CASES = Path(__file__).resolve().parents[2] / "cli/tests/conformance.tsv"


class ConformanceTests(unittest.TestCase):
    def test_shared_contract(self):
        for line in CASES.read_text(encoding="ascii").splitlines():
            if line.startswith("#"):
                continue
            model, mode, q, t, bound, expected = line.split("\t")
            k = int(bound)
            with self.subTest(case=line):
                if model == "search":
                    if expected == "error":
                        with self.assertRaises(ValueError):
                            bf.Searcher([q], k, mode=mode)
                        continue
                    hits = bf.Searcher([q], k, mode=mode).search(t)
                    self.assertEqual(",".join(f"{h.strand}{h.end}:{h.score}" for h in hits), expected)
                    self.assertEqual(len({(h.strand, h.start, h.end, h.cigar) for h in hits}), len(hits))
                elif model == "batch":
                    targets = [bytes.fromhex(s) for s in t.split(",")]
                    scores = [None if s == "miss" else int(s) for s in expected.split(",")]
                    self.assertEqual(bf.distance_many(bytes.fromhex(q), targets, max_distance=k), scores)
                    hits = bf.align_many(bytes.fromhex(q), targets, max_distance=k)
                    self.assertEqual([h and h.score for h in hits], scores)
                elif model == "invalid":
                    with self.assertRaises(ValueError):
                        bf.AffineAligner(4, 1, 0)
                else:
                    hit = self.pair(model, mode, q, t, k)
                    if expected == "miss":
                        self.assertIsNone(hit)
                    else:
                        self.assertEqual(":".join(map(str, (hit.score, *hit.query, *hit.target, hit.cigar))), expected)

    @staticmethod
    def pair(model, mode, q, t, k):
        if model == "unit":
            if mode == "local":
                return bf.local_align(q, t, min_score=k)
            return bf.align(q, t, mode=mode, max_distance=k)
        second = (4, 1) if model == "two" else None
        if mode == "local":
            return bf.LocalAligner(2, 4, 1, 3, second_gap=second).align(q, t, min_score=k)
        aligner = bf.AffineAligner(4, 1, 3, second_gap=second)
        if mode == "free":
            return aligner.align(q, t, free_ends=(2, 0, 0, 2), max_score=k)
        return aligner.align(q, t, mode=mode, max_score=k)
