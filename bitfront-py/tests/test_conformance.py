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
                    panel = bf.Searcher([q], k, mode=mode)
                    streamed = list(panel.search_iter(iter(["", t]), batch_size=1))
                    self.assertTrue(all(h.text_index == 1 for h in streamed))
                    for hits in (panel.search(t), streamed):
                        self.assertEqual(",".join(f"{h.strand}{h.end}:{h.score}" for h in hits), expected)
                        paths = {(h.strand, h.start, h.end, h.cigar) for h in hits}
                        self.assertEqual(len(paths), len(hits))
                elif model == "batch":
                    targets = [bytes.fromhex(s) for s in t.split(",")]
                    scores = [None if s == "miss" else int(s) for s in expected.split(",")]
                    self.assertEqual(bf.distance_many(bytes.fromhex(q), targets, max_distance=k), scores)
                    hits = bf.align_many(bytes.fromhex(q), targets, max_distance=k)
                    self.assertEqual([h and h.score for h in hits], scores)
                    pairs = [(bytes.fromhex(q), target) for target in targets]
                    self.assertEqual(list(bf.distance_iter(iter(pairs), max_distance=k, batch_size=2)), scores)
                    paths = bf.align_iter(iter(pairs), max_distance=k, batch_size=2)
                    self.assertEqual([h and h.score for h in paths], scores)
                elif model == "invalid":
                    with self.assertRaises(ValueError):
                        bf.AffineAligner(4, 1, 0)
                else:
                    align, paths, scores, options = self.pair(model, mode, k)
                    score = None if expected == "miss" else int(expected.split(":")[0])
                    self.assertEqual(list(scores([(q, t)], **options)), [score])
                    self.assertEqual(list(scores([q], reference=t, **options)), [score])
                    paired, = paths([(q, t)], **options)
                    shared, = paths([q], reference=t, **options)
                    for hit in (align(q, t, **options), paired, shared):
                        if expected == "miss":
                            self.assertIsNone(hit)
                        else:
                            fields = hit.score, *hit.query, *hit.target, hit.cigar
                            self.assertEqual(":".join(map(str, fields)), expected)
                            edits = hit.edits
                            self.assertEqual(hit.stats.edits, edits)

    @staticmethod
    def pair(model, mode, k):
        if model == "unit":
            if mode == "local":
                return bf.local_align, bf.local_align_iter, bf.local_score_iter, {"min_score": k}
            return bf.align, bf.align_iter, bf.distance_iter, {"mode": mode, "max_distance": k}
        second = (4, 1) if model == "two" else None
        if mode == "local":
            aligner = bf.LocalAligner(2, 4, 1, 3, second_gap=second)
            options = {"min_score": k}
        else:
            aligner = bf.AffineAligner(4, 1, 3, second_gap=second)
            options = {"free_ends": (2, 0, 0, 2)} if mode == "free" else {"mode": mode}
            options["max_score"] = k
        return aligner.align, aligner.align_iter, aligner.score_iter, options
