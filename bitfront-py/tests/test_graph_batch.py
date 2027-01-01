import gc
import inspect
import itertools
import unittest
import weakref
from concurrent.futures import ThreadPoolExecutor

import bitfront as bf


def fields(hit):
    if hit is None:
        return None
    return (hit.score, hit.query, hit.start_cut, hit.end_cut, hit.walk, hit.runs, hit.cigar)


class GraphBatchTests(unittest.TestCase):
    def setUp(self):
        self.cost = bf.GraphAligner(2, 5, 1)
        self.local = bf.GraphLocalAligner()
        self.graph = bf.PoaGraph.from_reads(["AC", "AGC", "AC"], self.cost)
        self.dag = self.graph.snapshot()

    def test_all_modes_match_scalar_calls(self):
        queries = ["AC", b"AGC", b"\xff\0", "", "AC", "TG", "A", b"ACG", "AC"] * 3
        bounds = [None, 0, 2, 7, bf.Dag.SINK, 0, None, 2, 1] * 3
        for second in [None, (0, 3)]:
            a = bf.GraphAligner(2, 5, 1, second_gap=second)
            local = bf.GraphLocalAligner(2, 2, 5, 1, second_gap=second)
            for worker, options, limit in [
                (a, {}, "max_score"),
                (a, dict(mode="prefix"), "max_score"),
                (a, dict(mode="infix"), "max_score"),
                (a, dict(free_ends=(0, 0, 1, 2)), "max_score"),
                (local, {}, "min_score"),
            ]:
                for target in (self.graph, self.dag):
                    for batch_size in [1, 5, 40]:
                        with self.subTest(second=second, options=options, batch_size=batch_size):
                            cases = [{**options, **({limit: k} if k is not None else {})}
                                     for k in bounds]
                            expected = [fields(worker.align(q, target, **args))
                                        for q, args in zip(queries, cases, strict=True)]
                            scores = [worker.score(q, target, **args)
                                      for q, args in zip(queries, cases, strict=True)]
                            kw = dict(options, batch_size=batch_size, batch_bytes=22)
                            for op in (worker.align_iter, worker.align_many):
                                hits = op(iter(queries), target, bounds=iter(bounds), **kw)
                                self.assertEqual(list(map(fields, hits)), expected)
                            for op in (worker.score_iter, worker.score_many):
                                self.assertEqual(list(op(queries, target, bounds=bounds, **kw)), scores)
                            hits = worker.align_many(queries, target, **{limit: 1}, **kw)
                            self.assertIsInstance(hits, list)
                            self.assertEqual(list(map(fields, hits)), [
                                fields(worker.align(q, target, **{limit: 1}, **options))
                                for q in queries])
        self.assertEqual(self.graph.paths(), [[1, 2], [1, 3, 2], [1, 2]])

    def test_capture_before_iter_or_next_and_reenter_same_aligner(self):
        a = self.cost
        g = bf.PoaGraph("AC")

        class Reads:
            def __iter__(self):
                g.add(a, "AGC")
                return self.generate()

            def generate(self):
                yield "AGC"
                g.add(a, "ATC")
                yield "ATC"

        stream = a.score_iter(Reads(), g, max_score=0, batch_size=1)
        self.assertEqual(a.score("AGC", g), 0)
        g.add(a, "AAA")
        self.assertEqual(list(stream), [None, None])
        self.assertEqual(a.score_many(["AGC", "ATC"], g), [0, 0])
        local = self.local.align_iter(["GGGG"], g)
        g.add(a, "GGGG")
        self.assertLess(next(local).score, self.local.score("GGGG", g))
        self.assertEqual(len(g.paths()), 5)

    def test_early_validation_and_signatures(self):
        class Unread:
            def __iter__(self):
                raise AssertionError("input opened")

        for a in [self.cost, self.local]:
            for op in [a.score_iter, a.align_iter, a.score_many, a.align_many]:
                p = inspect.signature(op).parameters
                self.assertEqual(p["batch_size"].default, 1024)
                self.assertEqual(p["batch_bytes"].default, 1 << 20)
                for bad in ("A", b"A", 1):
                    with self.assertRaises(TypeError):
                        op(bad, self.dag)
                    with self.assertRaises(TypeError):
                        op([], self.dag, bounds=bad)
                with self.assertRaises(TypeError):
                    op(Unread(), object())
                for key in ["batch_size", "batch_bytes"]:
                    with self.assertRaises(ValueError):
                        op(Unread(), self.dag, **{key: 0})
                key = "max_score" if a is self.cost else "min_score"
                with self.assertRaises(ValueError):
                    op(Unread(), self.dag, bounds=[], **{key: 1})
                self.assertEqual(list(op([], self.dag, bounds=[])), [])
        for kw in [dict(mode="local"), dict(mode="prefix", free_ends=(1, 1, 1, 1))]:
            with self.assertRaises(ValueError):
                self.cost.score_iter(Unread(), self.dag, **kw)

    def test_indexed_errors_do_not_hide_valid_prefix(self):
        for size in [1, 2, 5]:
            for op in (self.cost.score_iter, self.cost.align_iter):
                for bad, error, options in [
                    (["AC", "AC", ""], ValueError, {"free_ends": (1, 0, 0, 1)}),
                    (["AC", "AC", 5], TypeError, {}),
                    (["AC", "AC", "é"], ValueError, {}),
                    (["AC", "AC", "AC"], ValueError, {"bounds": [0, None]}),
                    (["AC", "AC"], ValueError, {"bounds": itertools.repeat(0)}),
                    (["AC"] * 3, OverflowError, {"bounds": [0, 0, -1]}),
                    (["AC"] * 3, TypeError, {"bounds": [0, 0, 2.5]}),
                ]:
                    stream = op(bad, self.graph, **options, batch_size=size)
                    self.assertIsNotNone(next(stream))
                    self.assertIsNotNone(next(stream))
                    with self.assertRaisesRegex(error, "item 2"):
                        next(stream)
                    self.assertEqual(list(stream), [])
        with self.assertRaisesRegex(ValueError, "item 0"):
            self.local.score_many([], self.graph, bounds=[None])

    def test_original_exceptions_and_native_precedence(self):
        problem = RuntimeError("raised in generator")

        def broken(item):
            yield item
            yield item
            raise problem

        for queries, bounds in [(broken("AC"), None), (["AC"] * 3, broken(0)),
                                (["AC"] * 2, broken(0))]:
            stream = self.cost.score_iter(queries, self.dag, bounds=bounds)
            self.assertEqual([next(stream), next(stream)], [0, 0])
            with self.assertRaises(RuntimeError) as ctx:
                next(stream)
            self.assertIs(ctx.exception, problem)
            self.assertEqual(list(stream), [])

        def both():
            yield "AC"
            yield ""
            raise problem

        stream = self.cost.align_iter(both(), self.dag, free_ends=(1, 0, 0, 0))
        self.assertEqual(next(stream).score, 0)
        with self.assertRaisesRegex(ValueError, "item 1"):
            next(stream)

    def test_oversized_record_limited_pulls_reentry_and_gc(self):
        calls = []

        def records():
            for i, s in enumerate(["AGC", "", "A", "G", "AC"]):
                calls.append(i)
                with self.assertRaisesRegex(RuntimeError, "already running"):
                    next(stream)
                yield s

        it = records()
        ref = weakref.ref(it)
        stream = self.cost.score_iter(it, self.dag, batch_size=2, batch_bytes=2)
        del it
        self.assertEqual(calls, [])
        self.assertEqual(next(stream), 0)
        self.assertEqual(calls, [0])
        next(stream)
        self.assertEqual(calls, [0, 1, 2])
        del stream
        gc.collect()
        self.assertIsNone(ref())

        class Cyclic:
            def __iter__(self):
                return self

            def __next__(self):
                return None

        bounds = Cyclic()
        ref = weakref.ref(bounds)
        bounds.stream = self.cost.align_iter(["A"], self.graph, bounds=bounds)
        del bounds
        gc.collect()
        self.assertIsNone(ref())

    def test_one_input_pull_spans_multiple_delivery_windows(self):
        # Both batch limits are checked on input, even when placements
        # are computed much later. The last record crosses the byte target.
        seen = []
        queries = ["AC"] * 1024 + ["AGC", "AC", ""]
        bounds = [None, 0] * 513 + [None]

        def reads():
            for i, q in enumerate(queries):
                seen.append(i)
                yield q

        stream = self.cost.align_iter(reads(), self.dag, batch_size=4096,
                                      batch_bytes=2049, bounds=iter(bounds))
        self.assertEqual(seen, [])
        self.assertEqual(next(stream).walk, [1, 2])
        self.assertEqual(len(seen), 1025)
        for _ in range(1023):
            self.assertEqual(next(stream).score, 0)
        self.assertEqual(next(stream).walk, [1, 3, 2])
        self.assertEqual(len(seen), 1025)
        self.assertEqual(next(stream).score, 0)
        self.assertEqual(len(seen), len(queries))
        self.assertEqual(next(stream).cigar, "2D")
        self.assertEqual(list(stream), [])
        results = self.cost.align_many(queries, self.dag, batch_size=4096, bounds=bounds)
        self.assertEqual(len(results), len(queries))
        self.assertEqual(results[1024].walk, [1, 3, 2])

    def test_indices_and_precedence_after_a_delivery_window(self):
        def failing():
            yield from itertools.repeat("AC", 1025)
            yield ""
            raise RuntimeError("late input failure")

        stream = self.cost.align_iter(failing(), self.dag, batch_size=2048,
                                      free_ends=(1, 0, 0, 0))
        for _ in range(1025):
            self.assertEqual(next(stream).score, 0)
        with self.assertRaisesRegex(ValueError, "item 1025"):
            next(stream)
        self.assertEqual(list(stream), [])
        for n, message in [(1025, "item 1025: missing"), (1027, "item 1026: extra")]:
            stream = self.cost.align_iter(["AC"] * 1026, self.dag, batch_size=2048,
                                          bounds=itertools.repeat(None, n))
            for _ in range(min(1026, n)):
                self.assertEqual(next(stream).score, 0)
            with self.assertRaisesRegex(ValueError, message):
                next(stream)
            self.assertEqual(list(stream), [])

    def test_error_index_excludes_the_uncomputed_tail_of_the_batch(self):
        # Fail within the first group, on a boundary and inside a later group.
        # The input batch was already read when the first result was yielded.
        for bad in (1, 1024, 1025):
            reads = ["AC"] * 2051
            reads[bad] = ""
            stream = self.cost.align_iter(reads, self.dag, batch_size=4096,
                                          free_ends=(1, 0, 0, 0))
            for _ in range(bad):
                self.assertEqual(next(stream).score, 0)
            with self.assertRaisesRegex(ValueError, f"item {bad}:"):
                next(stream)
            self.assertEqual(list(stream), [])

    def test_unprocessed_sequence_owners_are_visible_to_gc(self):
        class Marker:
            pass

        for base in (str, bytes):
            class Read(base):
                pass

            def queries():
                yield from itertools.repeat("AC", 1024)
                q = Read("AC" if base is str else b"AC")
                q.marker = marker
                q.stream = stream
                yield q

            marker = Marker()
            ref = weakref.ref(marker)
            stream = self.cost.align_iter(queries(), self.dag, batch_size=1026)
            self.assertEqual(next(stream).score, 0)
            del marker
            self.assertIsNotNone(ref())
            del stream
            gc.collect()
            self.assertIsNone(ref())

    def test_exact_maximum_versus_unbounded(self):
        k = bf.Dag.SINK
        a = bf.GraphAligner(1, 0, k)
        g = bf.PoaGraph("")
        stream = a.score_iter(["A", "AA", "AA"], g, bounds=[None, k, None])
        self.assertEqual([next(stream), next(stream)], [k, None])
        with self.assertRaisesRegex(OverflowError, "item 2"):
            next(stream)
        self.assertEqual(a.align_many(["A"], g, max_score=k)[0].score, k)
        local = bf.GraphLocalAligner(k)
        stream = local.align_iter(["A", "AC"], self.graph, min_score=k)
        self.assertEqual(next(stream).score, k)
        with self.assertRaisesRegex(OverflowError, "item 1"):
            next(stream)

    def test_independent_concurrent_consumers(self):
        def run(target):
            return [h.cigar for h in self.cost.align_many(["AC", "AGC"] * 15, target)]
        with ThreadPoolExecutor(4) as pool:
            for answer in pool.map(run, [self.dag, self.graph] * 5):
                self.assertEqual(answer, ["2=", "3="] * 15)
