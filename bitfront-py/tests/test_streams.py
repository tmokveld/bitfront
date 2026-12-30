import gc
import inspect
import itertools
import os
import subprocess
import sys
import traceback
import unittest
import weakref
from functools import partial

import bitfront as bf


class PairStreamTests(unittest.TestCase):
    def test_order_misses_and_mixed_inputs_across_batches(self):
        pairs = [(b"\xff\0", b"\xff"), ("AC", b"AC"), ("TTT", ""), ("", "")] * 33
        expected = [1, 0, None, 0] * 33
        scores = bf.distance_iter((iter(pair) for pair in pairs), max_distance=1, batch_size=31)
        self.assertEqual(list(scores), expected)
        paths = bf.align_iter((list(pair) for pair in pairs), max_distance=1, batch_size=31)
        self.assertEqual([h and h.score for h in paths], expected)
        self.assertEqual(list(bf.distance_iter(["", "AC"], reference=b"")), [0, 2])
        self.assertEqual(list(bf.local_score_iter([("", ""), ("A", "T")])), [0, 0])

    def test_shared_reference_is_always_the_target(self):
        affine = bf.AffineAligner(4, 1, 3, second_gap=(4, 1))
        local = bf.LocalAligner(2, 4, 1, 3, second_gap=(4, 1))
        target = b"ABCD!!!WXYZ"
        for scores, paths, options, expected in [
            (bf.distance_iter, bf.align_iter, {"mode": "infix", "max_distance": 3}, [3, None, 0]),
            (affine.score_iter, affine.align_iter, {"mode": "infix", "max_score": 7}, [7, None, 0]),
            (bf.local_score_iter, bf.local_align_iter, {"min_score": 10}, [10, None, 22]),
            (local.score_iter, local.align_iter, {"min_score": 9}, [9, None, 22]),
        ]:
            with self.subTest(options=options):
                queries = ["ABCDWXYZ", b"12345678", target]
                options.update(reference=target, batch_size=2)
                self.assertEqual(list(scores(iter(queries), **options)), expected)
                hits = list(paths(iter(queries), **options))
                self.assertEqual([h and h.score for h in hits], expected)
                self.assertEqual(hits[0].cigar, "4=3D4=")
                self.assertEqual(hits[0].stats.deletion_runs, 1)

    def test_validation_before_pulling(self):
        panel = bf.Searcher(["A"])
        affine = bf.AffineAligner(2, 3, 1)
        local = bf.LocalAligner()
        for op in (bf.distance_iter, bf.align_iter, bf.local_score_iter, bf.local_align_iter,
                   affine.score_iter, affine.align_iter, local.score_iter, local.align_iter,
                   panel.search_iter):
            with self.subTest(op=op):
                parameters = inspect.signature(op).parameters
                self.assertEqual(parameters["batch_size"].default, 1024)
                self.assertEqual(parameters["batch_bytes"].default, 1048576)
                self.assertEqual(list(op(iter(()))), [])
                for value in ("AC", b"AC", 3):
                    with self.assertRaises(TypeError):
                        op(value)
                for options in [{"batch_size": 0}, {"batch_size": -1},
                                {"batch_bytes": 0}, {"batch_bytes": -1}]:
                    with self.assertRaises(ValueError):
                        op([], **options)
        with self.assertRaises(ValueError):
            bf.align_iter([], mode="local")
        with self.assertRaises(ValueError):
            affine.align_iter([], mode="global", free_ends=(0, 0, 0, 0))
        with self.assertRaises(ValueError):
            bf.distance_iter([], reference="é")
        with self.assertRaises(TypeError):
            local.score_iter([], reference=bytearray(b"AC"))
        with self.assertRaises(OverflowError):
            bf.local_score_iter([], min_score=-1)

    def test_global_item_indices_and_valid_prefix_on_bad_pairs(self):
        for bad, error in [
            ((), TypeError), ("AC", TypeError), (b"AA", TypeError), (42, TypeError),
            (("A",), TypeError), (["A", "B", "C"], TypeError),
            (("A", bytearray(b"A")), TypeError), (("é", "A"), ValueError),
        ]:
            with self.subTest(bad=bad):
                inputs = iter([("A", "A")] * 3 + [bad, ("C", "T")])
                results = bf.distance_iter(inputs, batch_size=2)
                self.assertEqual(list(itertools.islice(results, 3)), [0, 0, 0])
                with self.assertRaisesRegex(error, "item 3"):
                    next(results)
                self.assertEqual(list(results), [])
                self.assertEqual(next(inputs), ("C", "T"))
        paths = bf.local_align_iter([b"AC", "AC", 42], reference="AC")
        self.assertEqual([next(paths).score, next(paths).score], [4, 4])
        with self.assertRaisesRegex(TypeError, "item 2"):
            next(paths)

    def test_noniterable_pair_cannot_end_the_outer_stream(self):
        lookups = []

        class Meta(type):
            def __getattribute__(cls, name):
                if name in ("__iter__", "__mro__", "__dict__"):
                    lookups.append(name)
                return super().__getattribute__(name)

            def __getattr__(cls, _name):
                raise StopIteration("unexpected attribute lookup")

        class NonIterable(metaclass=Meta):
            pass

        class Disabled:
            __iter__ = None

        for bad in (object(), NonIterable(), Disabled()):
            for size in (1, 2, 4):
                with self.subTest(bad=bad, size=size):
                    pairs = iter([("A", "A"), bad, ("B", "B")])
                    stream = bf.distance_iter(pairs, batch_size=size)
                    self.assertEqual(next(stream), 0)
                    with self.assertRaisesRegex(TypeError, "item 1"):
                        next(stream)
                    self.assertEqual(list(stream), [])
                    self.assertEqual(next(pairs), ("B", "B"))
        self.assertEqual(lookups, [])

    def test_pair_iterator_setup_errors_follow_the_valid_prefix(self):
        class DecoderError(TypeError):
            pass

        class BrokenPair:
            def __init__(self, problem):
                self.problem = problem

            def __iter__(self):
                raise self.problem

        for prefix in [[], [("A", "A")]]:
            for error in [DecoderError("decoder failed"), TypeError("decoder"), StopIteration("not a pair")]:
                with self.subTest(prefix=prefix, error=error):
                    source = iter([*prefix, BrokenPair(error), ("C", "T")])
                    stream = bf.distance_iter(source, batch_size=3)
                    for _ in prefix:
                        self.assertEqual(next(stream), 0)
                    try:
                        next(stream)
                    except TypeError as raised:
                        if isinstance(error, StopIteration):
                            self.assertIn(f"item {len(prefix)}", str(raised))
                            self.assertIs(raised.__cause__, error)
                        else:
                            self.assertIs(raised, error)
                            self.assertIn("__iter__", [f.name for f in traceback.extract_tb(raised.__traceback__)])
                    else:
                        self.fail("lost nested iteration error")
                    self.assertEqual(list(stream), [])
                    self.assertEqual(next(source), ("C", "T"))

    def test_traceback_free_pair_iterator_errors_keep_identity(self):
        class DecoderError(TypeError):
            pass

        class ClearingPair:
            def __init__(self, error):
                self.error = error

            def __iter__(self):
                try:
                    raise self.error
                except TypeError as error:
                    error.__traceback__ = None
                    raise

        def native_pair(error):
            closed = (x for x in ())
            closed.close()

            class Base:
                __iter__ = staticmethod(partial(closed.throw, error))

            class Pair(Base):
                pass

            return Pair()

        for make_pair in (ClearingPair, native_pair):
            for kind in (TypeError, DecoderError):
                for prefix in [[], [("A", "A")]]:
                    with self.subTest(pair=make_pair, kind=kind, prefix=prefix):
                        error = kind("decoder failed")
                        source = iter([*prefix, make_pair(error), ("C", "T")])
                        stream = bf.distance_iter(source, batch_size=3)
                        for _ in prefix:
                            self.assertEqual(next(stream), 0)
                        with self.assertRaises(kind) as raised:
                            next(stream)
                        self.assertIs(raised.exception, error)
                        self.assertEqual(error.args, ("decoder failed",))
                        self.assertEqual(list(stream), [])
                        self.assertEqual(next(source), ("C", "T"))

    def test_tuple_subclass_controls_pair_order(self):
        class ReversedPair(tuple):
            def __iter__(self):
                return reversed(self)

        pairs = [ReversedPair(("TA", "A")), ("TA", "A")]
        self.assertEqual(list(bf.distance_iter(pairs, mode="infix")), [0, 1])
        first = next(bf.align_iter(pairs, mode="infix"))
        self.assertEqual((first.query, first.target, first.cigar), ((0, 1), (1, 2), "1="))

    def test_engine_errors_follow_results_in_input_order(self):
        affine = bf.AffineAligner(2, 3, 1)
        for op in (affine.align_iter, affine.score_iter):
            items = op(["TTAC", "", "TTAC"], reference="AC", free_ends=(2, 0, 0, 0))
            first = next(items)
            self.assertEqual(first.score if isinstance(first, bf.Alignment) else first, 0)
            with self.assertRaisesRegex(ValueError, "item 1"):
                next(items)
            self.assertEqual(list(items), [])
        reward = sys.maxsize + 1  # Fits usize once, but not twice.
        local = bf.LocalAligner(reward=reward)
        scores = local.score_iter([("A", "A"), ("AA", "AA")])
        self.assertEqual(next(scores), reward)
        with self.assertRaisesRegex(OverflowError, "item 1"):
            next(scores)


class SearchStreamTests(unittest.TestCase):
    def test_flat_hits_keep_indices_across_empty_batches_and_duplicate_lanes(self):
        texts = ["", b"", "gttAAC", b"AAC", "", "", b"at", "gttAAC"]
        for mode in ("minima", "best", "all", "alignments"):
            with self.subTest(mode=mode):
                panel = bf.Searcher(["AAC", b"AT", "AAC"], mode=mode)
                expected = panel.search_many(texts)
                actual = panel.search_iter(iter(texts), batch_size=2)
                del panel

                def key(h):
                    return h.text_index, h.pattern_index, h.strand, h.start, h.end, h.score, h.cigar

                self.assertEqual(list(map(key, actual)), list(map(key, expected)))

    @unittest.skipUnless(
        sys.platform == "linux" and os.access("/proc/self/statm", os.R_OK),
        "requires Linux address-space limits and readable /proc/self/statm",
    )
    def test_native_error_after_valid_hits_is_independent_of_batch_size(self):
        # Force a real traceback allocation failure, without limiting the test runner.
        # An imperfect A*25000 hit needs a matrix larger than 2 GiB even on 32-bit.
        subprocess.run([sys.executable, "-c", """
import resource
import bitfront as bf

soft, hard = resource.getrlimit(resource.RLIMIT_AS)
# Limit new mappings. A translated interpreter can already exceed 512 MiB.
with open("/proc/self/statm") as status:
    mapped = int(status.read().split()[0]) * resource.getpagesize()
limit = mapped + (512 << 20)
if soft != resource.RLIM_INFINITY:
    limit = min(limit, soft)
resource.setrlimit(resource.RLIMIT_AS, (limit, hard))
panel = bf.Searcher(["CC", "A" * 25000], 1, alphabet="literal", mode="alignments")
prefix = ["", "CC", "", "CCC"]
expected = [(h.text_index, h.pattern_index, h.end, h.cigar) for h in panel.search_many(prefix)]
assert expected
for size in (1, 3, 8):
    # The failing record also contains early CC hits, which must not escape.
    stream = panel.search_iter(prefix + ["CC" + "A" * 24999, "CC", None], batch_size=size)
    actual = []
    try:
        for h in stream:
            actual.append((h.text_index, h.pattern_index, h.end, h.cigar))
    except OverflowError as exc:
        assert "item 4" in str(exc), exc
    else:
        raise AssertionError("missing traceback error")
    assert actual == expected, (size, actual, expected)
    assert list(stream) == []
"""], env=dict(os.environ, RAYON_NUM_THREADS="1"), check=True)

    def test_all_hits_before_invalid_item(self):
        panel = bf.Searcher(["AAA"], mode="all")
        hits = panel.search_iter(["", b"", b"AAAAA", "Ω"], batch_size=2)
        prefix = [(h.text_index, h.end) for h in itertools.islice(hits, 3)]
        self.assertEqual(prefix, [(2, 3), (2, 4), (2, 5)])
        with self.assertRaisesRegex(ValueError, "item 3"):
            next(hits)
        self.assertEqual(list(hits), [])


class PullTests(unittest.TestCase):
    def test_no_prefetch_and_no_lookahead_on_infinite_input(self):
        pulled = []

        def pairs():
            for n in itertools.count():
                pulled.append(n)
                if n >= 6:  # Fail safely if a regression tries to collect the entire stream.
                    self.fail("read beyond two batches")
                yield "", ""  # Even a zero-byte batch must stop at batch_size.

        stream = bf.distance_iter(pairs(), batch_size=3)
        self.assertIs(iter(stream), stream)
        self.assertEqual(pulled, [])
        self.assertEqual(next(stream), 0)
        self.assertEqual(pulled, [0, 1, 2])
        self.assertEqual([next(stream), next(stream)], [0, 0])
        self.assertEqual(pulled, [0, 1, 2])
        self.assertEqual(next(stream), 0)
        self.assertEqual(pulled, [0, 1, 2, 3, 4, 5])
        del stream
        self.assertEqual(len(pulled), 6)

    def test_bytes_stop_after_crossing_and_exclude_shared_reference(self):
        pairs = iter([("A", "B"), ("AC", "AC"), ("T", "T")])
        paths = bf.align_iter(pairs, batch_bytes=3)
        self.assertEqual(next(paths).score, 1)
        self.assertEqual(next(pairs), ("T", "T"))
        self.assertEqual(next(paths).score, 0)
        queries = iter(["AC", "GT", "TT"])
        stream = bf.distance_iter(queries, reference="ACGT" * 10, batch_bytes=4, mode="infix")
        self.assertEqual(next(stream), 0)
        self.assertEqual(next(queries), "TT")
        self.assertEqual(next(stream), 0)
        records = iter([b"AAA", "AA"])
        hits = bf.Searcher(["AA"], mode="all").search_iter(records, batch_bytes=1)
        self.assertEqual(next(hits).end, 2)
        self.assertEqual(next(hits).end, 3)
        self.assertEqual(next(records), "AA")

    def test_original_source_exception_follows_all_prefix_results(self):
        problem = LookupError("source stopped")

        def source():
            yield "AA"
            yield b"CC"
            raise problem

        paths = bf.align_iter(source(), reference="AA", max_distance=0)
        self.assertEqual(next(paths).score, 0)
        self.assertIsNone(next(paths))
        try:
            next(paths)
        except LookupError as error:
            self.assertIs(error, problem)
            self.assertIn("source", [f.name for f in traceback.extract_tb(error.__traceback__)])
        else:
            self.fail("lost source exception")
        self.assertEqual(list(paths), [])

        hits = bf.Searcher(["A"], mode="all").search_iter(source())
        self.assertEqual([next(hits).end, next(hits).end], [1, 2])
        with self.assertRaises(LookupError) as raised:
            next(hits)
        self.assertIs(raised.exception, problem)
        self.assertEqual(list(hits), [])

    def test_dropping_partial_batch_releases_generator_and_retains_returned_path(self):
        closed = []

        def records():
            try:
                yield from itertools.repeat("ACGT", 8)
            finally:
                closed.append(True)

        for op in (lambda r: bf.align_iter(r, reference="ACGT", batch_size=4),
                   lambda r: bf.Searcher(["ACGT"]).search_iter(r, batch_size=4)):
            closed.clear()
            stream = op(records())
            hit = next(stream)
            self.assertEqual(closed, [])
            del stream
            self.assertEqual(closed, [True])
            self.assertEqual(hit.cigar, "4=")

    def test_cyclic_source_reference_and_pending_traceback_are_collectable(self):
        class Text(str):
            pass

        def cycle(fail):
            reference = Text("AC")

            def records():
                # Keep the stream reachable from both a suspended generator and
                # the traceback of a deferred failure.
                owner = stream
                yield "AC"
                if fail:
                    raise RuntimeError(owner)
                yield "AC"

            stream = bf.align_iter(records(), reference=reference, batch_size=2 if fail else 1)
            next(stream)
            return weakref.ref(reference)

        for fail in (False, True):
            ref = cycle(fail)
            gc.collect()
            self.assertIsNone(ref())
