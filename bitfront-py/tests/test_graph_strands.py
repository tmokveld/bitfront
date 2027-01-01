"""Strand selection against two ordinary graph calls and the wire formats."""

import gc
import io
import json
import os
import subprocess
import unittest
import weakref
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import bitfront as bf

FILES = Path(__file__).resolve().parents[2] / "tests" / "fixtures" / "graph"
CLI = os.environ.get("BITFRONT_CLI")
DNA = b"ACGTRYKMBVDHSWNacgtrykmbvdhswn"
TABLE = bytes.maketrans(DNA, b"TGCAYRMKVBHDSWNtgcayrmkvbhdswn")


def load(name):
    return bf.Dag.from_gfa((FILES / (name + ".gfa")).read_bytes())


def fields(hit, query):
    if hit is None:
        return None
    return (hit.strand, hit.score, hit.query, hit.oriented_query, hit.oriented_slice(query),
            hit.start_cut, hit.end_cut, hit.walk, hit.runs, hit.cigar)


def ordinary(worker, dag, q, options, limit, k, policy):
    opts = dict(options)
    if k is not None:
        opts[limit] = k
    candidates = []
    for sign, seq in [("+", q), ("-", q[::-1].translate(TABLE))]:
        if (sign == "+" and policy == "reverse") or (sign == "-" and policy == "forward"):
            continue
        if sign == "-" and "free_ends" in opts:
            a, b, c, d = opts["free_ends"]
            opts["free_ends"] = b, a, c, d
        hit = worker.align(seq, dag, **opts)
        if hit is not None:
            a, b = hit.query
            span = hit.query if sign == "+" else (len(q) - b, len(q) - a)
            candidates.append((sign, hit.score, span, hit.query, seq[a:b],
                               hit.start_cut, hit.end_cut, hit.walk, hit.runs, hit.cigar))
    choose = max if limit == "min_score" else min
    return choose(candidates, key=lambda h: h[1], default=None)


class GraphStrands(unittest.TestCase):
    def setUp(self):
        self.cost = bf.GraphAligner(2, 5, 1)
        self.local = bf.GraphLocalAligner()
        self.dag = load("ggac")

    def test_winners_and_replay(self):
        dag = load("branch")
        a = self.cost
        opts = {"mode": "infix", "max_score": 0}
        self.assertIsNone(a.score("GTCC", dag, **opts))
        self.assertIsInstance(a.score("GGAC", dag, **opts), int)
        forward = a.align("GGAC", dag, **opts)
        with self.assertRaisesRegex(bf.GraphFormatError, "invalid query range"):
            dag.gaf("truncated", "G", forward)
        self.assertIsNone(a.score("GTCC", dag, strand="forward", **opts))
        score = a.score("GTCC", dag, strand="both", **opts)
        self.assertIsInstance(score, bf.GraphScore)
        self.assertEqual((score.score, score.strand), (0, "-"))
        with self.assertRaises(AttributeError):
            score.score = 1
        lines = (FILES / "strands.fa").read_bytes().splitlines()
        queries = lines[1::2]
        hits = a.align_many(queries, dag, strand="both", **opts)
        out = io.BytesIO()
        for header, query, hit in zip(lines[::2], queries, hits, strict=True):
            name = header[1:].split()[0].decode("ascii")
            self.assertEqual(dag.write_gaf(out, name, query, hit), hit is not None)
        self.assertEqual(out.getvalue(), (FILES / "strands.gaf").read_bytes())
        r = a.align("ACT", dag, strand="reverse", **opts)
        self.assertEqual((r.strand, r.cigar, r.walk), ("-", "3=", hits[3].walk))
        self.assertNotEqual(r.walk, hits[2].walk)
        for bad in ("ACU", "AGT", "ACTA"):
            out = io.BytesIO()
            with self.assertRaises(bf.GraphFormatError):
                dag.write_gaf(out, "no", bad, r)
            self.assertEqual(out.getvalue(), b"")
        with self.assertRaises(bf.GraphFormatError):
            r.oriented_slice("A")

    def test_gaf_misses_validate_the_query_but_emit_nothing(self):
        out = io.BytesIO()
        self.assertIsNone(self.dag.gaf("q", b"U", None))
        self.assertFalse(self.dag.write_gaf(out, "q", b"U", None))
        with self.assertRaisesRegex(TypeError, "expected bytes"):
            self.dag.gaf("q", 1, None)
        with self.assertRaisesRegex(TypeError, "expected bytes"):
            self.dag.write_gaf(out, "q", 1, None)
        self.assertEqual(out.getvalue(), b"")

    def test_original_intervals_and_gaps(self):
        a, d = self.cost, self.dag
        h = self.local.align("TTTGTCCA", d, strand="both", min_score=8)
        self.assertEqual((h.score, h.strand, h.query, h.oriented_query), (8, "-", (3, 7), (1, 5)))
        self.assertEqual(h.oriented_slice(b"TTTGTCCA"), b"GGAC")
        self.assertIsNone(self.local.score("TTTGTCCA", d, min_score=9, strand="both"))
        self.assertIn("\t8\t3\t7\t-\t>ref\t", d.gaf("q", "TTTGTCCA", h))
        with self.assertRaises(bf.GraphFormatError):
            d.gaf("q", "UTTGTCCA", h)  # clipped byte
        for query, dag, ends, span, cigar in [
            ("GTCCAA", d, (0, 2, 0, 0), (0, 4), "4="),
            ("ACGT", load("acg"), (1, 0, 0, 0), (1, 4), "3="),
        ]:
            h = a.align(query, dag, free_ends=ends, max_score=0, strand="both")
            self.assertEqual((h.score, h.strand, h.query, h.cigar), (0, "-", span, cigar))
        for query, dag, cigar in [("GATCC", d, "3=1I1="), ("GTCC", load("ggatc"), "3=1D1=")]:
            h = a.align(query, dag, strand="both", max_score=6)
            self.assertEqual((h.score, h.strand, h.cigar), (6, "-", cigar))
            self.assertTrue(dag.gaf("q", query, h).endswith(f"\t4\t5\t255\tcg:Z:{cigar}\tNM:i:1\n"))
            self.assertIsNone(a.align(query, dag, strand="both", max_score=5))
        a = bf.GraphAligner(15, 0, 3, second_gap=(4, 1))
        hit = a.align("GTAAAAACC", d, strand="both")
        self.assertEqual((hit.strand, hit.score, hit.cigar), ("-", 9, "2=5I2="))

    def test_against_two_ordinary_calls(self):
        queries = [b"", b"ACGT", b"GTCC", b"GGA", b"N", b"TTTGTCCA",
                   b"gtcc", b"ACT", b"AGT", DNA, b"N" * 407 + b"AC", b"G" * 4]
        limits = [0, 1, None, 2, 11, 8, None, 3, 0, None, None, bf.Dag.SINK]
        graphs = [load("branch"), bf.PoaGraph.from_reads(["AC", "AGC", "AC"], self.cost)]
        for second in [None, (7, 1)]:
            a = bf.GraphAligner(3, 1, 3, second_gap=second)
            local = bf.GraphLocalAligner(4, 3, 1, 3, second_gap=second)
            for worker, options, limit in [
                (a, {}, "max_score"),
                (a, {"mode": "prefix"}, "max_score"),
                (a, {"mode": "infix"}, "max_score"),
                (a, {"free_ends": (1, 0, 0, 2)}, "max_score"),
                (local, {}, "min_score"),
            ]:
                reads = queries[1:] if "free_ends" in options else queries
                bounds = limits[-len(reads):]
                for dag in graphs:
                    for policy in ["forward", "reverse", "both"]:
                        kw = dict(options, strand=policy)
                        want = []
                        for q, k in zip(reads, bounds, strict=True):
                            expect = ordinary(worker, dag, q, options, limit, k, policy)
                            want.append(expect)
                            args = kw if k is None else {**kw, limit: k}
                            self.assertEqual(fields(worker.align(q, dag, **args), q), expect)
                            score = worker.score(q, dag, **args)
                            self.assertEqual(score and (score.strand, score.score), expect and expect[:2])
                        for method in [worker.score_iter, worker.score_many]:
                            got = method(iter(reads), dag, bounds=iter(bounds), batch_size=3, **kw)
                            self.assertEqual([s and (s.strand, s.score) for s in got],
                                             [h and h[:2] for h in want])
                        for method in [worker.align_iter, worker.align_many]:
                            got = method(iter(reads), dag, bounds=iter(bounds), batch_bytes=7, **kw)
                            self.assertEqual(list(map(fields, got, reads)), want)

    def test_alphabet_errors_and_empty_ranges(self):
        a = self.cost
        any_bytes = b"U\0\xfe"
        graph = bf.PoaGraph(any_bytes)
        self.assertEqual(a.score(any_bytes, graph), 0)
        self.assertEqual(a.score(any_bytes, graph, strand="forward").score, 0)
        for q in [any_bytes, b"ACU", b"ACu", b"AC\0", b"AC\xff"]:
            for strand in ["both", "reverse"]:
                for method in (a.score, a.align, self.local.score, self.local.align):
                    with self.assertRaisesRegex(ValueError, f"DNA byte .*offset {len(q)-1 if q != any_bytes else 0}"):
                        method(q, graph, strand=strand)
        h = a.align(DNA, self.dag, strand="reverse")
        self.assertEqual(h.oriented_slice(DNA), DNA[::-1].translate(TABLE))
        for q in ["R", "N", "a"]:
            self.assertIsNone(a.score(q, bf.PoaGraph("A"), strand="both", max_score=0))
        dag = bf.DagBuilder().build()
        h = a.align("", dag, strand="reverse")
        self.assertEqual((h.strand, h.query, h.walk, h.cigar), ("-", (0, 0), [], ""))
        self.assertIsNone(dag.gaf("q", "", h))
        for mode, sign, span in [("both", "+", (0, 0)), ("reverse", "-", (2, 2))]:
            h = self.local.align("NN", self.dag, strand=mode)
            self.assertEqual((h.score, h.strand, h.query), (0, sign, span))
            self.assertEqual(h.oriented_query, (0, 0))
            self.assertIsNone(self.dag.gaf("q", "NN", h))

    def test_indexed_failures_and_reuse(self):
        class Unread:
            def __iter__(self):
                raise AssertionError("opened before validation")

        def broken():
            yield "GTCC"
            yield "NN"
            yield "GAU"
            raise AssertionError("late error")

        for a in [self.cost, self.local]:
            for method in [a.score_iter, a.align_iter]:
                with self.assertRaisesRegex(ValueError, "strand"):
                    method(Unread(), self.dag, strand="auto")
                for size in [1, 2, 5]:
                    stream = method(broken(), self.dag, batch_size=size, strand="both")
                    self.assertEqual(next(stream).strand, "-")
                    self.assertEqual(next(stream).strand, "+")
                    with self.assertRaisesRegex(ValueError, "item 2: invalid DNA byte 0x55 at query offset 2"):
                        next(stream)
                    self.assertEqual(list(stream), [])
                with self.assertRaisesRegex(ValueError, "item 1: missing bound"):
                    list(method(["GTCC", "AG"], self.dag, bounds=[0], strand="both"))
            with self.assertRaisesRegex(ValueError, "strand"):
                a.score("", self.dag, strand="auto")
            self.assertEqual(a.align("GTCC", self.dag, strand="both").strand, "-")
        top, graph = bf.Dag.SINK, bf.PoaGraph("AA")
        a = bf.GraphAligner(top, top, 1)
        for method in [a.score, a.align]:
            with self.assertRaises(OverflowError):
                method("AA", graph, strand="both")
            self.assertEqual(method("AA", graph, strand="both", max_score=top).score, 0)
        for method in [a.score_iter, a.align_iter]:
            s = method(["AA", "AA"], graph, strand="both", bounds=[0, None])
            self.assertEqual(next(s).score, 0)
            with self.assertRaisesRegex(OverflowError, "item 1"):
                next(s)
        with self.assertRaises(OverflowError):
            bf.GraphLocalAligner(top).score("TT", graph, min_score=top, strand="both")

    def test_late_dna_error_counts_misses_in_a_large_input_batch(self):
        def reads():
            for _ in range(342):
                yield from ("GTCC", "NN", "GGAC")
            yield "GUCC"
            raise AssertionError("later generator failure")

        for method in (self.cost.score_iter, self.cost.align_iter):
            stream = method(reads(), self.dag, strand="both", max_score=0, batch_size=2048)
            for _ in range(342):
                self.assertEqual(next(stream).strand, "-")
                self.assertIsNone(next(stream))
                self.assertEqual(next(stream).strand, "+")
            with self.assertRaisesRegex(ValueError, "item 1026: invalid DNA byte 0x55 at query offset 1"):
                next(stream)
            self.assertEqual(list(stream), [])

    def test_limited_pulls_cancellation_snapshot_and_concurrent_calls(self):
        g = bf.PoaGraph("GGAC")
        calls = []
        a = self.cost

        # Leaving the scope drops the last external references while
        # the suspended generator and native stream still own each other.
        def consume_prefix():
            def source():
                g.add(a, "AAAA")
                for read in ["AAAA", "GTCC", "C"]:
                    calls.append(read)
                    with self.assertRaisesRegex(RuntimeError, "already running"):
                        next(stream)
                    yield read

            gen = source()
            weak = weakref.ref(gen)
            stream = a.align_iter(gen, g, strand="both", batch_size=2, max_score=0)
            del gen
            self.assertEqual(calls, [])
            self.assertIsNone(next(stream))  # Graph frozen before first pull
            self.assertEqual(calls, ["AAAA", "GTCC"])
            self.assertEqual(next(stream).strand, "-")
            self.assertEqual(calls, ["AAAA", "GTCC"])
            return weak

        weak = consume_prefix()
        gc.collect()
        self.assertIsNone(weak())
        self.assertEqual(a.score("AAAA", g, strand="both").score, 0)

        def run(target):
            one = a.align("GTCC", target, strand="both")
            rows = a.score_many(["GTCC", "GGAC"] * 10, target, strand="both")
            return one.strand, [s.strand for s in rows]

        with ThreadPoolExecutor(4) as pool:
            for result in pool.map(run, [g, self.dag] * 5):
                self.assertEqual(result, ("-", ["-", "+"] * 10))

    @unittest.skipUnless(CLI, "set BITFRONT_CLI for Python/CLI graph interop")
    def test_cli_on_the_same_snapshot(self):
        dag = load("branch")
        queries = (FILES / "strands.fa").read_bytes().splitlines()[1::2]
        for worker, options, args in [
            (self.cost, {"mode": "infix", "max_score": 0}, ["--mode", "infix", "-k0"]),
            (self.cost, {"free_ends": (1, 0, 0, 2)}, ["--free-ends", "1,0,0,2"]),
            (self.local, {"min_score": 5}, ["--mode", "local", "--min-score", "5"]),
        ]:
            for policy in ["forward", "reverse", "both"]:
                actual = worker.align_many(queries, dag, strand=policy, **options)
                for op in ["score", "align"]:
                    run = subprocess.run(
                        [CLI, "graph", op, "-", FILES / "strands.fa", "--strand", policy,
                         "--output-format", "jsonl", "-j", "4", *args],
                        input=dag.to_snapshot(), capture_output=True, check=True)
                    self.assertEqual(run.stderr, b"")
                    for hit, line in zip(actual, run.stdout.splitlines(), strict=True):
                        row = json.loads(line)
                        self.assertEqual((row["strand"], row["score"]),
                                         (hit.strand, hit.score) if hit else (None, None))
                        if hit and op == "align":
                            self.assertEqual((row["query_start"], row["query_end"]), hit.query)
                            self.assertEqual((row["walk"], row["cigar"]), (hit.walk, hit.cigar))
