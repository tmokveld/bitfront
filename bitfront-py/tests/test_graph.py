import itertools
import os
import re
import subprocess
import sys
import unittest
from concurrent.futures import ThreadPoolExecutor

import bitfront
from bitfront import Dag, DagBuilder, GraphAligner, PoaGraph


def branch():
    builder = DagBuilder()
    a, c, g, t = map(builder.sequence, ["A", b"C", "G", b"T"])
    builder.connect(a, c)
    builder.connect(a, g)
    builder.connect(c, t)
    builder.connect(g, t)
    return builder.build()


def fields(hit):
    return hit.score, hit.query, hit.start_cut, hit.end_cut, hit.walk, hit.cigar


class GraphTests(unittest.TestCase):
    def setUp(self):
        self.a = GraphAligner(2, 5, 1)
        self.d = branch()

    def test_branch(self):
        self.assertIsInstance(self.d, Dag)
        self.assertEqual(dict(self.d.nodes()), dict(enumerate(b"ACGT", 1)))
        self.assertEqual(set(self.d.edges()), {
            (Dag.SOURCE, 1), (1, 2), (1, 3), (2, 4), (3, 4), (4, Dag.SINK)
        })
        explicit = Dag(self.d.nodes()[::-1], self.d.edges()[::-1])
        for q, walk, cigar, cost in [
            ("ACT", [1, 2, 4], "3=", 0),
            (b"AGT", [1, 3, 4], "3=", 0),
            ("ATT", [1, 2, 4], "1=1X1=", 2),
            (b"AT", [1, 2, 4], "1=1D1=", 6),
            ("AGGT", [1, 3, 4], "1=1I2=", 6),
        ]:
            for d in [self.d, explicit]:
                hit = self.a.align(q, d)
                self.assertIsInstance(hit, bitfront.GraphAlignment)
                self.assertEqual(fields(hit), (cost, (0, len(q)), Dag.SOURCE, 4, walk, cigar))
                self.assertEqual(self.a.score(q, d), cost)
                hit.walk.clear()
                self.assertEqual(hit.walk, walk)
                with self.assertRaises(AttributeError):
                    hit.end_cut = 5

    def test_score_cutoff_walk_and_cigar(self):
        # Global pairwise costs for the individual spellings give an
        # independent minimum over every legal interval of a small DAG.
        one = bitfront.AffineAligner(2, 5, 1)
        labels = dict(self.d.nodes())
        edges = set(self.d.edges())
        for mode in ("global", "prefix", "infix"):
            spells = {s[i:j] for s in (b"ACT", b"AGT")
                      for j in (range(4) if mode != "global" else [3])
                      for i in (range(j + 1) if mode == "infix" else [0])}
            for n in range(5):
                for q in map(bytes, itertools.product(b"AGT", repeat=n)):
                    score = min(one.score(q, s) for s in spells)
                    hit = self.a.align(q, self.d, mode=mode)
                    self.assertEqual(score, hit.score)
                    self.assertEqual(score, self.a.score(q, self.d, mode=mode))
                    self.assertEqual(hit.query, (0, n))
                    walk = hit.walk
                    self.assertIn(bytes(labels[v] for v in walk), spells)
                    if mode != "infix":
                        self.assertEqual(hit.start_cut, Dag.SOURCE)
                    if mode == "global":
                        self.assertIn((hit.end_cut, Dag.SINK), edges)
                    self.assertEqual(hit.end_cut, walk[-1] if walk else hit.start_cut)
                    for edge in zip([hit.start_cut] + walk, walk):
                        self.assertIn(edge, edges)
                    i = j = charged = 0
                    for length, op in re.findall(r"(\d+)([=XID])", hit.cigar):
                        k = int(length)
                        if op in "=X":
                            for t in range(k):
                                self.assertEqual(q[i + t] == labels[walk[j + t]], op == "=")
                            if op == "X":
                                charged += 2 * k
                        else:
                            charged += 5 + k
                        if op != "D":
                            i += k
                        if op != "I":
                            j += k
                    self.assertEqual((i, j, charged), (n, len(walk), score))
                    for k in range(max(score - 1, 0), score + 2):
                        options = dict(mode=mode, max_score=k)
                        cost = self.a.score(q, self.d, **options)
                        result = self.a.align(q, self.d, **options)
                        self.assertEqual(cost, score if score <= k else None)
                        self.assertEqual(result and fields(result), fields(hit) if score <= k else None)

    def test_cuts_can_go_backwards(self):
        b = DagBuilder()
        tail = b.sequence(b"\0\xff-")
        head = b.sequence("AC")
        b.connect(head, tail)
        b.allow_empty()
        d = b.build()
        self.assertEqual(tail.ids, [1, 2, 3])
        self.assertEqual(head.ids, [4, 5])
        self.assertEqual(self.a.score(b"", d), 0)
        inside = self.a.align(b"\0\xff", d, mode="infix")
        self.assertEqual(fields(inside), (0, (0, 2), 5, 2, [1, 2], "2="))
        prefix = self.a.align("AC", d, mode="prefix")
        self.assertEqual(fields(prefix), (0, (0, 2), 0, 5, [4, 5], "2="))
        empty = DagBuilder().build()
        self.assertEqual(fields(self.a.align("T", empty)), (6, (0, 1), 0, 0, [], "1I"))
        self.assertEqual(fields(self.a.align("", self.d, mode="prefix")), (0, (0, 0), 0, 0, [], ""))
        with self.assertRaises(RuntimeError):
            b.build()
        with self.assertRaises(RuntimeError):
            b.sequence("T")

    def test_explicit_inputs_stream_pairs(self):
        class Hints:
            def __len__(self):
                return sys.maxsize

            def __getitem__(self, i):
                return [(0, 1), (1, Dag.SINK)][i]

        d = Dag(((i, x) for i, x in enumerate(b"A", 1)), Hints())
        self.assertEqual(self.a.align("A", d).walk, [1])
        with self.assertRaises(TypeError):
            Dag(range(sys.maxsize), [])
        with self.assertRaises(TypeError):
            Dag([], range(sys.maxsize))

        def broken():
            yield (0, 1)
            raise LookupError("lost edge")

        with self.assertRaisesRegex(LookupError, "lost edge"):
            Dag([(1, 65)], broken())

    def test_sparse_ids_and_errors(self):
        large = Dag.SINK - 1
        d = Dag([(large, 255)], [(0, large), (large, Dag.SINK)])
        self.assertEqual(self.a.align(b"\xff", d).walk, [large])
        with self.assertRaisesRegex(ValueError, "unknown vertex ID 7"):
            Dag([(2, 45)], [(0, 7), (7, Dag.SINK)])
        with self.assertRaisesRegex(ValueError, "duplicate edge"):
            Dag([], [(0, Dag.SINK)] * 2)
        with self.assertRaises(OverflowError):
            Dag([(7, 256)], [(0, 7), (7, Dag.SINK)])
        b = DagBuilder()
        x = b.sequence("CT")
        b.connect(x, x)
        with self.assertRaisesRegex(ValueError, "cycle"):
            b.build()
        b = DagBuilder()
        b.connect(b.sequence("AA"), x)
        with self.assertRaisesRegex(ValueError, "another DAG builder"):
            b.build()
        b = DagBuilder()
        b.sequence(b"")
        with self.assertRaisesRegex(ValueError, "empty sequence"):
            b.build()

    def test_modes_and_gap_prices(self):
        two = GraphAligner(6, 0, 3, second_gap=(4, 1))
        g = PoaGraph("AC")
        for n in range(9):
            q = "A" + "X" * n + "C"
            k = min(3 * n, 4 + n)
            for target in [g, g.snapshot()]:
                self.assertEqual(two.score(q, target), k)
                hit = two.align(q, target, max_score=k)
                self.assertEqual((hit.score, hit.walk), (k, [1, 2]))
                self.assertEqual(hit.cigar, f"1={n}I1=" if n else "2=")
                if n:
                    self.assertIsNone(two.score(q, target, max_score=k - 1))
                    self.assertIsNone(two.align(q, target, max_score=k - 1))
        for mode in ["prefix", "infix"]:
            for f in [two.align, two.score]:
                with self.assertRaisesRegex(ValueError, "global"):
                    f("A", g, mode=mode)
        with self.assertRaises(ValueError):
            PoaGraph.from_reads(["A"], two)
        with self.assertRaises(ValueError):
            g.add(two, "A")
        self.assertEqual(g.paths(), [[1, 2]])
        for m, o, e in [(0, 0, 1), (1, 1, 0)]:
            with self.assertRaises(ValueError):
                GraphAligner(m, o, e)
        with self.assertRaises(ValueError):
            GraphAligner(1, 0, 1, second_gap=(7, 0))
        with self.assertRaises(ValueError):
            self.a.align("A", g, mode="local")
        with self.assertRaises(TypeError):
            self.a.score("A", "AC")

    def test_unsigned_arguments(self):
        g = PoaGraph("AC")
        for n in (-1, Dag.SINK + 1):
            with self.subTest(value=n):
                with self.assertRaises(OverflowError):
                    GraphAligner(n, 1, 1)
                with self.assertRaises(OverflowError):
                    GraphAligner(1, 1, 1, second_gap=(n, 1))
                with self.assertRaises(OverflowError):
                    Dag([(n, 65)], [(0, n), (n, Dag.SINK)])
                with self.assertRaises(OverflowError):
                    g.node(n)
                with self.assertRaises(OverflowError):
                    self.a.score(b"AC", g, max_score=n)
        self.assertIsNone(g.node(Dag.SINK - 1))
        self.assertEqual(self.a.score(b"AC", g), 0)

    def test_overflow_and_reuse(self):
        g = PoaGraph("")
        maximum = Dag.SINK
        a = GraphAligner(1, maximum - 1, 1)
        self.assertEqual(a.score("A", g), maximum)
        self.assertEqual(a.align("A", g, max_score=maximum).score, maximum)
        for f in [a.score, a.align]:
            with self.assertRaises(OverflowError):
                f("AA", g)
            self.assertIsNone(f("AA", g, max_score=maximum))
        with self.assertRaises(OverflowError):
            g.add(a, "AA")
        self.assertEqual(g.paths(), [[]])
        self.assertEqual(g.edges(), [(0, Dag.SINK, 1)])
        self.assertEqual(a.score("", g), 0)
        self.assertEqual(g.add(a, "A").read_path, [1])

    def test_long_fork_and_shared_worker(self):
        b = DagBuilder()
        a, c, g, t = map(b.sequence, ["AC" * 300, "C", "G", "TG" * 300])
        for middle in [c, g]:
            b.connect(a, middle)
            b.connect(middle, t)
        d = b.build()
        q = "AC" * 299 + "AAG" + "TG" * 300
        g = PoaGraph("AC" * 300 + "G" + "TG" * 300)

        def run(i):
            target = d if i % 2 else g
            mode = ("global", "prefix", "infix")[i % 3]
            self.assertIsNone(self.a.score(q, target, mode=mode, max_score=1))
            hit = self.a.align(q, target, mode=mode, max_score=2)
            return hit.score, hit.cigar

        with ThreadPoolExecutor(max_workers=4) as pool:
            self.assertEqual(list(pool.map(run, range(36))), [(2, "599=1X601=")] * 36)


class ProgressiveTests(unittest.TestCase):
    def setUp(self):
        self.a = GraphAligner(2, 5, 1)

    def test_batch_and_incremental(self):
        g = PoaGraph("AC")
        saved = g.snapshot()
        addition = g.add(self.a, b"AGC")
        previous = addition.alignment
        self.assertEqual(fields(previous), (6, (0, 3), 0, 2, [1, 2], "1=1I1="))
        self.assertEqual(addition.read_path, [1, 3, 2])
        before = g.consensus()
        g.add(self.a, "AC")
        self.assertEqual(self.a.score("AGC", saved), 6)
        self.assertEqual(self.a.score("AGC", g), 0)
        self.assertEqual(previous.walk, [1, 2])
        self.assertEqual(before.sequence, b"AGC")
        self.assertEqual(before.walk, [1, 3, 2])
        self.assertEqual(before.edge_support, [2, 1, 1, 2])
        self.assertEqual(before.total_support, 6)
        other = PoaGraph.from_reads(iter(["AC", b"AGC", "AC"]), self.a)
        for built in [g, other]:
            self.assertEqual(built.paths(), [[1, 2], [1, 3, 2], [1, 2]])
            self.assertEqual(set(built.edges()), {
                (0, 1, 3), (1, 2, 2), (1, 3, 1), (3, 2, 1), (2, Dag.SINK, 3),
            })
            self.assertEqual(built.columns(), [built.node(i).column for i in [1, 3, 2]])
            self.assertEqual(built.node(3).byte, ord("G"))
            self.assertEqual(built.node(3).support, 1)
            self.assertEqual(built.node(2).support, 3)
            self.assertIsNone(built.node(0))
            self.assertIsNone(built.node(Dag.SINK))
            self.assertEqual(list(built.msa()), [[65, None, 67], [65, 71, 67], [65, None, 67]])
            consensus = built.consensus()
            self.assertEqual(consensus.sequence, b"AC")
            self.assertEqual(consensus.walk, [1, 2])
            self.assertEqual(consensus.edge_support, [3, 2, 3])
            self.assertEqual(consensus.total_support, 8)
            built.paths()[0].clear()
            self.assertEqual(built.paths()[0], [1, 2])

    def test_canonical_deletion_and_rows(self):
        g = PoaGraph("AA")
        change = g.add(self.a, "A")
        self.assertEqual(change.alignment.cigar, "1D1=")
        self.assertEqual(change.alignment.walk, [1, 2])
        self.assertEqual(change.read_path, [2])
        rows = g.msa()
        self.assertEqual(next(rows), [65, 65])
        g.add(self.a, "A")
        with self.assertRaisesRegex(RuntimeError, "changed"):
            next(rows)
        self.assertEqual(list(rows), [])
        rows = PoaGraph.from_reads([b"", b"-\0\xff", b""], self.a).msa()
        self.assertEqual(list(rows), [[None] * 3, [45, 0, 255], [None] * 3])
        self.assertEqual(list(rows), [])

    @unittest.skipUnless(
        sys.platform == "linux" and os.access("/proc/self/statm", os.R_OK),
        "requires Linux address-space limits and readable /proc/self/statm",
    )
    def test_storage_failure_keeps_reads_and_pending_rows(self):
        # Limit only this process. A long insertion needs both a path and
        # new vertices. There is still room for another short addition.
        subprocess.run([sys.executable, "-c", """
import resource
from bitfront import GraphAligner, PoaGraph

a = GraphAligner(2, 5, 1)
g = PoaGraph.from_reads(["AC", "AGC", "AC"], a)
rows = g.msa()
before = g.paths(), g.edges(), g.columns(), list(g.msa())
read = b"T" * (384 << 10)
soft, hard = resource.getrlimit(resource.RLIMIT_AS)
with open("/proc/self/statm") as status:
    mapped = int(status.read().split()[0]) * resource.getpagesize()
limit = mapped + (12 << 20)
if soft != resource.RLIM_INFINITY:
    limit = min(limit, soft)
resource.setrlimit(resource.RLIMIT_AS, (limit, hard))
try:
    g.add(a, read)
except OverflowError as exc:
    assert "buffers" in str(exc), exc
else:
    raise AssertionError("missing storage error")
assert before == (g.paths(), g.edges(), g.columns(), list(rows))
assert g.node(1).support == 3 and g.consensus().edge_support == [3, 2, 3]
added = g.add(a, "AGC")
assert added.alignment.score == 0 and added.read_path == [1, 3, 2]
assert g.paths() == before[0] + [added.read_path]
"""], check=True)

    def test_generator_failures_and_validation(self):
        def reads():
            yield b"AC"
            self.assertEqual(self.a.score(b"AGT", branch()), 0)
            yield "AGC"
            raise LookupError("source failure")

        with self.assertRaisesRegex(LookupError, "source failure"):
            PoaGraph.from_reads(reads(), self.a)
        with self.assertRaisesRegex(ValueError, "at least one read"):
            PoaGraph.from_reads(iter(()), self.a)
        for bad in [b"AC", "AC", ["A", 42]]:
            with self.assertRaises(TypeError):
                PoaGraph.from_reads(bad, self.a)
        g = PoaGraph("")
        for bad, error in [("é", ValueError), (bytearray(b"AC"), TypeError), (None, TypeError)]:
            for f in [PoaGraph, DagBuilder().sequence, lambda s: self.a.score(s, g), lambda s: g.add(self.a, s)]:
                with self.assertRaises(error):
                    f(bad)
        self.assertEqual(g.paths(), [[]])
        source = iter([b"", b"A", b"last"])
        with self.assertRaises(OverflowError):
            PoaGraph.from_reads(source, GraphAligner(1, Dag.SINK, 1))
        self.assertEqual(next(source), b"last")

    def test_concurrent_additions_are_whole_reads(self):
        g = PoaGraph(b"AC")
        with ThreadPoolExecutor(max_workers=4) as pool:
            additions = list(pool.map(lambda s: g.add(self.a, s), [b"AGC", b"AC"] * 10))
        self.assertEqual(len(g.paths()), 21)
        self.assertCountEqual([r.read_path for r in additions], g.paths()[1:])
        self.assertEqual(g.node(1).support, 21)
        self.assertEqual(g.node(2).support, 21)


if __name__ == "__main__":
    unittest.main()
