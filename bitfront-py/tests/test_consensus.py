import itertools
import sys
import unittest
from collections import Counter
from concurrent.futures import ThreadPoolExecutor

import bitfront as bf


def graph(reads):
    return bf.PoaGraph.from_reads(reads, bf.GraphAligner(2, 5, 1))


def fields(c):
    return c.sequence, c.walk, c.edge_support, c.total_support


def steps(path):
    return itertools.pairwise([bf.Dag.SOURCE, *path, bf.Dag.SINK])


class ConsensusTests(unittest.TestCase):
    def replay(self, g, c):
        support = Counter(step for path in g.paths() for step in steps(path))
        counts = [support[step] for step in steps(c.walk)]
        self.assertTrue(counts and min(counts) > 0)
        self.assertEqual(c.sequence, bytes(g.node(i).byte for i in c.walk))
        self.assertEqual(c.edge_support, counts)
        self.assertEqual(c.total_support, sum(counts))
        self.assertEqual(fields(g.consensus_from_walk(iter(c.walk))), fields(c))

    def test_robust(self):
        g = graph(["AAA", "AA", "AAAA"])
        before = fields(g.consensus())
        c = g.consensus(method="robust")
        self.assertEqual(fields(c), (b"AAA", [1, 2, 3], [1, 2, 3, 3], 9))
        self.replay(g, c)
        self.assertEqual(before[0], b"AAAA")
        self.assertEqual(fields(g.consensus()), before)
        for arg in ("edge_weight", "node_weight", "min_edge_support"):
            with self.assertRaises(ValueError):
                g.consensus(method="robust", **{arg: 1})
        for data in (b"", bytes(range(256))):
            g = graph([data] * 3)
            self.assertEqual(fields(g.consensus(method="robust")), fields(g.consensus()))
        g = graph([b""] * 513)
        with self.assertRaisesRegex(OverflowError, "512 reads"):
            g.consensus(method="robust")
        self.assertEqual(g.consensus().edge_support, [513])

    def test_walk(self):
        g = graph(["AC", "AGC", "AC"])

        def choose_walk(graph):
            return max(graph.paths(), key=len)

        custom = g.consensus_from_walk(choose_walk(g))
        self.assertEqual(fields(custom), (b"AGC", [1, 3, 2], [3, 1, 1, 3], 8))
        self.assertEqual(g.consensus().sequence, b"AC")
        self.replay(g, g.consensus())
        self.replay(g, custom)

    def test_linkage(self):
        g = graph(["AXXC"] * 2 + ["AXXE"] * 2 + ["BXXD"] * 3)
        paths = g.paths()
        count = Counter((p[0], p[-1]) for p in paths)
        linked = max(paths, key=lambda p: count[p[0], p[-1]])
        self.assertEqual(g.consensus_from_walk(linked).sequence, b"BXXD")
        recombinant = g.consensus_from_walk([1, 2, 3, 7])
        self.assertNotIn(recombinant.walk, paths)
        self.assertEqual(recombinant.sequence, b"AXXD")
        self.replay(g, recombinant)

    def test_bad_walk(self):
        g = bf.PoaGraph(b"ABC")
        for p, pos in [([], 0), ([1, 1], 1), ([1, 2, 1], 2), ([1, bf.Dag.SINK], 1),
                       ([0], 0), ([4], 0), ([1, 3], 1), ([2, 3], 0), ([1, 2], 2)]:
            with self.assertRaisesRegex(ValueError, f"position {pos}"):
                g.consensus_from_walk(p)
        for v in [-1, 2**200]:
            with self.assertRaises(OverflowError):
                g.consensus_from_walk([v])
        for v in [1.0, True, None, "1"]:
            with self.assertRaises(TypeError):
                g.consensus_from_walk([v])
        pulls = []

        def forever():
            while True:
                pulls.append(None)
                self.assertLessEqual(len(pulls), 4)
                yield len(pulls)

        with self.assertRaisesRegex(ValueError, "excess node 4 at position 3"):
            g.consensus_from_walk(forever())
        self.assertEqual(len(pulls), 4)
        self.replay(g, g.consensus())

    def test_objectives(self):
        g = graph(["A", "A", "A", "BCD", "BCD"])
        a = fields(g.consensus())
        bcd = fields(g.consensus(method="heaviest_path"))
        self.assertEqual(a, (b"A", [1], [3, 3], 6))
        self.assertEqual(bcd, (b"BCD", [2, 3, 4], [2] * 4, 8))
        self.assertEqual(fields(g.consensus(method="incoming")), a)
        self.assertEqual(fields(g.consensus(method="weighted")), bcd)
        self.assertEqual(fields(g.consensus(method="weighted", min_edge_support=3)), a)
        with self.assertRaisesRegex(ValueError, "no complete"):
            g.consensus(method="weighted", min_edge_support=4)
        scores = {(u, v): n * n for u, v, n in reversed(g.edges())}
        self.assertEqual(fields(g.consensus_by(lambda u, v, n: n * n)), a)
        self.assertEqual(fields(g.consensus_from_scores(scores)), a)
        self.assertEqual(fields(g.consensus_from_scores(scores.items())), a)
        self.replay(g, g.consensus())

    def test_signed_choices_empty_inputs_and_exact_boundaries(self):
        low, high = -(1 << 127), (1 << 127) - 1
        for reads in [[""], [b"", b""], ["A", "", "A"], [b"\x00-\xff", b"", b"-"]]:
            g = graph(reads)
            self.replay(g, g.consensus())
            for score in [-1, 0, 1]:
                want = g.consensus(method="weighted", edge_weight=score,
                                   node_weight=0, min_edge_support=1)
                got = g.consensus_by(lambda u, v, n: n * score)
                table = {(u, v): n * score for u, v, n in g.edges()}
                self.assertEqual(fields(got), fields(want))
                self.assertEqual(fields(g.consensus_from_scores(table)), fields(want))
                self.replay(g, got)
        g = graph(["A", ""])
        for v in [low, high]:
            self.assertEqual(g.consensus_by(lambda u, w, n: v if u == 0 else 0).sequence, b"")
            with self.assertRaises(OverflowError):
                g.consensus_by(lambda *args: v)
            with self.assertRaises(OverflowError):
                g.consensus_from_scores({(u, w): v for u, w, _ in g.edges()})
        for v in [low - 1, high + 1]:
            with self.assertRaises(OverflowError):
                g.consensus_by(lambda *args: v)
        for f in [lambda u, v, n: None if u == 0 else 1,
                  lambda u, v, n: None if v == bf.Dag.SINK else 1]:
            with self.assertRaisesRegex(ValueError, "no complete"):
                g.consensus_by(f)
            with self.assertRaisesRegex(ValueError, "no complete"):
                g.consensus_from_scores({(u, v): f(u, v, n) for u, v, n in g.edges()})
        self.assertEqual(g.consensus_by(lambda *args: 0).sequence, b"")
        self.assertEqual(g.consensus().sequence, b"A")

    def test_bad_settings_and_tables(self):
        g = graph(["A", "BCD", ""])
        for kwargs in [dict(method="other"), dict(edge_weight=1), dict(node_weight=0),
                       dict(method="heaviest_path", min_edge_support=0)]:
            with self.assertRaises(ValueError):
                g.consensus(**kwargs)
        for kwargs in [dict(method="weighted", edge_weight=True),
                       dict(method="weighted", node_weight=1.0), dict(scores={}),
                       dict(method="incoming", scorer=lambda *args: 1)]:
            with self.assertRaises(TypeError):
                g.consensus(**kwargs)
        for kwargs in [dict(edge_weight=1 << 63), dict(node_weight=-(1 << 63) - 1),
                       dict(min_edge_support=-1), dict(min_edge_support=1 << 128)]:
            with self.assertRaises(OverflowError):
                g.consensus(method="weighted", **kwargs)
        pairs = [((u, v), n) for u, v, n in g.edges()]
        for bad in [pairs[1:], pairs + [pairs[0]], pairs[:-1] + [pairs[0]],
                    pairs[:-1] + [((0, 0), 1)], pairs[:-1] + [((99, 99), None)]]:
            with self.assertRaises(ValueError):
                g.consensus_from_scores(bad)
        with self.assertRaises(TypeError):
            g.consensus_from_scores({(False, 1): 0})
        for bad in [True, 0.5, float("nan"), float("inf"), "1", b"2", [], (1, 2)]:
            with self.assertRaises(TypeError):
                g.consensus_by(lambda *args: bad)
            with self.assertRaises(TypeError):
                g.consensus_from_scores({k: bad for k, n in pairs})
        with self.assertRaises(OverflowError):
            g.consensus_from_scores({k: 1 << 127 for k, n in pairs})
        pulls = []

        def too_many():
            for entry in itertools.cycle(pairs):
                pulls.append(0)
                self.assertLessEqual(len(pulls), len(pairs) + 1)
                yield entry

        with self.assertRaises(ValueError):
            g.consensus_from_scores(too_many())
        self.replay(g, g.consensus())

    def test_read_only_node_context_and_reentry(self):
        g = graph(["AC", b"A\x00C", b"A-C", b"\xff", "AC", ""])
        old = fields(g.consensus())
        old_paths = g.paths()
        old_rows = list(g.msa())
        old_graph = g.snapshot().to_snapshot()
        seen = []

        def by_node(u, v, n):
            seen.append((u, v, n))
            self.assertEqual(fields(g.consensus()), old)
            self.assertEqual(fields(g.consensus_by(lambda *args: 0)),
                             fields(g.consensus_from_walk([])))
            node = g.node(v)
            return 2 * n - (node.support if node else 0) if n >= 2 else None

        want = g.consensus(method="weighted", edge_weight=2, node_weight=-1, min_edge_support=2)
        result = g.consensus_by(by_node)
        self.assertEqual(seen, sorted(g.edges()))
        self.assertEqual(fields(result), fields(want))
        self.replay(g, result)
        self.assertEqual(g.paths(), old_paths)
        self.assertEqual(list(g.msa()), old_rows)
        self.assertEqual(g.snapshot().to_snapshot(), old_graph)
        self.assertEqual(fields(g.consensus()), old)

    def test_raises_the_original_exception(self):
        g = graph(["A", "AB"])
        error = LookupError("caller")

        def fail(*args):
            raise error

        def broken():
            yield 1
            raise error

        class BrokenMapping:
            items = fail

        class BrokenInteger:
            __index__ = fail

        def entries():
            yield ((0, 1), 3)
            raise error

        for call, arg in [(g.consensus_by, fail), (g.consensus_from_walk, broken()),
                          (g.consensus_from_scores, entries()),
                          (g.consensus_from_scores, BrokenMapping()),
                          (g.consensus_from_walk, [BrokenInteger()]),
                          (g.consensus_by, lambda *args: BrokenInteger()),
                          (g.consensus_from_scores, [((0, 1), BrokenInteger())])]:
            with self.assertRaises(LookupError) as raised:
                call(arg)
            self.assertIs(raised.exception, error)
            self.replay(g, g.consensus())

    def test_graph_bound_evidence_detects_even_support_only_additions(self):
        g = graph(["A", "B"])
        other = graph(["A", "B"])
        evidence = g.consensus_evidence()
        self.assertIsInstance(evidence, bf.ConsensusEvidence)
        self.assertEqual(evidence.read_count, 2)
        self.assertEqual(sorted(evidence.edges), sorted(g.edges()))
        scores = {(u, v): n for u, v, n in evidence.edges}
        saved = fields(g.consensus_from_scores(scores, evidence=evidence))
        evidence.edges.clear()
        self.assertEqual(len(evidence.edges), 4)
        with self.assertRaises(ValueError):
            other.consensus_from_scores(scores, evidence=evidence)
        self.assertEqual(fields(g.consensus_from_walk([1], evidence=evidence)), saved)
        before = g.snapshot().to_snapshot()
        g.add(bf.GraphAligner(2, 5, 1), "A")
        self.assertEqual(g.snapshot().to_snapshot(), before)
        for call, arg in [(g.consensus_by, lambda *args: 0), (g.consensus_from_walk, [1]),
                          (g.consensus_from_scores, scores)]:
            with self.assertRaisesRegex(RuntimeError, "graph changed"):
                call(arg, evidence=evidence)
        self.assertEqual(fields(g.consensus_from_scores(scores)), (b"A", [1], [2, 2], 4))
        self.assertEqual(evidence.read_count, 2)
        self.assertEqual(saved, (b"A", [1], [1, 1], 2))

    def test_mutation_during_python_work_invalidates_result(self):
        for addition in ["A", "BCD"]:
            for phase in ["callback", "iterator", "score", "weight", "id", "table"]:
                g = bf.PoaGraph("A")
                a = bf.GraphAligner(2, 5, 1)

                def add():
                    if len(g.paths()) == 1:
                        g.add(a, addition)
                    return 1

                class Index:
                    def __index__(self):
                        return add()

                def path():
                    yield add()

                def table():
                    for src, dst, n in g.edges():
                        yield ((src, dst), add())

                calls = dict(callback=lambda: g.consensus_by(lambda *args: add()),
                             iterator=lambda: g.consensus_from_walk(path()),
                             score=lambda: g.consensus_by(lambda *args: Index()),
                             weight=lambda: g.consensus(method="weighted", edge_weight=Index()),
                             id=lambda: g.consensus_from_walk([Index()]),
                             table=lambda: g.consensus_from_scores(table()))
                with self.assertRaisesRegex(RuntimeError, "graph changed"):
                    calls[phase]()
                self.assertEqual(len(g.paths()), 2)
                self.replay(g, g.consensus())
                g.add(a, "Q")
                control = graph(["A", addition, "Q"])
                self.assertEqual(fields(g.consensus()), fields(control.consensus()))
                self.assertEqual(g.edges(), control.edges())
                self.assertEqual(g.paths(), control.paths())
                self.assertEqual(list(g.msa()), list(control.msa()))

    def test_integer_protocol_once_per_entry(self):
        g = graph(["A", "BCD"])
        calls = []

        class Index:
            def __index__(self):
                calls.append(True)
                return -(1 << 80)

        class Signed(int):
            def __rshift__(self, other):
                raise AssertionError("must read the integer itself")

        for value in [Index(), Signed(-(1 << 80))]:
            for c in [g.consensus_by(lambda *args: value),
                      g.consensus_from_scores({(u, v): value for u, v, _ in g.edges()})]:
                self.assertEqual(c.sequence, b"A")
                self.replay(g, c)
        self.assertEqual(len(calls), 2 * len(g.edges()))

    def test_concurrent_support_only_writer(self):
        g = graph(["A", "B"])
        a = bf.GraphAligner(2, 5, 1)
        prior = g.consensus()
        with ThreadPoolExecutor(max_workers=2) as pool:
            def vote(u, v, n):
                if u == 0 and v == 1:
                    pool.submit(g.add, a, "B").result(timeout=10)
                return n

            with self.assertRaisesRegex(RuntimeError, "graph changed"):
                g.consensus_by(vote)
            expected = fields(g.consensus())
            self.assertEqual(prior.sequence, b"A")
            self.assertEqual(expected, (b"B", [2], [2, 2], 4))
            cases = pool.map(lambda _: fields(g.consensus_by(lambda u, v, n: n)), range(20))
            self.assertEqual(list(cases), [expected] * 20)

    def test_exhaustive_bulk_and_callback(self):
        g = graph(["A", "AA", ""])
        paths = [[], [1], [2, 1]]
        pairs = [(u, v) for u, v, _ in reversed(g.edges())]
        for values in itertools.product([None, -2, 0, 2], repeat=len(pairs)):
            table = dict(zip(pairs, values, strict=True))
            options = []
            for p in paths:
                prices = [table[e] for e in steps(p)]
                if None not in prices:
                    options.append((-sum(prices), p[::-1]))
            if not options:
                with self.assertRaisesRegex(ValueError, "no complete"):
                    g.consensus_from_scores(table)
                with self.assertRaisesRegex(ValueError, "no complete"):
                    g.consensus_by(lambda u, v, n: table[u, v])
                continue
            ids = min(options)[1][::-1]
            bulk = g.consensus_from_scores(table)
            self.assertEqual(bulk.walk, ids)
            self.replay(g, bulk)
            self.assertEqual(fields(g.consensus_by(lambda u, v, n: table[u, v])), fields(bulk))

    def test_input_protocol_never_hides_a_user_error(self):
        g = graph(["A", "AA"])
        error = TypeError("raised by caller")

        class Items:
            def __iter__(self):
                raise error

        def fail(*args):
            g.add(bf.GraphAligner(2, 5, 1), "A")
            raise error

        for call, value in [(g.consensus_from_walk, Items()),
                            (g.consensus_from_scores, Items()), (g.consensus_by, fail)]:
            with self.assertRaises(TypeError) as raised:
                call(value)
            self.assertIs(raised.exception, error)
        self.assertEqual(len(g.paths()), 3)
        self.replay(g, g.consensus())

    def test_extreme_weights_and_literal_bytes(self):
        reads = [bytes(range(256)), bytes(range(255, -1, -1)), b"\0-\xff", b""]
        g = graph(reads)
        for edge, node in [(-(1 << 63), (1 << 63) - 1), ((1 << 63) - 1, -(1 << 63))]:
            def score(src, dst, count):
                target = g.node(dst)
                return edge * count + (node * target.support if target else 0)

            c = g.consensus(method="weighted", edge_weight=edge, node_weight=node)
            self.replay(g, c)
            table = {(u, v): score(u, v, n) for u, v, n in g.edges()}
            self.assertEqual(fields(c), fields(g.consensus_by(score)))
            self.assertEqual(fields(c), fields(g.consensus_from_scores(table)))
        for path, read in zip(g.paths(), reads, strict=True):
            self.assertEqual(g.consensus_from_walk(path).sequence, read)


class EstimateTests(unittest.TestCase):
    def test_estimate_is_owned_and_may_be_unspellable(self):
        reads = ["AA", b"AB", "BC", b"CC"]
        g = graph(reads)
        saved = (g.paths(), g.edges(), list(g.msa()), fields(g.consensus()))
        word = bf.estimate_template(iter(reads))
        self.assertIs(type(word), bytes)
        self.assertEqual(word, b"AC")
        self.assertEqual(g.estimate_template(), word)
        self.assertEqual(bf.GraphAligner(1, 0, 1).score(word, g), 1)
        c = g.consensus(method="robust")
        self.assertEqual(fields(c), (b"AA", [1, 2], [2, 1, 1], 4))
        self.assertEqual(fields(g.consensus_from_walk(c.walk)), fields(c))
        self.assertEqual((g.paths(), g.edges(), list(g.msa()), fields(g.consensus())), saved)
        g.add(bf.GraphAligner(2, 5, 1), "Q")
        self.assertEqual(word, b"AC")

    def test_literal_ties_copies_and_prices(self):
        for reads, expected in [
            ([b"", ""], b""), (["", "AA"], b"AA"),
            (["A", "B"], b"A"), (["B", "A"], b"B"), (["A", "B", "B"], b"B"),
            ([bytes(range(256))] * 2, bytes(range(256))), ([b"\0-\xff\r\n"], b"\0-\xff\r\n"),
            (["A"] * 10 + ["B"] * 119, b"B"),
        ]:
            self.assertEqual(bf.estimate_template(reads), expected)
        for costs in [(2, 5, 1), (3, 2, 1), (1, 0, 1)]:
            a = bf.GraphAligner(*costs)
            for reads in itertools.product([b"", "A", "AA", "AB", b"\xff-"], repeat=3):
                g = bf.PoaGraph.from_reads(reads, a)
                self.assertEqual(bf.estimate_template(iter(reads), aligner=a), g.estimate_template())

    def test_iterator_and_validation(self):
        class Once:
            def __init__(self):
                self.items = iter(["AA", "AB", "BC", "CC"])

            def __length_hint__(self):
                raise AssertionError("do not trust iterator sizes")

            def __iter__(self):
                return self

            def __next__(self):
                return next(self.items)

        class Text(str):
            def __len__(self):
                raise AssertionError("do not trust a subclass")

        self.assertEqual(bf.estimate_template(Once()), b"AC")
        self.assertEqual(bf.estimate_template([Text("AA")]), b"AA")
        for bad in [b"A", "A", None, [bytearray(b"A")], [None], [1]]:
            with self.assertRaises(TypeError):
                bf.estimate_template(bad)
        with self.assertRaises(ValueError):
            bf.estimate_template(["á"])
        with self.assertRaisesRegex(ValueError, "at least one"):
            bf.estimate_template(iter(()))
        with self.assertRaises(TypeError):
            bf.estimate_template(["AA"], method="robust")
        with self.assertRaises(OverflowError):
            bf.estimate_template(["", "AA"], aligner=bf.GraphAligner(1, sys.maxsize * 2 + 1, 1))
        error = RuntimeError("caller error")
        a = bf.GraphAligner(2, 5, 1)

        def fails():
            yield "AA"
            self.assertEqual(bf.estimate_template(["CC"], aligner=a), b"CC")
            raise error

        with self.assertRaises(RuntimeError) as caught:
            bf.estimate_template(fails(), aligner=a)
        self.assertIs(caught.exception, error)
        invalid = bf.GraphAligner(2, 5, 1, second_gap=(10, 1))
        unused = fails()
        with self.assertRaisesRegex(ValueError, "single gap"):
            bf.estimate_template(unused, aligner=invalid)
        self.assertEqual(next(unused), "AA")

        def guarded(items):
            yield from items
            raise AssertionError("must stop at the offending item")

        for items, limit in [
            ([""] * 513, "512"), (["A" * 18433], "18432"),
            ([b"A" * 18433], "18432"), ([Text("é" * 18433)], "18432"),
            ([b"a" * 16384] * 8 + ["x"], "131072"),
        ]:
            with self.assertRaisesRegex(OverflowError, limit):
                bf.estimate_template(guarded(items))
        self.assertEqual(bf.estimate_template([""] * 512), b"")
        with self.assertRaisesRegex(OverflowError, "300000000"):
            bf.estimate_template([b"a" * 18432])
        with self.assertRaisesRegex(OverflowError, "512"):
            graph([""] * 513).estimate_template()

    def test_share_workspace_without_holding_it_during_iteration(self):
        a = bf.GraphAligner(2, 5, 1)
        reads = ["AA", "AB", "BC", "CC"]
        g = bf.PoaGraph.from_reads(reads, a)

        def run(i):
            if i % 2:
                return g.estimate_template()
            return bf.estimate_template(reads, aligner=a)

        with ThreadPoolExecutor(4) as pool:
            self.assertEqual(list(pool.map(run, range(32))), [b"AC"] * 32)


class BatchOrderTests(unittest.TestCase):
    def test_graph_shape_and_read_identity(self):
        a = bf.GraphAligner(2, 2, 1)
        data = [b"AAC", b"ABCC", b"CABC", b"", b"AAC", b"\0-\xff"]
        topology = None
        for indexes in itertools.permutations(range(len(data)), 2):
            p = [*indexes, *(i for i in range(len(data)) if i not in indexes)]
            reads = [data[i] for i in p]
            g = bf.PoaGraph.from_reads(iter(reads), a, order="diverse")
            self.assertEqual([bytes(x for x in row if x is not None) for row in g.msa()], reads)
            paths = g.paths()
            self.assertEqual([bytes(g.node(i).byte for i in path) for path in paths], reads)
            current = (g.columns(), g.edges(), [paths[p.index(i)] for i in range(len(p))])
            if topology is None:
                topology = current
            self.assertEqual(current, topology)
            chosen = g.consensus(method="robust")
            self.assertEqual(fields(g.consensus_from_walk(chosen.walk)), fields(chosen))
            self.assertEqual(g.estimate_template(), bf.estimate_template(reads, aligner=a, order="diverse"))
            self.assertEqual(g.paths(), paths)
            evidence = g.consensus_evidence()
            new = g.add(a, b"\xffX")
            self.assertEqual(g.paths(), paths + [new.read_path])
            with self.assertRaisesRegex(RuntimeError, "changed"):
                g.consensus_from_walk(chosen.walk, evidence=evidence)

    def test_observation_order_is_not_rewritten_by_selection(self):
        a = bf.GraphAligner(2, 2, 1)
        reads = ["AAC", "ABCC", "CABC"]
        g = bf.PoaGraph.from_reads(reads, a, order="diverse")
        self.assertEqual(g.consensus().sequence, b"ABCC")
        self.assertEqual(fields(g.consensus(method="robust")), (b"ABC", [1, 7, 4], [2, 1, 1, 3], 7))
        self.assertEqual(g.estimate_template(), b"ABC")
        self.assertEqual(bf.PoaGraph.from_reads(reads, a, order="input").paths(),
                         bf.PoaGraph.from_reads(reads, a).paths())
        self.assertEqual(bf.estimate_template(reads, order="diverse"),
                         bf.PoaGraph.from_reads(reads, bf.GraphAligner(2, 5, 1),
                                                order="diverse").estimate_template())

    def test_batch_is_bounded_and_does_not_lock_the_iterator(self):
        a = bf.GraphAligner(2, 2, 1)
        bad = bf.GraphAligner(1, sys.maxsize * 2 + 1, 1)
        error = RuntimeError("from iterator")

        def source():
            yield b"AB"
            self.assertEqual(bf.estimate_template([b"CD"], aligner=a, order="diverse"), b"CD")
            raise error

        def stop():
            yield from itertools.repeat(b"", 513)
            raise AssertionError("over-read")

        for build in (lambda r, x, order: bf.PoaGraph.from_reads(r, x, order=order),
                      lambda r, x, order: bf.estimate_template(r, aligner=x, order=order)):
            it = source()
            with self.assertRaisesRegex(ValueError, "order"):
                build(it, a, "unknown")
            self.assertEqual(next(it), b"AB")
            with self.assertRaises(RuntimeError) as caught:
                build(source(), a, "diverse")
            self.assertIs(caught.exception, error)
            with self.assertRaises(ValueError):
                build([], a, "diverse")
            with self.assertRaisesRegex(OverflowError, "512"):
                build(stop(), a, "diverse")
            with self.assertRaisesRegex(OverflowError, "18432"):
                build(["x" * 18433], a, "diverse")
            with self.assertRaisesRegex(OverflowError, "131072"):
                build([b"y" * 16384] * 8 + [b"x"], a, "diverse")
            with self.assertRaises(OverflowError):
                build(["AA", ""], bad, "diverse")
        with self.assertRaises(TypeError):
            bf.PoaGraph.from_reads(["AB"], a, "diverse")
        self.assertEqual(len(bf.PoaGraph.from_reads([b""] * 513, a).paths()), 513)


class TemplateWorkerTests(unittest.TestCase):
    @staticmethod
    def reads():
        rows = []
        for k in range(13):
            r = bytearray(b"0120133021" * 17)
            r.pop(11 * k)
            r[5 * k] = ord("0")
            if k % 3:
                r.insert(3 * k, ord("1"))
            rows.append(bytes(r))
        return rows

    def test_same_result_under_contention(self):
        reads = self.reads()
        a = bf.GraphAligner(2, 2, 1)
        for order in ["input", "diverse"]:
            g = bf.PoaGraph.from_reads(reads, a, order=order)
            expected = g.estimate_template(), fields(g.consensus(method="robust"))
            paths = g.paths()

            def compute(n):
                guess = bf.estimate_template(iter(reads), aligner=a, order=order, threads=n)
                self.assertEqual(g.estimate_template(threads=n), guess)
                return guess, fields(g.consensus(method="robust", threads=n))

            with ThreadPoolExecutor(max_workers=3) as workers:
                results = list(workers.map(compute, [1, 3, 4, 9, None]))
            self.assertEqual(results, [expected] * len(results))
            self.assertEqual(g.paths(), paths)
            g.add(a, b"")
            self.assertEqual(g.estimate_template(threads=2), g.estimate_template())

    def test_worker_validation_and_limits(self):
        g = graph([b"a", b"b"])
        for n, error in [
            (True, TypeError), ("4", TypeError), (1.5, TypeError),
            (0, ValueError), (-1, OverflowError), (1 << 128, OverflowError),
        ]:
            it = iter([b"a"])
            with self.assertRaises(error):
                bf.estimate_template(it, threads=n)
            self.assertEqual(next(it), b"a")
            with self.assertRaises(error):
                g.estimate_template(threads=n)
            with self.assertRaises(error):
                g.consensus(method="robust", threads=n)
        for name in ("incoming", "heaviest_path", "weighted"):
            with self.assertRaisesRegex(ValueError, "threads"):
                g.consensus(method=name, threads=2)
        with self.assertRaisesRegex(ValueError, "weight"):
            g.consensus(method="robust", threads=3, edge_weight=1)
        with self.assertRaisesRegex(OverflowError, "512"):
            bf.estimate_template([b""] * 513, threads=3)
        excess = graph([b""] * 513)
        with self.assertRaisesRegex(OverflowError, "512"):
            excess.estimate_template(threads=3)
        with self.assertRaisesRegex(OverflowError, "512"):
            excess.consensus(method="robust", threads=3)
