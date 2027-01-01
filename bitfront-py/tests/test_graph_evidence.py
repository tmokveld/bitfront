"""The fixed-target view, checked replay and support across Python iteration."""

import gc
import json
import os
import subprocess
import sys
import unittest
import weakref
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import bitfront as bf

FILES = Path(__file__).resolve().parents[2] / "tests" / "fixtures" / "graph"
CLI = os.environ.get("BITFRONT_CLI")
READS = (FILES / "evidence.fa").read_bytes().splitlines()[1::2]
FILTERS = ["canonical", "exclude_strand_ties", "exclude_walk_ties", "exclude_ties"]


def graph(name):
    return bf.Dag.from_gfa((FILES / (name + ".gfa")).read_bytes())


def chain(data):
    b = bf.DagBuilder()
    b.sequence(data)
    return b.build()


def signature(h):
    if h is None:
        return None
    return (h.strand, h.score, h.query, h.oriented_query, h.start_cut, h.end_cut, h.walk, h.runs, h.cigar)


def report(h):
    return (signature(h.winner), signature(h.alternative), h.policy, h.status, h.tied, h.margin, h.strands)


def counts(c):
    return c.totals, c.vertices(), c.edges()


def interpret(dag, hits):
    """Read the script and oriented bases, independent of the native table."""
    labels = dict(dag.nodes())
    rows = {node: Counter() for node in labels}
    edges = {(a, b): 0 for a, b in dag.edges() if a in rows and b in rows}
    for query, h in hits:
        q = h.oriented_slice(query)
        if not any(op in "=X" for op, _ in h.runs):
            continue
        pos = i = 0
        prev = None
        for op, n in h.runs:
            for _ in range(n):
                if op != "I":
                    uid = h.walk[i]
                    if prev is not None:
                        edges[prev, uid] += 1
                    if op != "D":
                        assert (labels[uid] == q[pos]) == (op == "=")
                    rows[uid][op] += 1
                    i += 1
                    prev = uid
                if op != "D":
                    pos += 1
        assert (pos, i) == (len(q), len(h.walk))
    return (sorted((v, c["="], c["X"], c["D"]) for v, c in rows.items()),
            sorted((a, b, n) for (a, b), n in edges.items()))


class FixedEvidence(unittest.TestCase):
    def setUp(self):
        self.dag = graph("branch")
        self.cost = bf.GraphAligner(2, 5, 1)
        self.view = self.cost.evidence(self.dag, mode="infix", strand="both")
        self.bounded = self.cost.evidence(self.dag, mode="infix", strand="both", max_score=0)

    def test_scores_retain_outcomes_and_placements(self):
        self.assertIs(self.view.target, self.dag)
        self.assertEqual((self.view.strand, self.view.bound, self.bounded.bound), ("both", None, 0))
        for q, f, r, sign in [(b"GGAC", 0, 4, "+"), (b"GTCC", 4, 0, "-"), (b"ACT", 0, 0, "+")]:
            a, b = self.view.score(q), self.view.align(q)
            self.assertEqual(a.strands, b.strands)
            self.assertEqual((a.winner.strand, b.winner.strand, a.winner.score), (sign, sign, 0))
            s = a.strands
            self.assertEqual((s.forward_score, s.reverse_score, s.tied, s.margin), (f, r, f == r, abs(f-r)))
            s = self.bounded.score(q).strands
            self.assertEqual((s.forward_status, s.reverse_status), ("miss" if f else "hit", "miss" if r else "hit"))
            self.assertEqual((s.tied, s.margin), (f == r, 0 if f == r else None))
        for result in [self.bounded.score("AAAA"), self.bounded.align("AAAA"),
                       self.bounded.alternatives("AAAA", strand_evidence=True)]:
            self.assertIsNone(result.winner)
            s = result.strands
            self.assertEqual((s.policy, s.forward_status, s.reverse_status), ("both", "miss", "miss"))
            self.assertEqual((s.forward_score, s.reverse_score, s.tied, s.margin), (None,) * 4)
        for strand in ["forward", "reverse"]:
            s = self.cost.evidence(self.dag, strand=strand).score("ACT").strands
            self.assertEqual(s.policy, strand)
            self.assertEqual((s.tied, s.margin), (None, None))
            self.assertEqual(s.forward_status if strand == "reverse" else s.reverse_status, "not_requested")

    def test_walk_identity_and_inclusive_bounds(self):
        a = self.cost
        pal = a.evidence(chain("ACGT"), strand="both").alternatives("ACGT", strand_evidence=True)
        self.assertTrue(pal.strands.tied)
        self.assertEqual((pal.status, pal.tied, pal.alternative, pal.margin), ("absent", False, None, None))
        overlap = a.evidence(chain("ACG"), strand="both", free_ends=(1, 0, 0, 0), max_score=0)
        out = overlap.alternatives("ACGT", strand_evidence=True)
        self.assertEqual((out.winner.strand, out.strands.forward_status, out.status), ("-", "miss", "miss"))
        self.assertEqual(out.winner.query, (1, 4))
        both = a.evidence(graph("parallel"), strand="both").alternatives("ACT", strand_evidence=True)
        self.assertEqual((both.strands.margin, both.margin, both.tied), (2, 0, True))
        self.assertEqual((both.winner.walk, both.alternative.walk), ([1, 2, 4], [1, 3, 4]))
        self.assertEqual((both.winner.strand, both.alternative.strand), ("+", "+"))
        mixed = bf.Dag.from_gfa((FILES / "parallel.gfa").read_bytes().replace(b"S\td\tC", b"S\td\tG"))
        result = a.evidence(mixed).alternatives_many(["ACT"] * 4, bounds=[1, 2, None, bf.Dag.SINK])
        self.assertEqual([(r.status, r.margin) for r in result],
                         [("miss", None), ("hit", 2), ("hit", 2), ("hit", 2)])
        self.assertTrue(all(r.strands is None for r in result))
        self.assertEqual(a.evidence(chain("AA")).alternatives("A").status, "absent")
        self.assertTrue(a.evidence(chain("AA"), mode="infix").alternatives("A").tied)
        self.assertEqual(self.bounded.alternatives("AAAA").status, "no_hit")

    def test_scalar_list_and_iter_match_ordinary_calls(self):
        queries = [b"", b"a", b"R", b"TTTGTCCA", b"AC", b"GATTACA", b"ACT", b"GTCC", b"NN"]
        for lines in [None, (7, 1)]:
            cost = bf.GraphAligner(3, 1, 3, second_gap=lines)
            local = bf.GraphLocalAligner(4, 3, 1, 3, second_gap=lines)
            for worker, opts, key in [(cost, {}, "max_score"), (cost, {"mode": "prefix"}, "max_score"),
                    (cost, {"mode": "infix"}, "max_score"),
                    (cost, {"free_ends": (1, 0, 0, 2)}, "max_score"), (local, {}, "min_score")]:
                for strand in ["forward", "reverse", "both"]:
                    options = dict(opts, strand=strand)
                    view = worker.evidence(self.dag, **options)
                    reads = queries[1:] if "free_ends" in opts else queries
                    bounds = [None, 0, 3, 10, None, 14, 0, None, bf.Dag.SINK][-len(reads):]
                    want = []
                    for q, k in zip(reads, bounds):
                        params = options if k is None else {**options, key: k}
                        ref = worker.align(q, self.dag, **params)
                        fixed = worker.evidence(self.dag, **params)
                        s = fixed.score(q)
                        row = fixed.alternatives(q, strand_evidence=True)
                        self.assertEqual(s.strands, row.strands)
                        self.assertEqual(signature(row.winner), signature(ref))
                        self.assertEqual(s.winner, worker.score(q, self.dag, **params))
                        if row.alternative:
                            self.assertNotEqual(row.winner.walk, row.alternative.walk)
                            self.dag.replay(q, row.alternative)
                            self.assertEqual(row.margin, abs(row.winner.score-row.alternative.score))
                        want.append(report(row))
                    for method in [view.alternatives_iter, view.alternatives_many]:
                        hits = method(iter(reads), bounds=iter(bounds), batch_size=3, batch_bytes=5, strand_evidence=True)
                        self.assertEqual(list(map(report, hits)), want)
                    for method in [view.align_iter, view.align_many]:
                        hits = method(iter(reads), bounds=iter(bounds), batch_size=3, batch_bytes=5)
                        self.assertEqual([(signature(h.winner), h.strands) for h in hits],
                                         [(h[0], h[-1]) for h in want])
                    for method in [view.score_iter, view.score_many]:
                        self.assertEqual([h.strands for h in method(reads, bounds=bounds)], [h[-1] for h in want])

    def test_support_direct_and_checked_by_policy(self):
        results = self.bounded.alternatives_many(READS, strand_evidence=True)
        for name in FILTERS:
            skip = int(name != "canonical")
            table = self.bounded.support(filter=name)
            self.assertEqual((table.target, table.strand, table.filter), (self.dag, "both", name))
            table.align_many(iter(READS), batch_size=3)
            totals = table.totals
            self.assertEqual((totals.reads, totals.accepted, totals.misses, totals.excluded, totals.unpaired,
                              totals.visits, totals.traversals), (4, 3-skip, 1, skip, 0, 11-3*skip, 8-2*skip))
            self.assertEqual(totals.strand_ties, 1 if name in (FILTERS[1], FILTERS[3]) else None)
            self.assertEqual(totals.walk_ties, 1 if name in FILTERS[2:] else None)
            self.assertEqual(table.vertices()[:2], [(1, 3-skip, 0, 0), (2, 0, 0, 0)])
            allowed = [(q, r.winner) for q, r in zip(READS, results) if r.winner and not (skip and r.tied)]
            self.assertEqual(counts(table)[1:], interpret(self.dag, allowed))
            ref = counts(table)
            table.clear()
            self.assertEqual((table.totals.reads, totals.reads), (0, 4))
            table.observe_many(zip(READS, results))
            self.assertEqual(counts(table), ref)
            table.clear()
            table.align_many(reversed(READS), batch_size=1, batch_bytes=1)
            self.assertEqual(counts(table), ref)
            table.clear()
            other = self.bounded.support(filter=name)
            for dest, q in zip([table, other] * 2, READS):
                dest.align(q)
            table.merge(other)
            self.assertEqual(counts(table), ref)

    def test_checked_failure_never_changes_counters(self):
        table = self.bounded.support(filter="exclude_ties")
        table.align("GGAC")
        old = counts(table)
        for q, record in [("AAAA", None), ("ACT", self.bounded.align("ACT")),
                          ("ACT", self.bounded.alternatives("ACT")),
                          ("AAA", self.bounded.alternatives("ACT", strand_evidence=True)),
                          ("GTCC", self.cost.evidence(self.dag, strand="reverse").alternatives("GTCC", strand_evidence=True))]:
            with self.assertRaises(ValueError):
                table.observe(q, record)
            self.assertEqual(counts(table), old)
        with self.assertRaises(TypeError):
            table.observe("ACT", self.bounded.score("ACT"))
        with self.assertRaises(ValueError):
            self.cost.evidence(self.dag).support(filter="exclude_strand_ties")
        with self.assertRaises(ValueError):
            self.view.support(filter="any")
        for other in [table, self.view.support(), self.cost.evidence(graph("branch"), strand="both").support(filter="exclude_ties")]:
            with self.assertRaises(ValueError):
                table.merge(other)
            self.assertEqual(counts(table), old)
        t = self.view.support()
        hit = self.cost.align("GTCC", self.dag, mode="infix", strand="both")
        with self.assertRaisesRegex(ValueError, "item 1"):
            t.observe_many([("GTCC", hit), ("AAA", hit), ("GTCC", hit)])
        self.assertEqual(t.totals.reads, 1)
        with self.assertRaises(bf.GraphFormatError):
            self.dag.replay("AAA", hit)
        t.observe("GTCC", hit)
        self.assertEqual(t.totals.reads, 2)

    def test_reverse_edits_sparse_ids_arbitrary_bytes_and_zero(self):
        for text, query, cigar in [(b"GGAC", "GATCC", "3=1I1="), (b"GGATC", "GTCC", "3=1D1=")]:
            ids = [bf.Dag.SINK-3, 8, 4, 7, 2][:len(text)]
            dag = bf.Dag(zip(ids, text), zip([0] + ids, ids + [bf.Dag.SINK]))
            view = self.cost.evidence(dag, strand="both")
            row = view.align(query)
            self.assertEqual((row.winner.strand, row.winner.cigar), ("-", cigar))
            table = view.support()
            table.observe(query, row)
            self.assertEqual(counts(table)[1:], interpret(dag, [(query, row.winner)]))
        data = bytes(range(256))
        view = self.cost.evidence(chain(data))
        self.assertEqual(view.alternatives(data).winner.score, 0)
        local = bf.GraphLocalAligner().evidence(chain("TT"), strand="both")
        row = local.alternatives("NN", strand_evidence=True)
        self.assertEqual((row.winner.score, row.status, row.strands.tied), (0, "absent", True))
        table = local.support(filter="exclude_ties")
        table.observe("NN", row)
        self.assertEqual((table.totals.unpaired, table.totals.excluded, table.totals.strand_ties), (1, 0, 1))
        self.assertTrue(all(not any(v[1:]) for v in table.vertices()))

    def test_errors_prefix_bounds_and_reuse(self):
        def broken():
            yield from ["GTCC", "NN", "GAU"]
            raise AssertionError("later error")
        for method in [self.bounded.score_iter, self.bounded.align_iter, self.bounded.alternatives_iter]:
            with self.assertRaisesRegex(ValueError, "shared threshold"):
                method([], bounds=[])
            for size in [1, 2, 5]:
                out = method(broken(), batch_size=size)
                self.assertEqual(next(out).winner.strand, "-")
                self.assertIsNone(next(out).winner)
                with self.assertRaisesRegex(ValueError, "item 2: invalid DNA byte 0x55 at query offset 2"):
                    next(out)
                self.assertEqual(list(out), [])
        for name in FILTERS:
            table = self.view.support(filter=name)
            with self.assertRaisesRegex(ValueError, "item 2: invalid DNA"):
                table.align_many(broken())
            self.assertEqual(table.totals.reads, 2)
            with self.assertRaisesRegex(ValueError, "item 1: missing bound"):
                table.align_many(READS, bounds=[0])
            with self.assertRaisesRegex(ValueError, "item 1: extra bound"):
                table.align_many(["ACT"], bounds=[0, 0])
            self.assertEqual(table.totals.reads, 4)
            table.align("GGAC")
            self.assertEqual(table.totals.reads, 5)
        top = bf.Dag.SINK
        v = bf.GraphAligner(top, top, 1).evidence(chain("AA"), strand="both")
        for method in [v.score_iter, v.align_iter, v.alternatives_iter]:
            it = method(["AA", "AA"], bounds=[top, None])
            self.assertEqual(next(it).winner.score, 0)
            with self.assertRaisesRegex(OverflowError, "item 1"):
                next(it)
        self.assertEqual(v.score_many(["AA"], bounds=[top])[0].strands.reverse_status, "miss")

    @unittest.skipUnless(
        sys.platform == "linux" and os.access("/proc/self/statm", os.R_OK),
        "requires Linux address-space limits and readable /proc/self/statm",
    )
    def test_competitor_storage_failure_preserves_the_prefix(self):
        # The exact primary fits easily. An unrelated long arm makes the
        # second search need over 200 MiB even at four bytes per price.
        subprocess.run([sys.executable, "-c", """
import resource
import bitfront as bf

read = b"ACGT" * 1024
builder = bf.DagBuilder()
builder.sequence(read)
builder.sequence(b"G" * 65536)
graph = builder.build()
view = bf.GraphAligner(2, 5, 1).evidence(graph, max_score=0)
table = view.support(filter="exclude_walk_ties")
assert view.align(read).winner.score == 0
assert view.alternatives(b"N").status == "no_hit"
table.align_many([b"N", b"N"])
table.clear()
soft, hard = resource.getrlimit(resource.RLIMIT_AS)
with open("/proc/self/statm") as f:
    mapped = int(f.read().split()[0]) * resource.getpagesize()
limit = mapped + (64 << 20)
if soft != resource.RLIM_INFINITY:
    limit = min(limit, soft)
resource.setrlimit(resource.RLIMIT_AS, (limit, hard))
assert view.align(read).winner.score == 0
queries = [b"N", read, b"N"]
rows = view.alternatives_iter(queries)
assert next(rows).status == "no_hit"
for call in (lambda: next(rows), lambda: table.align_many(queries)):
    try:
        call()
    except OverflowError as exc:
        assert "item 1" in str(exc) and "buffers" in str(exc), exc
    else:
        raise AssertionError("failed second search reported a result")
assert list(rows) == []
assert table.totals.reads == table.totals.misses == 1
assert table.totals.visits == table.totals.walk_ties == 0
table.align(b"N")
assert table.totals.reads == table.totals.misses == 2
assert view.align(read).winner.score == 0
"""], env={**os.environ, "RAYON_NUM_THREADS": "1"}, check=True)

    def test_pull_limits_freeze_cancellation_gc_and_threads(self):
        growing = bf.PoaGraph("GGAC")
        view = self.cost.evidence(growing, strand="both", max_score=0)
        growing.add(self.cost, "AAAA")
        self.assertIsNone(view.align("AAAA").winner)
        pulls = []

        def consume_prefix():
            def source():
                for q in ["GTCC", "AAAA", "ACT"]:
                    pulls.append(q)
                    with self.assertRaisesRegex(RuntimeError, "already running"):
                        next(stream)
                    yield q
            gen = source()
            weak = weakref.ref(gen)
            stream = view.alternatives_iter(gen, batch_size=10, batch_bytes=5)
            self.assertEqual(pulls, [])
            self.assertEqual(next(stream).winner.strand, "-")
            del gen
            return weak
        weak = consume_prefix()
        gc.collect()
        self.assertIsNone(weak())
        self.assertEqual(pulls, ["GTCC", "AAAA"])
        table = view.support()

        def source():
            for _ in range(12):
                _ = table.totals  # Re-enter while an input iterator is active.
                yield "GTCC"
        table.align_many(source(), batch_size=2)
        with ThreadPoolExecutor(max_workers=4) as pool:
            list(pool.map(table.align, ["GTCC"] * 30))
            self.assertTrue(all(h.winner.strand == "-" for h in pool.map(view.alternatives, ["GTCC"] * 30)))
        self.assertEqual(table.totals.accepted, 42)

    @unittest.skipUnless(CLI, "needs a local CLI")
    def test_all_cli_fields_and_aggregates(self):
        def run(cmd, *args):
            proc = subprocess.run([CLI, "graph", cmd, FILES / "branch.gfa", FILES / "evidence.fa",
                                   "--strand", "both", "--mode", "infix", "-k0", "--output-format", "jsonl", *args],
                                  capture_output=True, check=True)
            return list(map(json.loads, proc.stdout.splitlines()))
        rows = run("align", "--strand-evidence", "--alternative")
        for d, r in zip(rows, self.bounded.alternatives_iter(READS, strand_evidence=True), strict=True):
            for key in ["forward_status", "forward_score", "reverse_status", "reverse_score"]:
                self.assertEqual(d[key], getattr(r.strands, key))
            for key in ["tied", "margin"]:
                self.assertEqual(d["strand_" + key], getattr(r.strands, key))
                self.assertEqual(d["walk_" + key], getattr(r, key))
            self.assertEqual(d["alternative_status"], r.status)
            for prefix, h in [("", r.winner), ("alternative_", r.alternative)]:
                for key in ["score", "strand", "start_cut", "end_cut", "walk", "cigar"]:
                    self.assertEqual(d[prefix+key], h and getattr(h, key))
                self.assertEqual((d[prefix+"query_start"], d[prefix+"query_end"]), h.query if h else (None, None))
        for name in FILTERS:
            t = self.bounded.support(filter=name)
            t.align_many(READS)
            summary, *rest = run("support", "--filter", name.replace("_", "-"))
            for key in "reads accepted misses unpaired excluded visits traversals strand_ties walk_ties".split():
                self.assertEqual(summary[key], getattr(t.totals, key))
            self.assertEqual([tuple(d[k] for k in ("id", "matches", "mismatches", "deletions"))
                              for d in rest if d["type"] == "vertex"], t.vertices())
            self.assertEqual([(d["from"], d["to"], d["traversals"]) for d in rest if d["type"] == "edge"], t.edges())
