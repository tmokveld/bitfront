"""Set BITFRONT_CLI to a matching executable to test both directions."""

import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

import bitfront as bf


ROOT = Path(__file__).resolve().parents[2]
FILES = ROOT / "tests" / "fixtures" / "graph"
CLI = os.environ.get("BITFRONT_CLI")


def run(*args, data=b""):
    result = subprocess.run([CLI, *args], input=data, capture_output=True, check=True)
    if result.stderr:
        raise AssertionError(result.stderr)
    return result.stdout


def placements(data):
    for line in data.splitlines():
        row = json.loads(line)
        if row["status"] == "miss":
            yield None
        else:
            yield (row["score"], (row["query_start"], row["query_end"]),
                   row["start_cut"], row["end_cut"], row["walk"], row["cigar"])


def fields(hit):
    return hit and (hit.score, hit.query, hit.start_cut, hit.end_cut, hit.walk, hit.cigar)


@unittest.skipUnless(CLI, "set BITFRONT_CLI to exercise the matching executable")
class InstalledInteropTests(unittest.TestCase):
    def test_selection_on_the_same_order(self):
        for reads in [[b"A"] * 3 + [b"BCD"] * 2, [b"AC", b"AGC", b"AC"], [b"AAA", b"AA", b"AAAA"],
                      [b"AXXC"] * 2 + [b"AXXE"] * 2 + [b"BXXD"] * 3,
                      [b"\xff-", b"A\x00", b"\xff-"]]:
            g = bf.PoaGraph.from_reads(reads, bf.GraphAligner(2, 5, 1))
            for method, settings in [
                ("incoming", {}), ("heaviest_path", {}), ("weighted", {}), ("robust", {}),
                ("weighted", dict(edge_weight=-1, node_weight=2, min_edge_support=1)),
            ]:
                opts = [arg for k, v in settings.items()
                        for arg in ("--" + k.replace("_", "-"), str(v))]
                c = g.consensus(method=method, **settings)
                for threads in ["1", "4"]:
                    row = json.loads(run("consensus", "-", "--method", method, *opts,
                                         "--output-format", "json", "-j", threads,
                                         data=b"\n".join(reads) + b"\n"))
                    text = (bytes.fromhex(row["sequence_hex"]) if row["sequence"] is None
                            else row["sequence"].encode())
                    self.assertEqual((text, row["walk"], row["edge_support"], row["total_support"]),
                                     (c.sequence, c.walk, c.edge_support, c.total_support))

    def test_fastq_to_poa_to_independent_placements(self):
        a = bf.GraphAligner(2, 5, 1)
        reads = (FILES / "reads.fq").read_bytes().splitlines()[1::4]
        g = bf.PoaGraph.from_reads(reads, a)
        queries = (FILES / "frozen.fa").read_bytes().splitlines()[1::2]
        expected = list(map(fields, a.align_many(queries, g)))
        with tempfile.TemporaryDirectory() as directory:
            graph = Path(directory) / "target.bfg"
            msa = graph.with_suffix(".fa")
            paths = graph.with_suffix(".jsonl")
            result = run("consensus", FILES / "reads.fq", "--msa-out", msa,
                         "--graph-out", graph, "--paths-out", paths)
            self.assertEqual(result, b">consensus\nAC\n")
            self.assertEqual(msa.read_bytes().splitlines()[1::2], [b"A-C", b"AGC", b"A-C"])
            self.assertEqual([json.loads(x)["path"] for x in paths.read_bytes().splitlines()],
                             g.paths())
            self.assertEqual(graph.read_bytes(), g.snapshot().to_snapshot())
            with graph.open("rb") as source:
                loaded = bf.Dag.read(source)
            self.assertEqual(list(map(fields, a.align_iter(queries, loaded))), expected)
            for threads in ["1", "4"]:
                data = run("graph", "align", "-", FILES / "frozen.fa", "-j", threads,
                           "--output-format", "jsonl", data=g.snapshot().to_snapshot())
                self.assertEqual(list(placements(data)), expected)

    def test_preserve_gfa_mapping_and_compare_all_modes(self):
        gfa = FILES / "branch.gfa"
        inp = gfa.read_bytes() + b"P\tchosen\tleft+,g+,right+\t*\n"
        snapshot = run("graph", "convert", "-", "--output-format", "snapshot", data=inp)
        t = bf.Dag.from_gfa(inp)
        self.assertEqual(t.to_snapshot(), snapshot)
        self.assertEqual(bf.Dag.from_snapshot(snapshot).paths(),
                         [("chosen", ["left", "g", "right"])])
        self.assertEqual(run("graph", "convert", "-", "--output-format", "gfa",
                             data=t.to_snapshot()).decode(), t.to_gfa())
        queries = (FILES / "queries.fa").read_bytes().splitlines()[1::2]
        a = bf.GraphAligner(2, 5, 1)
        hits = a.align_many(queries, t, mode="infix", max_score=0)
        lines = "".join(t.gaf(name, query, hit) or "" for name, query, hit in
                        zip(["same", "same", "other"], queries, hits, strict=True))
        self.assertEqual(run("graph", "align", "-", FILES / "queries.fa", "--mode", "infix",
                             "-k0", "--output-format", "gaf", data=snapshot).decode(), lines)
        a = bf.GraphAligner(3, 1, 3, second_gap=(4, 1))
        local = bf.GraphLocalAligner(4, 3, 1, 3, second_gap=(4, 1))
        for worker, options, args in [
            (a, {}, []),
            (a, dict(mode="prefix"), ["--mode", "prefix"]),
            (a, dict(mode="infix", max_score=0), ["--mode", "infix", "-k0"]),
            (a, dict(free_ends=(1, 1, 1, 1)), ["--free-ends", "1,1,1,1"]),
            (local, dict(min_score=1), ["--mode", "local", "--match", "4", "--min-score", "1"]),
        ]:
            data = run("graph", "align", "-", FILES / "queries.fa", "--output-format",
                       "jsonl", "--two-piece", "3,1,3,4,1", *args, data=t.to_snapshot())
            expected = [fields(worker.align(q, t, **options)) for q in queries]
            self.assertEqual(list(placements(data)), expected)

    def test_unmapped_sparse_ids_do_not_pass_through_json_floats(self):
        large = 2**53 + 7 if bf.Dag.SINK > 2**53 else 93
        t = bf.Dag([(large, 0), (2, 255)],
                   [(0, large), (large, 2), (2, bf.Dag.SINK), (0, bf.Dag.SINK)])
        snapshot = t.to_snapshot()
        self.assertEqual(run("graph", "convert", "-", "--output-format", "snapshot",
                             data=snapshot), snapshot)
        with tempfile.TemporaryDirectory() as directory:
            f = Path(directory) / "graph.bfg"
            with f.open("wb") as out:
                t.write_snapshot(out)
            data = run("graph", "align", f, "-", "--output-format", "jsonl",
                       data=b"\0\xff\n\n")
            self.assertEqual(list(placements(data)), [
                (0, (0, 2), 0, 2, [large, 2], "2="),
                (0, (0, 0), 0, 0, [], ""),
            ])
