"""Use the same small forward graph and read files as the Rust callers."""

import io
from pathlib import Path
import struct
import unittest

import bitfront as bf


FIXTURES = Path(__file__).resolve().parents[2] / "tests" / "fixtures" / "graph"
BRANCH = (FIXTURES / "branch.gfa").read_bytes()


class ShortFile(io.BytesIO):
    def read(self, size):
        assert 0 < size <= 65536
        return super().read(min(size, 3))

    def write(self, data):
        return super().write(data[:5])


class GraphIOTests(unittest.TestCase):
    def test_mapped_placements_and_streaming(self):
        data = b"P\ttrack\tleft+,c+,right+\t*\n" + BRANCH
        target = bf.Dag.read(ShortFile(data))
        self.assertEqual(target.paths(), [("track", ["left", "c", "right"])])
        self.assertEqual(target.segments(),
                         [("c", 1, 2), ("g", 2, 3), ("left", 3, 6), ("right", 6, 9)])
        for name, first, end in target.segments():
            for i in range(first, end):
                self.assertEqual(target.id_at(name, i - first), i)
                self.assertEqual(target.coordinate(i), (name, i - first))
            self.assertIsNone(target.id_at(name, end - first))
        self.assertIsNone(target.coordinate(0))
        self.assertIsNone(target.id_at("unknown", 1))
        bfg = target.to_snapshot()
        gfa = target.to_gfa()
        self.assertEqual(bf.Dag.from_gfa(gfa).to_snapshot(), bfg)
        for fmt, content in (("gfa", gfa.encode()), ("snapshot", bfg)):
            out = ShortFile()
            getattr(target, "write_" + fmt)(out)
            self.assertEqual(out.getvalue(), content)
            for override in ("auto", fmt):
                out.seek(0)
                other = bf.Dag.read(out, format=override)
                self.assertEqual(other.to_snapshot(), bfg)
                self.assertEqual(other.to_gfa(), gfa)
                self.assertEqual(other.paths(), target.paths())

        a = bf.GraphAligner(2, 5, 1)
        queries = (FIXTURES / "queries.fa").read_bytes().splitlines()[1::2]
        for dag in [target, bf.Dag.from_snapshot(bfg), bf.Dag.from_gfa(data)]:
            h, k, miss = a.align_many(queries, dag, mode="infix", max_score=0)
            self.assertEqual((h.start_cut, h.end_cut, h.walk), (4, 6, [5, 1, 6]))
            self.assertEqual(k.walk, [5, 2, 6])
            self.assertIsNone(miss)
            expected = ("q%20%25\t3\t0\t3\t+\t>left>c>right\t7\t2\t5\t3\t3\t255"
                        "\tcg:Z:3=\tNM:i:0\n")
            self.assertEqual(dag.gaf("q %", "ACT", h), expected)
            self.assertIsNone(dag.gaf("z", "ZZZ", miss))
            self.assertIsNone(dag.gaf("e", "", a.align("", dag)))
            out = ShortFile()
            self.assertTrue(dag.write_gaf(out, "q %", b"ACT", h))
            self.assertFalse(dag.write_gaf(out, "z", "ZZZ", miss))
            self.assertEqual(out.getvalue(), expected.encode())
            with self.assertRaises(bf.GraphFormatError):
                dag.gaf("q", "AGT", h)

    def test_snapshot_from_independent_writer(self):
        sink = 2**64 - 1
        # Two literal bytes with descending sparse IDs and an empty alternative.
        blob = (struct.pack("<4sHH4Q", b"\x89BFG", 1, 0, 2, 4, 0, 0)
                + struct.pack("<QBQB", 7, 255, 93, 0)
                + struct.pack("<8Q", 0, 93, 0, sink, 7, sink, 93, 7))
        target = bf.Dag.from_snapshot(blob)
        self.assertEqual(target.nodes(), [(93, 0), (7, 255)])
        self.assertEqual(target.segments(), [])
        self.assertEqual(target.paths(), [])
        self.assertEqual(target.to_snapshot(), blob)
        with self.assertRaisesRegex(bf.GraphFormatError, "snapshot"):
            target.to_gfa()
        a = bf.GraphAligner(2, 5, 1)
        self.assertEqual(a.score_many([b"", b"\0\xff"], target), [0, 0])
        self.assertEqual(a.align(b"\0\xff", target).walk, [93, 7])

    def test_poa_exports_distinguish_paths_from_previous_walks(self):
        a = bf.GraphAligner(2, 5, 1)
        x, y, z = (FIXTURES / "reads.fq").read_bytes().splitlines()[1::4]
        g = bf.PoaGraph(x)
        added = g.add(a, y)
        self.assertEqual(added.alignment.walk, [1, 2])
        self.assertEqual(added.read_path, [1, 3, 2])
        g.add(a, z)
        self.assertEqual(g.consensus().sequence, b"AC")
        self.assertEqual(list(g.msa()), [[65, None, 67], [65, 71, 67], [65, None, 67]])
        mapped = bf.Dag.from_gfa(g.to_gfa())
        self.assertEqual(mapped.paths(), [
            (f"read{i}", [f"v{v}" for v in path]) for i, path in enumerate(g.paths())])
        wire = (FIXTURES / "reads.bfg").read_bytes()
        self.assertEqual(g.snapshot().to_snapshot(), wire)
        frozen = bf.Dag.from_snapshot(wire)
        self.assertEqual(frozen.paths(), [])
        self.assertEqual(a.score_many([x, y, z], frozen), [0, 0, 0])
        self.assertEqual(frozen.edges(), mapped.edges())
        with self.assertRaises(bf.GraphFormatError):
            bf.PoaGraph(b"").to_gfa()

    def test_progressive_export_allows_callback_reentry(self):
        a = bf.GraphAligner(2, 5, 1)
        g = bf.PoaGraph("AC")

        class DuringWrite(io.BytesIO):
            def write(self, data):
                g.add(a, "AGC")
                return super().write(data)

        out = DuringWrite()
        g.write_gfa(out)
        self.assertEqual(bf.Dag.from_gfa(out.getvalue()).paths(), [("read0", ["v1", "v2"])])
        self.assertEqual(len(g.paths()), 2)

    def test_multibuffer_export_preserves_the_original_path_prefix(self):
        a = bf.GraphAligner(2, 5, 1)
        g = bf.PoaGraph.from_reads(["ACGT" * 100] * 12, a)
        before = g.to_gfa().encode()

        class ChangeDuringHeader(io.BytesIO):
            def write(self, data):
                if not self.tell():
                    # Change representability before the first path is fetched.
                    self.first = data
                    g.add(a, b"")
                return super().write(data[:137])

        out = ChangeDuringHeader()
        g.write_gfa(out)
        self.assertNotIn(b"\nP\t", out.first)
        self.assertEqual(out.getvalue(), before)
        self.assertEqual(len(bf.Dag.from_gfa(before).paths()), 12)
        self.assertEqual(len(g.paths()), 13)
        with self.assertRaisesRegex(bf.GraphFormatError, "snapshot"):
            g.to_gfa()

    def test_snapshot_cycle_has_a_zero_based_node_record(self):
        wire = bytearray((FIXTURES / "reads.bfg").read_bytes())
        struct.pack_into("<Q", wire, len(wire) - 8, 3)  # Last edge (3, 2) becomes (3, 3).
        with self.assertRaisesRegex(bf.GraphFormatError, "cycle through vertex 3") as err:
            bf.Dag.read(ShortFile(wire))
        e = err.exception
        self.assertEqual((e.line, e.field, e.section, e.record), (None, None, "node", 2))

    def test_locations_and_file_contract(self):
        with self.assertRaises(bf.GraphFormatError) as cm:
            bf.Dag.from_gfa("# test\nS\tone\t*\n")
        e = cm.exception
        self.assertIsInstance(e, ValueError)
        self.assertEqual((e.line, e.field, e.section, e.record), (2, 3, None, None))
        data = "# header\nS\tone\tGÅT"
        for raw in (data, data.encode(), io.BytesIO(data.encode())):
            with self.assertRaises(bf.GraphFormatError) as non_ascii:
                (bf.Dag.read if isinstance(raw, io.BytesIO) else bf.Dag.from_gfa)(raw)
            self.assertEqual((non_ascii.exception.line, non_ascii.exception.field), (2, 3))
        with self.assertRaises(bf.GraphFormatError) as tagged:
            bf.Dag.from_gfa("S\tA\tAC\tbi:Z:3\nS\tB\tGA\tLN:i:2\tbi:Z:4\n")
        self.assertEqual((tagged.exception.line, tagged.exception.field), (2, 5))
        target = bf.Dag.from_gfa(BRANCH)
        with self.assertRaises(bf.GraphFormatError) as cm:
            bf.Dag.from_snapshot(target.to_snapshot()[:52])
        e = cm.exception
        self.assertEqual((e.line, e.field, e.section, e.record), (None, None, "node", 1))
        with self.assertRaises(bf.GraphFormatError):
            bf.Dag.read(io.BytesIO(BRANCH), format="snapshot")
        with self.assertRaises(TypeError):
            bf.Dag.read(io.StringIO("S\ta\tC"))
        with self.assertRaises(ValueError):
            bf.Dag.read(None, format="other")

        class Invalid:
            def read(self, n):
                return bytes(n + 1)

            def write(self, data):
                return len(data) + 1

        with self.assertRaises(ValueError):
            bf.Dag.read(Invalid())
        with self.assertRaises(ValueError):
            target.write_snapshot(Invalid())

    def test_user_error_survives_without_retrying(self):
        marker = LookupError("stream stopped")
        target = bf.Dag.from_gfa(BRANCH)

        class Bad:
            writes = 0

            def read(self, n):
                raise marker

            def write(self, data):
                self.writes += 1
                raise marker

        bad = Bad()
        for call in [bf.Dag.read, target.write_gfa, target.write_snapshot]:
            with self.assertRaises(LookupError) as cm:
                call(bad)
            self.assertIs(cm.exception, marker)
        self.assertEqual(bad.writes, 2)
