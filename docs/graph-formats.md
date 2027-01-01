# Exchange alignment graphs

The [Rust graph I/O module](../src/graph/io/mod.rs) reads and writes
immutable targets. Use GFA to share a forward sequence graph, a BFG snapshot
to preserve any native DAG, and GAF to report charged intervals on a path.
[Python](python.md) and the [CLI](cli.md) use the same codecs.

```rust
use bitfront::graph::{Aligner, io::Target};
use std::{fs::File, io::{BufReader, BufWriter, Write}};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let t = Target::read(BufReader::new(File::open("tests/fixtures/graph/branch.gfa")?))?;
    let mut worker = Aligner::new(2, 5, 1)?;
    let p = worker.align_infix(b"ACT", t.dag())?;
    assert_eq!(t.coordinate(p.alignment.walk[0]), Some(("left", 2)));
    assert_eq!(t.id_at("c", 0), Some(p.alignment.walk[1]));
    let mut out = BufWriter::new(std::io::stdout().lock());
    t.write_gaf(&mut out, "q", b"ACT", Some(&p))?;
    out.flush()?;
    Ok(())
}
```

`Target::read` detects a snapshot by the first byte, `0x89`. Otherwise it
parses GFA. Use `Target::read_gfa` or `Target::read_snapshot` to force a
format. Read through EOF, including when the input is a pipe. Use buffered
file handles. Writers accept `std::io::Write` and leave flushing to the
caller. Check both the write and the final flush. The `graph::io::Error`
variants distinguish I/O, GFA line and field (one-based), snapshot section
and record (zero-based), topology, size, alignment and representation errors.
`error.snapshot_record()` also locates a node with a missing predecessor,
a missing successor or a cycle. Look up the node by record number in the
snapshot. Its stable ID can be different.

## Forward GFA1 profile

This is a subset of [GFA1](https://github.com/GFA-spec/GFA-spec/blob/master/GFA1.md).
Use ASCII, tabs and LF or CRLF. A last line without LF is valid. Blank
lines and lines starting with `#` are ignored. Headers, links and paths
can precede segments. The reader requires at least one segment.

| Record | Accepted data |
| --- | --- |
| `H` | Header with optional tags. A `VN:Z:` tag must specify `1.0`, `1.1` or `1.2`. |
| `S` | Unique name and a nonempty sequence of ASCII letters, `=` or `.`. Every byte is literal. `*` cannot stand for missing sequence. |
| `L` | Two defined names, each followed by `+`, then the explicit overlap `0M`. No repeated links or cycles. |
| `P` | Unique name, comma-separated forward steps such as `a+,b+`, then `*` or one `0M` per join, comma-separated. Every join needs an L record. A single step takes `*`. |

Names are case-sensitive printable non-space ASCII. The profile excludes
a leading `*` or `=` and any comma or semicolon. Segment and path names share
one namespace. Other records including `C`, `J` and `W` are rejected. There
is no reversal, sequence lookup or overlap inference. Each segment becomes
a chain of byte vertices. Each link connects its source's last byte to its
destination's first. Roots and leaves get automatic start and stop edges.
Disconnected alternatives are legal. Named paths are metadata. A winning
alignment can recombine their branches.

On import the reader checks optional tag framing, the two-character tag
key, uniqueness on the record, the type letter (`A i f Z J H B`) and
a nonempty printable value. It interprets header `VN` and segment `LN:i:`
(the length must match) and `bi:Z:` (the first byte ID). All other payloads
are opaque and discarded, including support, checksums and rGFA origin tags.
It does not validate their type-specific values or fetch external data.

### Stable identities and round trips

Without `bi` tags, sort segments by ASCII name and number their bytes
in that order from 1. Line permutations preserve IDs. Bitfront writes
a user tag `bi:Z:<decimal>` on each segment. Supply it everywhere or
nowhere. Each segment then takes consecutive IDs starting at that
positive integer. Ranges must be disjoint and exclude both endpoint IDs.
Keeping the tags preserves native IDs, including sparse IDs that affect
ties. Tools that strip tags can change the IDs and tied placements.
Use `coordinate` and `id_at` to translate by original name and offset.

`Target::write_gfa` keeps the original segment names, boundaries, labels,
links and named paths. Output is deterministic. Expect normalized headers,
line order, optional tags and `*` for P overlaps. `Target::segments` and
`Target::paths` expose attached metadata in name order. `Target::into_dag`
drops it. `Dag::write_gfa` names each byte `v<ID>` with a `bi` tag.
`poa::Graph::write_gfa` adds a distinct path `read<N>` for every input
index, including duplicate reads. Alternatively, write the DAG first,
then call `graph.write_gfa_path(index, writer)` once per stored read.
Path records preserve read multiplicity.
An imported target has no mutable POA support counts or column order.

Export fails before writing the header for an explicit empty spelling,
an internal start or stop, or a label outside the profile. Use a snapshot
then, and export read paths and MSA separately if needed. A GFA round trip
within this profile preserves the canonical charged alignment on every
query when the byte IDs survive.

## BFG snapshot version 1

A snapshot stores a **frozen alignment target**. Save a borrowed progressive
target with `graph.dag().write_snapshot(writer)`. For an imported target use
`target.write_snapshot(writer)` to retain its mapping. No Rust layout,
solver cache, votes, column order or addition history is serialized. A
snapshot cannot resume progressive construction. Preserve original read
paths and MSA rows through their separate exports.

All integers are unsigned and little-endian. There is no padding. All
integers except version and flags occupy eight bytes. Names are a byte
length followed by exactly that many ASCII bytes, with the GFA name rules
above. Vertex 0 is the source. The all-ones **64-bit** ID is the sink on
every host. A real vertex ID must fit the host and remain below its native
`usize::MAX`.

| Section, in wire order | Fields |
| --- | --- |
| Header, 40 bytes | Magic `89 42 46 47` in hexadecimal, 16-bit version 1, 16-bit flags 0, then the vertex, edge, segment and path counts. |
| Each labelled vertex | Stable ID, then one arbitrary byte. Strictly increasing IDs. |
| Each edge | Source ID, destination ID. Strictly increasing pairs in numeric lexicographic order, including every endpoint edge. |
| Each segment | First ID, byte length and name. Strictly increasing names. |
| Each named path | Name, number of steps, then one zero-based index into the segment section per step. Strictly increasing path names. |

With no mapping the last two counts are zero. Otherwise nonempty
consecutive segment ranges partition the vertices. Each segment is an
unbroken chain without internal side entrances or exits. Each nonempty
path follows links between whole segments. The reader requires EOF after
the last section. It checks lengths and host widths, reserved IDs, edge
references, duplicates, order, mapping, paths, connectivity and acyclicity.
It grows storage as records arrive. Like GFA, the full graph and
preparation arrays must fit in memory. The wire data contain no checksum.

Re-encoding a valid snapshot yields the same bytes. Reloading retains
canonical scores, cuts, walks and CIGARs, including when IDs decrease
along a path. Portability across word sizes requires representable IDs,
sizes and scores on the receiving host.

The [147-byte example](../tests/fixtures/graph/reads.bfg) freezes the
[three reads](../tests/fixtures/graph/reads.fq) `AC`, `AGC` and `AC`.
It has three vertices (`1 A`, `2 C`, `3 G`), five edges (`0 → 1`, `1 → 2`,
`1 → 3`, `2 → sink`, `3 → 2`) and no segment or path records. The inserted
`G` keeps its ID 3 even though the walk `1, 3, 2` ends at ID 2.

## GAF placements

`Target::write_gaf` writes one [GAF](https://github.com/lh3/gfatools/blob/master/doc/rGFA.md#the-graph-alignment-format-gaf)
line for an alignment with at least one paired column. Pass the full
query and the placement from this target. Before emitting any bytes,
the writer checks the query range, edit lengths, cuts, graph transitions
and literal pair labels, even for a placement assembled by hand. A miss,
empty walk or alignment with no match or mismatch writes nothing and
returns `false`. Select TSV or JSON Lines to retain every slot.

The writer checks stable IDs directly against the prepared graph when
possible. A lookup that needs the general ID index builds it once and
shares it across calls. It uses two machine words per vertex, independent
of the largest ID. Import checks segment names once. If any are
ambiguous, each write checks which names its walk actually uses.
Reuse a `Target` and pass a buffered writer for many rows. The writer
emits one path at a time and leaves flushing to the caller.

For a `StrandPlacement` use `Target::write_stranded_gaf` with the full
original read. The writer validates both ranges, the reverse alphabet,
cut IDs, consecutive edges, edit lengths and literal equalities before
writing any bytes. Use `Target::replay_stranded` to check these without
formatting. Replay verifies the script and returns counts. It cannot
establish optimality or recompute a weighted score without the prices.
A reverse hit consumes the reverse complement of the reported interval.
Segments always run forward, including in the `-` row.

Use the same original read to replay either witness of a
[different-walk comparison](graph.md#is-there-an-equally-good-way-through-the-graph).
The CLI rejects `--strand-evidence` and `--alternative` with GAF.
Use [TSV or JSON Lines](cli.md#compare-strands-or-walks) for those fields.
The GAF mapping quality stays 255. A score margin cannot supply a
mapping probability.

Run this from the repository root after `cargo build --release --locked`.
The read `GTCC` becomes `GGAC` on the reverse strand.

```sh
printf '>minus\nGTCC\n' |
  target/release/bitfront graph align tests/fixtures/graph/branch.gfa - \
    --mode infix -k 0 --strand both --output-format gaf
```

```text
minus	4	0	4	-	>left>c	4	0	4	4	4	255	cg:Z:4=	NM:i:0
```

The [Rust](../examples/graph_strands.rs) and [Python](../examples/graph_strands.py)
examples assert this exact row, including the final line feed.

The first five fields are the query name, full length, half-open start
and end in the original input, and `+` for the supplied orientation or
`-` for a reverse-complemented query. As in PAF, non-graphic
UTF-8 bytes, `%` and `*` in query names become uppercase `%HH` escapes.
Empty query names are rejected. The next four fields are the oriented
segment path, full path length and its half-open interval. A native graph
uses the same `v<ID>` names as GFA export. A segment name containing `<`
or `>` or ending in `:<digits>-<digits>` is ambiguous in GAF and rejected
on that path. This writer always uses segment coordinates, including
for input with rGFA tags.

Count each visited segment's **full** length once. Start at the first
consumed byte's offset in the first segment. End immediately after the
last consumed byte in the final segment. Deleted graph bytes count.
Free flanks contribute no operations. A cut is an ID and is never
subtracted as a coordinate. For `ACT` on the [example](../tests/fixtures/graph/branch.gfa)
the path `>left>c>right` spells `GGACTAA`, the length is 7 and the
interval is `[2,5)`.

The remaining required fields are literal matches, alignment columns
including gaps, and 255 for unknown mapping quality. `cg:Z:` gives the
extended CIGAR (`= X I D`, insertions consume query). `NM:i:` counts
mismatches and individual gap bytes and is omitted above 4,294,967,295.
The edit count is independent of the weighted cost or local similarity.
