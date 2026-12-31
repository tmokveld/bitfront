//! BFG version 1. Only stable identities and validated metadata cross the wire.
//! All counts, lengths, IDs and segment indices are little-endian u64.

use super::{
    BuildError, Dag, Error, Mapping, Path, SINK, SOURCE, Segment, Target, gfa, push, sorted_edges,
    sorted_nodes,
};
use std::io::{self, Read, Write};

pub(super) const MAGIC: [u8; 4] = *b"\x89BFG";
const VERSION: u16 = 1;

#[derive(Clone, Copy)]
struct At(&'static str, usize);

impl At {
    fn error(self, reason: &'static str) -> Error {
        Error::Snapshot {
            section: self.0,
            record: self.1,
            reason,
        }
    }

    fn read(self, input: &mut impl Read, dest: &mut [u8]) -> Result<(), Error> {
        input.read_exact(dest).map_err(|e| {
            if e.kind() == io::ErrorKind::UnexpectedEof {
                self.error("truncated record")
            } else {
                e.into()
            }
        })
    }

    fn number(self, input: &mut impl Read) -> Result<u64, Error> {
        let mut word = [0; 8];
        self.read(input, &mut word)?;
        Ok(u64::from_le_bytes(word))
    }

    fn length(self, input: &mut impl Read, width: usize) -> Result<usize, Error> {
        let n = self.number(input)?;
        if n > (isize::MAX as usize / width) as u64 {
            return Err(self.error("length exceeds host limits"));
        }
        Ok(n as usize)
    }

    fn id(self, input: &mut impl Read) -> Result<usize, Error> {
        let id = self.number(input)?;
        if id == u64::MAX {
            return Ok(SINK);
        }
        // A real 64-bit vertex must not turn into the sink on a narrow host.
        if id >= SINK as u64 {
            return Err(self.error("ID exceeds host limits"));
        }
        Ok(id as usize)
    }

    fn name(self, input: &mut impl Read) -> Result<String, Error> {
        let mut left = self.length(input, 1)?;
        let mut bytes = Vec::new();
        let mut block = [0; 4096];
        while left > 0 {
            let n = left.min(block.len());
            self.read(input, &mut block[..n])?;
            bytes.try_reserve(n)?;
            bytes.extend_from_slice(&block[..n]);
            left -= n;
        }
        String::from_utf8(bytes)
            .ok()
            .filter(|s| gfa::name_ok(s))
            .ok_or_else(|| self.error("invalid segment or path name"))
    }
}

impl Target {
    /// Read one version 1 binary graph, checking EOF, all lengths, topology
    /// and any attached segment and path metadata. Buffer file readers for
    /// efficiency. No allocation is sized by an unchecked wire count.
    pub fn read_snapshot(mut input: impl Read) -> Result<Self, Error> {
        let r = &mut input;
        let header = At("header", 0);
        let mut magic = [0; 4];
        header.read(r, &mut magic)?;
        if magic != MAGIC {
            return Err(header.error("expected BFG magic"));
        }
        let mut word = [0; 2];
        header.read(r, &mut word)?;
        if u16::from_le_bytes(word) != VERSION {
            return Err(header.error("unsupported version"));
        }
        header.read(r, &mut word)?;
        if word != [0, 0] {
            return Err(header.error("reserved flags must be zero"));
        }
        let n = header.length(r, size_of::<(usize, u8)>())?;
        let e = header.length(r, size_of::<(usize, usize)>())?;
        let s = header.length(r, size_of::<Segment>())?;
        let p = header.length(r, size_of::<Path>())?;
        if e <= n || s > n || (s == 0 && p != 0) {
            return Err(header.error("inconsistent vertex, edge, segment or path counts"));
        }

        // Grow only as records arrive. A short, hostile input can claim
        // billions of records without causing an up-front reservation.
        let mut nodes: Vec<(usize, u8)> = Vec::new();
        for i in 0..n {
            let at = At("node", i);
            let id = at.id(r)?;
            if matches!(id, SOURCE | SINK) {
                return Err(at.error("reserved vertex ID"));
            }
            if nodes.last().is_some_and(|prev| prev.0 >= id) {
                return Err(at.error("vertex IDs must be unique and increasing"));
            }
            let mut byte = [0];
            at.read(r, &mut byte)?;
            push(&mut nodes, (id, byte[0]))?;
        }
        let mut edges = Vec::new();
        for i in 0..e {
            let at = At("edge", i);
            let pair = (at.id(r)?, at.id(r)?);
            if pair.0 == SINK || pair.1 == SOURCE {
                return Err(at.error("invalid endpoint direction"));
            }
            for v in [pair.0, pair.1] {
                if !matches!(v, SOURCE | SINK) && nodes.binary_search_by_key(&v, |n| n.0).is_err() {
                    return Err(at.error("unknown vertex ID"));
                }
            }
            if edges.last().is_some_and(|&prev| prev >= pair) {
                return Err(at.error("edges must be unique and increasing"));
            }
            push(&mut edges, pair)?;
        }
        let mapping = if s == 0 {
            None
        } else {
            Some(read_mapping(r, s, p, &nodes, &edges)?)
        };
        let mut byte = [0];
        loop {
            match r.read(&mut byte) {
                Ok(0) => break,
                Ok(_) => return Err(header.error("trailing bytes after snapshot")),
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(e.into()),
            }
        }
        // Keep the sorted node table available for diagnostics until
        // preparation finishes. A stable ID need not equal a record number.
        let dag = Dag::prepare(&nodes, &edges, false).map_err(|source| match source {
            BuildError::MissingSourceEdge => header.error("no edge leaves the source"),
            BuildError::MissingSinkEdge => header.error("no edge enters the sink"),
            BuildError::MissingPredecessor(id)
            | BuildError::MissingSuccessor(id)
            | BuildError::Cycle(id) => Error::Topology {
                source,
                node: nodes.binary_search_by_key(&id, |n| n.0).ok(),
            },
            _ => source.into(),
        })?;
        Ok(Self {
            dag,
            mapping,
            ranks: Default::default(),
        })
    }

    /// Write portable BFG version 1 including any imported names and paths.
    /// This is an immutable target, without solver state or POA history.
    pub fn write_snapshot(&self, out: impl Write) -> Result<(), Error> {
        write(self.dag(), self.mapping.as_ref(), out)
    }
}

fn read_mapping(
    r: &mut impl Read,
    segments: usize,
    paths: usize,
    nodes: &[(usize, u8)],
    edges: &[(usize, usize)],
) -> Result<Mapping, Error> {
    let mut list: Vec<Segment> = Vec::new();
    for i in 0..segments {
        let at = At("segment", i);
        let first = at.id(r)?;
        let len = at.length(r, 1)?;
        let end = first
            .checked_add(len)
            .ok_or_else(|| at.error("invalid ID range"))?;
        if first == SOURCE || len == 0 || len > nodes.len() {
            return Err(at.error("invalid segment range"));
        }
        let name = at.name(r)?;
        if list.last().is_some_and(|s| s.name >= name) {
            return Err(at.error("segment names must be unique and sorted"));
        }
        push(
            &mut list,
            Segment {
                name,
                ids: first..end,
            },
        )?;
    }
    let mut map = Mapping::index(list)?;
    // Every ID must occur exactly once. A segment is a chain with no
    // entrance or exit in its middle. DAG validation below checks all
    // required incoming and outgoing edges, including within each chain.
    let mut it = nodes.iter();
    for &i in &map.by_id {
        for id in map.segments[i].ids.clone() {
            if it.next().map(|n| n.0) != Some(id) {
                return Err(At("segment", i).error("segment IDs must partition the vertices"));
            }
        }
    }
    if it.next().is_some() {
        return Err(At("segment", segments - 1).error("unmapped vertex"));
    }
    for (i, &(u, v)) in edges.iter().enumerate() {
        if u != SOURCE && u + 1 < map.at(u).unwrap().ids.end && v != u + 1 {
            return Err(At("edge", i).error("edge leaves the middle of a segment"));
        }
        if v != SINK && v > map.at(v).unwrap().ids.start && u != v - 1 {
            return Err(At("edge", i).error("edge enters the middle of a segment"));
        }
    }
    for i in 0..paths {
        let at = At("path", i);
        let name = at.name(r)?;
        if map.find(&name).is_some() || map.paths.last().is_some_and(|p| p.name >= name) {
            return Err(
                at.error("path names must be unique, sorted and distinct from segment names")
            );
        }
        let n = at.length(r, size_of::<usize>())?;
        if n == 0 || n > segments {
            return Err(at.error("invalid path length"));
        }
        let mut steps: Vec<usize> = Vec::new();
        for _ in 0..n {
            let index = at.number(r)?;
            if index >= segments as u64 {
                return Err(at.error("unknown path segment"));
            }
            let index = index as usize;
            if let Some(&prev) = steps.last() {
                let edge = (
                    map.segments[prev].ids.end - 1,
                    map.segments[index].ids.start,
                );
                if edges.binary_search(&edge).is_err() {
                    return Err(at.error("missing path link"));
                }
            }
            push(&mut steps, index)?;
        }
        push(&mut map.paths, Path { name, steps })?;
    }
    Ok(map)
}

impl Dag {
    /// Save all stable byte IDs, labels and edges as BFG version 1.
    /// Use [`Target::write_snapshot`] to keep an imported segment mapping.
    pub fn write_snapshot(&self, out: impl Write) -> Result<(), Error> {
        write(self, None, out)
    }
}

fn number(out: &mut impl Write, n: usize) -> io::Result<()> {
    out.write_all(&(n as u64).to_le_bytes())
}

fn name(out: &mut impl Write, s: &str) -> io::Result<()> {
    number(out, s.len())?;
    out.write_all(s.as_bytes())
}

fn write(dag: &Dag, map: Option<&Mapping>, mut out: impl Write) -> Result<(), Error> {
    let nodes = sorted_nodes(dag)?;
    let edges = sorted_edges(dag)?;
    out.write_all(&MAGIC)?;
    out.write_all(&VERSION.to_le_bytes())?;
    out.write_all(&[0, 0])?;
    for n in [
        nodes.len(),
        edges.len(),
        map.map_or(0, |m| m.segments.len()),
        map.map_or(0, |m| m.paths.len()),
    ] {
        number(&mut out, n)?;
    }
    for (id, byte) in nodes {
        number(&mut out, id)?;
        out.write_all(&[byte])?;
    }
    for (u, v) in edges {
        number(&mut out, u)?;
        if v == SINK {
            out.write_all(&u64::MAX.to_le_bytes())?;
        } else {
            number(&mut out, v)?;
        }
    }
    if let Some(map) = map {
        for s in &map.segments {
            number(&mut out, s.ids.start)?;
            number(&mut out, s.ids.len())?;
            name(&mut out, &s.name)?;
        }
        for p in &map.paths {
            name(&mut out, &p.name)?;
            number(&mut out, p.steps.len())?;
            for &step in &p.steps {
                number(&mut out, step)?;
            }
        }
    }
    Ok(())
}
