//! Forward, literal, zero-overlap GFA1. Resolve links and paths only
//! after sorting all names and checking the byte ID ranges.

use super::{
    BuildError, Dag, Error, Mapping, Path, SINK, SOURCE, Segment, Target, push, sorted_edges,
    sorted_nodes, space,
};
use std::{
    io::{BufRead, Write},
    str::Split,
};

fn invalid(line: u64, field: usize, reason: &'static str) -> Error {
    Error::Gfa {
        line,
        field,
        reason,
    }
}

pub(super) fn name_ok(s: &str) -> bool {
    !s.is_empty()
        && !s.starts_with(['*', '='])
        && s.bytes()
            .all(|c| c.is_ascii_graphic() && !matches!(c, b',' | b';'))
}

fn label(b: u8) -> bool {
    b.is_ascii_alphabetic() || matches!(b, b'=' | b'.')
}

fn copy(s: &str) -> Result<String, Error> {
    let mut out = String::new();
    out.try_reserve_exact(s.len())?;
    out.push_str(s);
    Ok(out)
}

fn name(s: &str, line: u64, field: usize) -> Result<String, Error> {
    if !name_ok(s) {
        return Err(invalid(
            line,
            field,
            "expected a printable name without commas, semicolons or a leading * or =",
        ));
    }
    copy(s)
}

fn field<'a>(fields: &mut Split<'a, char>, line: u64, i: usize) -> Result<&'a str, Error> {
    fields
        .next()
        .ok_or_else(|| invalid(line, i, "missing required field"))
}

struct First {
    id: usize,
    field: usize,
}

// Ignore uninterpreted tag payloads. Validate the framing and reject
// repeats even for tags that do not participate in graph construction.
fn tags(
    fields: Split<'_, char>,
    line: u64,
    start: usize,
    kind: &str,
    length: usize,
) -> Result<Option<First>, Error> {
    let mut seen = [0u128; 128];
    let mut first = None;
    for (i, tag) in fields.enumerate() {
        let err = |reason| invalid(line, start + i, reason);
        let [key1, key2, b':', ty, b':', value @ ..] = tag.as_bytes() else {
            return Err(err("expected TAG:TYPE:VALUE"));
        };
        if !key1.is_ascii_alphabetic()
            || !key2.is_ascii_alphanumeric()
            || !b"AifZJHB".contains(ty)
            || value.is_empty()
            || !value.iter().all(|b| (b' '..=b'~').contains(b))
        {
            return Err(err("invalid optional tag"));
        }
        let slot = &mut seen[*key1 as usize];
        let bit = 1u128 << key2;
        if *slot & bit != 0 {
            return Err(err("duplicate tag"));
        }
        *slot |= bit;
        let value = &tag[5..];
        match (kind, &tag[..2]) {
            ("H", "VN") if *ty != b'Z' || !matches!(value, "1.0" | "1.1" | "1.2") => {
                return Err(err("expected VN:Z:1.0, 1.1 or 1.2"));
            }
            ("S", "LN") if *ty != b'i' || value.parse::<usize>().ok() != Some(length) => {
                return Err(err("LN:i length disagrees with segment sequence"));
            }
            ("S", "bi") => {
                let id = value
                    .parse::<usize>()
                    .ok()
                    .filter(|&id| {
                        *ty == b'Z'
                            && value.bytes().all(|b| b.is_ascii_digit())
                            && id != SOURCE
                            && id.checked_add(length).is_some()
                    })
                    .ok_or_else(|| err("bi:Z must give a positive, non-reserved first byte ID"))?;
                first = Some(First {
                    id,
                    field: start + i,
                });
            }
            _ => {}
        }
    }
    Ok(first)
}

struct Sequence {
    line: u64,
    name: String,
    text: String,
    first: Option<First>,
}
struct Link {
    line: u64,
    from: String,
    to: String,
}
struct Named {
    line: u64,
    name: String,
    steps: String,
}

#[derive(Default)]
struct Records {
    segments: Vec<Sequence>,
    links: Vec<Link>,
    paths: Vec<Named>,
    bytes: usize,
}

impl Records {
    fn parse(&mut self, line: u64, data: &[u8]) -> Result<(), Error> {
        if !data.is_ascii() {
            let field = 1 + data
                .iter()
                .take_while(|c| c.is_ascii())
                .filter(|&&c| c == b'\t')
                .count();
            return Err(invalid(line, field, "expected ASCII GFA1"));
        }
        if data.is_empty() || data[0] == b'#' {
            return Ok(());
        }
        let mut fields = str::from_utf8(data).unwrap().split('\t');
        let kind = fields.next().unwrap();
        match kind {
            "H" => {
                tags(fields, line, 2, kind, 0)?;
            }
            "S" => {
                let name = name(field(&mut fields, line, 2)?, line, 2)?;
                let seq = field(&mut fields, line, 3)?;
                if seq.is_empty() || !seq.bytes().all(label) {
                    return Err(invalid(
                        line,
                        3,
                        "expected a known, nonempty sequence [A-Za-z=.]+",
                    ));
                }
                let first = tags(fields, line, 4, kind, seq.len())?;
                self.bytes = self.bytes.checked_add(seq.len()).ok_or(Error::TooLarge)?;
                push(
                    &mut self.segments,
                    Sequence {
                        line,
                        name,
                        text: copy(seq)?,
                        first,
                    },
                )?;
            }
            "L" => {
                let from = name(field(&mut fields, line, 2)?, line, 2)?;
                if field(&mut fields, line, 3)? != "+" {
                    return Err(invalid(line, 3, "only forward (+) links are supported"));
                }
                let to = name(field(&mut fields, line, 4)?, line, 4)?;
                if field(&mut fields, line, 5)? != "+" {
                    return Err(invalid(line, 5, "only forward (+) links are supported"));
                }
                if field(&mut fields, line, 6)? != "0M" {
                    return Err(invalid(line, 6, "link overlap must be explicit 0M"));
                }
                tags(fields, line, 7, kind, 0)?;
                push(&mut self.links, Link { line, from, to })?;
            }
            "P" => {
                let name = name(field(&mut fields, line, 2)?, line, 2)?;
                let steps = field(&mut fields, line, 3)?;
                let overlaps = field(&mut fields, line, 4)?;
                if overlaps != "*"
                    && (overlaps.split(',').any(|o| o != "0M")
                        || overlaps.split(',').count() + 1 != steps.split(',').count())
                {
                    return Err(invalid(line, 4, "expected * or one 0M per path link"));
                }
                tags(fields, line, 5, kind, 0)?;
                push(
                    &mut self.paths,
                    Named {
                        line,
                        name,
                        steps: copy(steps)?,
                    },
                )?;
            }
            _ => {
                return Err(invalid(
                    line,
                    1,
                    "unsupported record, expected H, S, L or P",
                ));
            }
        }
        Ok(())
    }

    fn finish(mut self, last_line: u64) -> Result<Target, Error> {
        let Some(first) = self.segments.first() else {
            return Err(invalid(
                last_line.max(1),
                1,
                "expected at least one S record",
            ));
        };
        let explicit = first.first.is_some();
        self.segments
            .sort_unstable_by(|a, b| (&a.name, a.line).cmp(&(&b.name, b.line)));
        let mut segments: Vec<Segment> = space(self.segments.len())?;
        let mut positions = space(self.segments.len())?;
        let mut nodes = space(self.bytes)?;
        let mut edges = space(self.bytes - self.segments.len())?;
        for s in self.segments {
            if segments.last().is_some_and(|last| last.name == s.name) {
                return Err(invalid(s.line, 2, "duplicate segment name"));
            }
            // Point to the actual tag, or the segment name for a missing tag.
            let field = s.first.as_ref().map_or(2, |first| first.field);
            if s.first.is_some() != explicit {
                return Err(invalid(
                    s.line,
                    field,
                    "supply bi:Z on every segment or none",
                ));
            }
            let start = s.first.map_or(nodes.len() + 1, |first| first.id);
            let end = start.checked_add(s.text.len()).ok_or(Error::TooLarge)?;
            for (id, b) in (start..end).zip(s.text.bytes()) {
                nodes.push((id, b));
                if id != start {
                    edges.push((id - 1, id));
                }
            }
            segments.push(Segment {
                name: s.name,
                ids: start..end,
            });
            positions.push((s.line, field));
        }
        let mut map = Mapping::index(segments)?;
        if explicit {
            for pair in map.by_id.windows(2) {
                if map.segments[pair[0]].ids.end > map.segments[pair[1]].ids.start {
                    let (line, field) = positions[pair[0]].max(positions[pair[1]]);
                    return Err(invalid(line, field, "overlapping byte ID ranges"));
                }
            }
            nodes.sort_unstable_by_key(|n| n.0);
        }
        let mut links = space(self.links.len())?;
        for link in self.links {
            let from = map
                .find(&link.from)
                .ok_or_else(|| invalid(link.line, 2, "unknown link source"))?;
            let to = map
                .find(&link.to)
                .ok_or_else(|| invalid(link.line, 4, "unknown link destination"))?;
            links.push(((from, to), link.line));
        }
        links.sort_unstable();
        edges.try_reserve_exact(links.len())?;
        let mut previous = None;
        for &((from, to), line) in &links {
            if previous == Some((from, to)) {
                return Err(invalid(line, 2, "duplicate link"));
            }
            previous = Some((from, to));
            edges.push((map.segments[from].ids.end - 1, map.segments[to].ids.start));
        }
        self.paths
            .sort_unstable_by(|a, b| (&a.name, a.line).cmp(&(&b.name, b.line)));
        map.paths.try_reserve_exact(self.paths.len())?;
        for p in self.paths {
            if map.find(&p.name).is_some()
                || map.paths.last().is_some_and(|last| last.name == p.name)
            {
                return Err(invalid(p.line, 2, "duplicate path or segment name"));
            }
            let mut steps = Vec::new();
            for step in p.steps.split(',') {
                let name = step
                    .strip_suffix('+')
                    .ok_or_else(|| invalid(p.line, 3, "forward path steps must end in +"))?;
                let i = map
                    .find(name)
                    .ok_or_else(|| invalid(p.line, 3, "unknown path segment"))?;
                if let Some(&prev) = steps.last()
                    && links
                        .binary_search_by_key(&(prev, i), |link| link.0)
                        .is_err()
                {
                    return Err(invalid(p.line, 3, "path step has no forward link"));
                }
                push(&mut steps, i)?;
            }
            map.paths.push(Path {
                name: p.name,
                steps,
            });
        }
        // Root and leaf inference is shared with DagBuilder.
        let dag = Dag::prepare(&nodes, &edges, true).map_err(|e| match e {
            BuildError::Cycle(id) => {
                let segment = map.at(id).unwrap();
                invalid(
                    positions[map.find(&segment.name).unwrap()].0,
                    2,
                    "cycle through this segment",
                )
            }
            _ => e.into(),
        })?;
        Ok(Target {
            dag,
            mapping: Some(map),
            ranks: Default::default(),
        })
    }
}

impl Target {
    /// Parse a complete forward GFA1 graph. References can precede segments.
    /// Byte IDs follow ASCII name order unless all S records specify a
    /// `bi:Z:` first ID. The optional `LN:i:` length must agree. Optional
    /// metadata other than byte IDs and forward P paths is discarded.
    pub fn read_gfa(mut input: impl BufRead) -> Result<Self, Error> {
        let mut records = Records::default();
        let mut line = 0u64;
        let mut buf = Vec::new();
        loop {
            let data = match input.fill_buf() {
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
                other => other?,
            };
            if data.is_empty() {
                if !buf.is_empty() {
                    line = line.checked_add(1).ok_or(Error::TooLarge)?;
                    records.parse(line, &buf)?;
                }
                return records.finish(line);
            }
            let lf = memchr::memchr(b'\n', data);
            let n = lf.unwrap_or(data.len());
            buf.try_reserve(n)?;
            buf.extend_from_slice(&data[..n]);
            input.consume(n + usize::from(lf.is_some()));
            if lf.is_some() {
                line = line.checked_add(1).ok_or(Error::TooLarge)?;
                records.parse(line, buf.strip_suffix(b"\r").unwrap_or(&buf))?;
                buf.clear();
            }
        }
    }

    /// Write deterministic forward GFA with the original segment names,
    /// boundaries and named paths. Native DAGs use [`Dag::write_gfa`].
    pub fn write_gfa(&self, out: impl Write) -> Result<(), Error> {
        write(&self.dag, self.mapping.as_ref(), out)
    }
}

impl Dag {
    /// Write one segment per byte, named `v<ID>`. The `bi:Z:` tag preserves
    /// sparse IDs through reimport. Use [`Dag::write_snapshot`] for an
    /// empty path, an internal start/stop or labels outside `[A-Za-z=.]`.
    pub fn write_gfa(&self, out: impl Write) -> Result<(), Error> {
        write(self, None, out)
    }
}

impl crate::poa::Graph {
    /// Export this DAG and one P record per original read, named `read<N>`
    /// by zero-based input index. Duplicate reads remain separate paths.
    /// The same representation limits as [`Dag::write_gfa`] apply.
    pub fn write_gfa(&self, mut out: impl Write) -> Result<(), Error> {
        self.dag().write_gfa(&mut out)?;
        for (index, path) in self.paths().enumerate() {
            read_path(index, path, &mut out)?;
        }
        Ok(())
    }

    /// Write a single GFA P record for the zero-based read `index`.
    /// Append these to the output of [`Dag::write_gfa`] on the same version
    /// of the DAG. Later additions do not change earlier read paths.
    /// Use [`Self::write_gfa`] to export the graph and all reads at once.
    ///
    /// Returns an error if the read is missing, empty or cannot be written.
    pub fn write_gfa_path(&self, index: usize, out: impl Write) -> Result<(), Error> {
        let path = self
            .paths()
            .nth(index)
            .ok_or(Error::Unrepresentable("unknown POA read index"))?;
        read_path(index, path, out)
    }
}

fn read_path(index: usize, path: &[usize], mut out: impl Write) -> Result<(), Error> {
    if path.is_empty() {
        return Err(Error::Unrepresentable(
            "GFA cannot represent an empty path, use a snapshot",
        ));
    }
    write!(out, "P\tread{index}\t")?;
    for (j, id) in path.iter().enumerate() {
        if j != 0 {
            out.write_all(b",")?;
        }
        write!(out, "v{id}+")?;
    }
    writeln!(out, "\t*")?;
    Ok(())
}

fn write(dag: &Dag, map: Option<&Mapping>, mut out: impl Write) -> Result<(), Error> {
    // Check the complete graph before writing the header.
    let nodes = sorted_nodes(dag)?;
    let edges = sorted_edges(dag)?;
    if edges.binary_search(&(SOURCE, SINK)).is_ok() {
        return Err(Error::Unrepresentable(
            "GFA cannot represent an empty path, use a snapshot",
        ));
    }
    if nodes.iter().any(|&(_, b)| !label(b)) {
        return Err(Error::Unrepresentable(
            "GFA requires [A-Za-z=.] labels, use a snapshot for arbitrary bytes",
        ));
    }
    if (1..dag.width()).any(|rank| {
        let parents = dag.incoming(rank);
        parents.len() > 1 && parents.contains(&SOURCE)
    }) {
        return Err(Error::Unrepresentable(
            "GFA cannot represent an internal start, use a snapshot",
        ));
    }
    if edges.windows(2).any(|w| w[0].0 == w[1].0 && w[1].1 == SINK) {
        return Err(Error::Unrepresentable(
            "GFA cannot represent an internal stop, use a snapshot",
        ));
    }
    writeln!(out, "H\tVN:Z:1.0")?;
    if let Some(map) = map {
        let mut nodes = nodes.iter();
        for &i in &map.by_id {
            let s = &map.segments[i];
            write!(out, "S\t{}\t", s.name)?;
            for _ in s.ids.clone() {
                out.write_all(&[nodes.next().unwrap().1])?;
            }
            writeln!(out, "\tbi:Z:{}", s.ids.start)?;
        }
    } else {
        for &(id, b) in &nodes {
            writeln!(out, "S\tv{id}\t{}\tbi:Z:{id}", char::from(b))?;
        }
    }
    for (from, to) in edges {
        if from == SOURCE || to == SINK {
            continue;
        }
        if let Some(m) = map {
            let left = m.at(from).unwrap();
            if from + 1 == left.ids.end {
                let right = m.at(to).unwrap();
                writeln!(out, "L\t{}\t+\t{}\t+\t0M", left.name, right.name)?;
            }
        } else {
            writeln!(out, "L\tv{from}\t+\tv{to}\t+\t0M")?;
        }
    }
    if let Some(m) = map {
        for p in &m.paths {
            write!(out, "P\t{}\t", p.name)?;
            for (i, &step) in p.steps.iter().enumerate() {
                if i != 0 {
                    out.write_all(b",")?;
                }
                write!(out, "{}+", m.segments[step].name)?;
            }
            writeln!(out, "\t*")?;
        }
    }
    Ok(())
}
