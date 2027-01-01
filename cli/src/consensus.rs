//! Each read modifies the graph once. Derive all outputs from that one
//! version, keeping paths, MSA rows and external IDs in caller order.

use crate::{
    args::{at, numbers},
    diagnostic,
    graph::{GraphFormat, codec_error},
    input::{Format, Record, Records},
    line,
};
use bitfront::{
    graph::Aligner,
    poa::{ConsensusMethod, ConsensusWeights, Graph, TemplateEstimator, TemplateReads},
};
use clap::{Args, ValueEnum};
use std::{
    io::{self, Write},
    num::NonZeroUsize,
    path::{Path, PathBuf},
};

mod side;

#[derive(Clone, Copy, ValueEnum)]
enum ResultFormat {
    Fasta,
    Json,
}

#[derive(Clone, Copy, ValueEnum)]
enum Rows {
    Fasta,
    Jsonl,
}

#[derive(Clone, Copy)]
enum Export {
    Msa(Rows),
    Paths,
    Graph(GraphFormat),
}

#[derive(Clone, Copy, ValueEnum)]
#[value(rename_all = "snake_case")]
enum Method {
    /// At each destination prefer incoming count, then prefix support, then smaller ID.
    Incoming,
    /// Maximize summed edge counts. Long insertions can win.
    HeaviestPath,
    /// Sum edge weight times count plus node weight times destination support.
    Weighted,
    /// Estimate a draft from the recorded reads and choose a supported walk.
    /// At most 512 reads, 131072 total bytes and 18432 bytes per read.
    /// Graph size limits also apply.
    Robust,
}

#[derive(Clone, Copy, ValueEnum)]
enum Order {
    /// Start with the first read and add the rest in input order.
    Input,
    /// Seed by lower median length, then add the other reads in decreasing
    /// order of unit edit distance from the seed.
    /// Ties use bytes then input index.
    Diverse,
}

fn read_batch(
    path: &Path,
    format: Format,
    mut ids: Option<&mut Vec<String>>,
) -> io::Result<(TemplateReads, u64)> {
    let mut reader = Records::bounded(path, format, 4 * 1024 * 1024)
        .map_err(|e| diagnostic::record(path, "read", 0, e))?;
    let mut record = Record::default();
    let mut batch = TemplateReads::default();
    let mut count = 0;
    loop {
        let indexed = |e| diagnostic::record(path, "read", count, e);
        if !reader.next(&mut record, false).map_err(indexed)? {
            break;
        }
        batch
            .push(&record.data)
            .map_err(|e| indexed(io::Error::other(e)))?;
        if let Some(names) = ids.as_deref_mut() {
            names
                .try_reserve(1)
                .map_err(|e| indexed(io::Error::other(e)))?;
            names.push(std::mem::take(&mut record.id));
        }
        count += 1;
    }
    Ok((batch, count))
}

#[derive(Args)]
pub struct Estimate {
    /// Ordered FASTA, FASTQ or text input, optionally gzipped. Quality is ignored.
    #[arg(default_value = "-")]
    reads: PathBuf,
    /// Use text for literal lines starting with > or @.
    #[arg(long, value_enum, default_value_t = Format::Auto)]
    input_format: Format,
    /// Order for constructing the temporary graph. Diverse introduces distant
    /// reads early. Penalties are independent.
    #[arg(long, value_enum, default_value_t = Order::Input)]
    order: Order,
    /// Temporary graph penalties. A gap of length n costs OPEN + n times EXTEND.
    #[arg(long, value_name = "MISMATCH,OPEN,EXTEND", value_parser = numbers::<3>, default_value = "2,5,1")]
    affine: [usize; 3],
    /// FASTA or lossless JSON with the read count and estimated bytes.
    /// Choose JSON for a leading > or a CR or LF. For invalid UTF-8,
    /// JSON uses a null sequence and stores the bytes in sequence_hex.
    #[arg(long, value_enum, default_value_t = ResultFormat::Fasta)]
    output_format: ResultFormat,
}

impl Estimate {
    pub fn run(self, threads: Option<NonZeroUsize>) -> io::Result<bool> {
        let [mismatch, open, extend] = self.affine;
        let mut aligner = Aligner::new(mismatch, open, extend)
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
        let (batch, count) = read_batch(&self.reads, self.input_format, None)?;
        let estimator = TemplateEstimator::with_threads(threads.unwrap_or(NonZeroUsize::MIN))?;
        let result = match self.order {
            Order::Input => estimator.estimate_batch(&batch, &mut aligner),
            Order::Diverse => batch
                .build_diverse(&mut aligner)
                .and_then(|g| estimator.estimate_graph(&g)),
        };
        let word = result.map_err(|e| at(&self.reads, io::Error::other(e)))?;
        let mut out = crate::batch_stdout()?;
        match self.output_format {
            ResultFormat::Fasta => fasta(&mut out, "estimate", &word)?,
            ResultFormat::Json => {
                write!(out, r#"{{"reads":{count}"#)?;
                line::sequence(&mut out, true, "sequence", &word)?;
                writeln!(out, "}}")?;
            }
        }
        out.flush()?;
        Ok(true)
    }
}

fn fasta(out: &mut impl Write, label: &str, word: &[u8]) -> io::Result<()> {
    if word.starts_with(b">") || word.iter().any(|b| matches!(b, b'\r' | b'\n')) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("ambiguous {label} FASTA, use --output-format json"),
        ));
    }
    writeln!(out, ">{label}")?;
    out.write_all(word)?;
    writeln!(out)
}

#[derive(Args)]
pub struct Consensus {
    /// One ordered FASTA, FASTQ or text input, optionally gzipped. Quality is ignored.
    #[arg(default_value = "-")]
    reads: PathBuf,
    /// Input record format. Use text for literal lines starting with > or @.
    #[arg(long, value_enum, default_value_t = Format::Auto)]
    input_format: Format,
    /// Graph construction order. Diverse introduces distant reads early.
    /// Read IDs, paths and MSA rows stay in input order.
    #[arg(long, value_enum, default_value_t = Order::Input)]
    order: Order,
    /// Global mismatch and gap penalties for each addition. Default 2,5,1.
    #[arg(long, value_name = "MISMATCH,OPEN,EXTEND", value_parser = numbers::<3>)]
    affine: Option<[usize; 3]>,
    /// Select a walk on the finished graph, including both endpoint edges.
    #[arg(long, value_enum, default_value_t = Method::Incoming)]
    method: Method,
    /// Signed multiplier for each edge count (--method weighted only, default 1).
    #[arg(long, allow_negative_numbers = true)]
    edge_weight: Option<i64>,
    /// Signed multiplier for each byte's support (--method weighted only, default 0).
    #[arg(long, allow_negative_numbers = true)]
    node_weight: Option<i64>,
    /// Require this many traversals per edge (--method weighted only, default 0).
    #[arg(long)]
    min_edge_support: Option<usize>,
    /// Consensus to stdout. JSON includes the walk and uncalibrated edge counts.
    #[arg(long, value_enum, default_value_t = ResultFormat::Fasta)]
    output_format: ResultFormat,
    /// Write one aligned row per read to a new file, in input order.
    #[arg(long, value_name = "FILE")]
    msa_out: Option<PathBuf>,
    /// Aligned FASTA (default, '-' is a gap) or JSON Lines (byte values and null gaps).
    #[arg(long, value_enum, requires = "msa_out")]
    msa_format: Option<Rows>,
    /// Write each recorded read path with index and ID to a new JSON Lines file.
    #[arg(long, value_name = "FILE")]
    paths_out: Option<PathBuf>,
    /// Save a frozen alignment target to a new file. It cannot resume additions.
    #[arg(long, value_name = "FILE")]
    graph_out: Option<PathBuf>,
    /// Binary snapshot (default), or forward GFA1 with read paths where representable.
    #[arg(long, value_enum, requires = "graph_out")]
    graph_format: Option<GraphFormat>,
}

impl Consensus {
    fn selection(&self) -> io::Result<ConsensusMethod> {
        if !matches!(self.method, Method::Weighted)
            && (self.edge_weight.is_some()
                || self.node_weight.is_some()
                || self.min_edge_support.is_some())
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "--edge-weight, --node-weight and --min-edge-support require --method weighted",
            ));
        }
        let defaults = ConsensusWeights::default();
        Ok(match self.method {
            Method::Incoming => ConsensusMethod::Incoming,
            Method::Robust => ConsensusMethod::Robust,
            Method::HeaviestPath => ConsensusMethod::HeaviestPath,
            Method::Weighted => ConsensusMethod::Weighted(ConsensusWeights {
                edge_weight: self.edge_weight.unwrap_or(defaults.edge_weight),
                node_weight: self.node_weight.unwrap_or(defaults.node_weight),
                min_edge_support: self.min_edge_support.unwrap_or(defaults.min_edge_support),
            }),
        })
    }

    pub fn run(self, threads: Option<NonZeroUsize>) -> io::Result<bool> {
        let selection = self.selection()?;
        let [mismatch, open, extend] = self.affine.unwrap_or([2, 5, 1]);
        let mut aligner = Aligner::new(mismatch, open, extend)
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
        let mut outputs = side::Outputs::default();
        if self.reads != Path::new("-") {
            self.reads.metadata().map_err(|e| at(&self.reads, e))?;
        }
        if let Some(path) = &self.msa_out {
            outputs.add(path, Export::Msa(self.msa_format.unwrap_or(Rows::Fasta)))?;
        }
        if let Some(path) = &self.paths_out {
            outputs.add(path, Export::Paths)?;
        }
        if let Some(path) = &self.graph_out {
            outputs.add(
                path,
                Export::Graph(self.graph_format.unwrap_or(GraphFormat::Snapshot)),
            )?;
        }
        let mut out = crate::batch_stdout()?;
        let (graph, ids) = self.build(&mut aligner)?;
        let consensus = match selection {
            ConsensusMethod::Robust => {
                TemplateEstimator::with_threads(threads.unwrap_or(NonZeroUsize::MIN))?
                    .robust(&graph)
            }
            _ => graph.consensus_with(selection),
        }
        .map_err(io::Error::other)?;
        outputs.write(|export, file| match export {
            Export::Msa(format) => msa(file, &graph, &ids, format),
            Export::Paths => paths(file, &graph, &ids),
            Export::Graph(GraphFormat::Snapshot) => {
                graph.dag().write_snapshot(file).map_err(codec_error)
            }
            Export::Graph(GraphFormat::Gfa) => graph.write_gfa(file).map_err(codec_error),
        })?;
        match self.output_format {
            ResultFormat::Fasta => fasta(&mut out, "consensus", &consensus.sequence)?,
            ResultFormat::Json => {
                write!(
                    out,
                    r#"{{"reads":{},"columns":{}"#,
                    graph.paths().len(),
                    graph.columns().len()
                )?;
                line::sequence(&mut out, true, "sequence", &consensus.sequence)?;
                out.write_all(b",\"walk\":")?;
                serde_json::to_writer(&mut out, &consensus.walk)?;
                out.write_all(b",\"edge_support\":")?;
                serde_json::to_writer(&mut out, &consensus.edge_support)?;
                writeln!(out, ",\"total_support\":{}}}", consensus.total_support)?;
            }
        }
        out.flush()?;
        outputs.publish()?;
        Ok(true)
    }

    fn build(&self, aligner: &mut Aligner) -> io::Result<(Graph, Vec<String>)> {
        let keep_ids = self.msa_out.is_some() || self.paths_out.is_some();
        let mut ids = Vec::new();
        if matches!(self.order, Order::Diverse) {
            let (batch, _) =
                read_batch(&self.reads, self.input_format, keep_ids.then_some(&mut ids))?;
            let graph = batch
                .build_diverse(aligner)
                .map_err(|e| at(&self.reads, io::Error::other(e)))?;
            return Ok((graph, ids));
        }
        let mut reader = Records::open(&self.reads, self.input_format)
            .map_err(|e| diagnostic::record(&self.reads, "read", 0, e))?;
        let mut graph: Option<Graph> = None;
        let mut record = Record::default();
        loop {
            let index = graph.as_ref().map_or(0, |g| g.paths().len());
            let indexed = |e| diagnostic::record(&self.reads, "read", index as u64, e);
            if !reader.next(&mut record, false).map_err(indexed)? {
                break;
            }
            let failed = |e| indexed(io::Error::other(e));
            if let Some(g) = &mut graph {
                g.add(aligner, &record.data).map_err(failed)?;
            } else {
                graph = Some(Graph::from_read(&record.data).map_err(failed)?);
            }
            if keep_ids {
                ids.try_reserve(1)
                    .map_err(|e| indexed(io::Error::other(e)))?;
                ids.push(std::mem::take(&mut record.id));
            }
        }
        let graph = graph.ok_or_else(|| {
            at(
                &self.reads,
                io::Error::new(io::ErrorKind::InvalidData, "expected at least one read"),
            )
        })?;
        Ok((graph, ids))
    }
}

fn identity(out: &mut impl Write, index: usize, id: &str) -> io::Result<()> {
    write!(out, r#"{{"read_index":{index},"read_id":"#)?;
    line::json_string(out, id)
}

fn paths(out: &mut impl Write, graph: &Graph, ids: &[String]) -> io::Result<()> {
    for (index, path) in graph.paths().enumerate() {
        identity(out, index, &ids[index])?;
        out.write_all(b",\"path\":")?;
        serde_json::to_writer(&mut *out, path)?;
        writeln!(out, "}}")?;
    }
    Ok(())
}

fn msa(out: &mut impl Write, graph: &Graph, ids: &[String], format: Rows) -> io::Result<()> {
    for (index, row) in graph.msa().enumerate() {
        match format {
            Rows::Fasta => {
                write!(out, ">{index}:")?;
                line::field(out, ids[index].as_bytes())?;
                writeln!(out)?;
                for (i, cell) in row.enumerate() {
                    if matches!(cell, Some(b'-' | b'\r' | b'\n')) || (i == 0 && cell == Some(b'>'))
                    {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!(
                                "read {index}: ambiguous aligned FASTA byte, use --msa-format jsonl"
                            ),
                        ));
                    }
                    out.write_all(&[cell.unwrap_or(b'-')])?;
                }
                writeln!(out)?;
            }
            Rows::Jsonl => {
                identity(out, index, &ids[index])?;
                out.write_all(b",\"row\":[")?;
                for (i, cell) in row.enumerate() {
                    if i != 0 {
                        out.write_all(b",")?;
                    }
                    line::number(out, true, cell)?;
                }
                writeln!(out, "]}}")?;
            }
        }
    }
    Ok(())
}
