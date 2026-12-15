use crate::{
    Mode, affine, heap,
    path::check_edits,
    timing::{Measurement, median, samples},
    workload::SplitMix64,
};
use bitfront::{
    Alignment, Op,
    search::{Options, Searcher, Strand},
};
use pa_types::CigarOp;
use sassy::profiles::{Dna, Iupac};
use std::{
    env, fs,
    hash::{DefaultHasher, Hash, Hasher},
    hint::black_box,
    io::{self, Read, Seek, SeekFrom},
    process::Stdio,
};

const ARCH: &str = if cfg!(all(target_arch = "aarch64", target_feature = "neon")) {
    "arm64"
} else if cfg!(all(
    target_arch = "x86_64",
    target_feature = "avx512f",
    target_feature = "avx512bw"
)) {
    "avx512"
} else if cfg!(all(target_arch = "x86_64", target_feature = "avx2")) {
    "avx2"
} else if cfg!(target_arch = "x86_64") {
    "x86_64"
} else {
    panic!("build with -C target-cpu=native on ARM64 or x86-64")
};

enum Pass<'a> {
    Heap(heap::Probe),
    Time(std::str::Lines<'a>),
}

impl Pass<'_> {
    fn report<const N: usize>(&mut self, case: &str, engines: [&str; N], rows: Measurement<N>) {
        match (self, rows) {
            (Self::Heap(_), Measurement::Heap(bytes)) => {
                for (engine, peak) in engines.into_iter().zip(bytes) {
                    println!("{ARCH},{case},{engine},{peak}");
                }
            }
            (Self::Time(peaks), Measurement::Time(samples)) => {
                for (engine, row) in engines.into_iter().zip(samples) {
                    // Check the workload, hit count and engine, not just row order.
                    let key = format!("{ARCH},{case},{engine}");
                    let (id, peak) = peaks.next().expect("missing heap row").rsplit_once(',').unwrap();
                    assert_eq!(id, key, "heap and timing workloads differ");
                    print!("{key},{}", median(row));
                    for ns in row {
                        print!(",{ns}");
                    }
                    println!(",{peak}");
                }
            }
            _ => unreachable!("measurement from the wrong pass"),
        }
    }
}

fn check_bitfront(q: &[u8], t: &[u8], a: &Alignment) {
    check_edits(
        q,
        &t[a.target.clone()],
        a.score,
        a.runs.iter().map(|r| (r.op, r.len)),
    );
}

// Both checks receive the pattern oriented along the forward record. Sassy2
// reports reverse-strand CIGARs in the original pattern's direction.
fn check_sassy(q: &[u8], t: &[u8], a: &sassy::Match) -> usize {
    assert_eq!((a.pattern_start, a.pattern_end), (0, q.len()));
    let span = &t[a.text_start..a.text_end];
    let score = usize::try_from(a.cost).unwrap();
    let runs = a.cigar.ops.iter().map(|r| {
        let op = match r.op {
            CigarOp::Match => Op::Match,
            CigarOp::Sub => Op::Mismatch,
            CigarOp::Ins => Op::Insert,
            CigarOp::Del => Op::Delete,
        };
        (op, r.cnt as usize)
    });
    match a.strand {
        sassy::Strand::Fwd => check_edits(q, span, score, runs),
        sassy::Strand::Rc => check_edits(q, span, score, runs.rev()),
    }
    score
}

const RECORD_BP: usize = 1024;
const RECORDS: usize = 64;

fn batch(seed: usize, bp: usize, edits: usize) -> (Vec<u8>, Vec<u8>) {
    let mut rng = SplitMix64::held_out(seed);
    let q = rng.sequence(bp, b"ACGT");
    let mut data = rng.sequence(RECORDS * RECORD_BP, b"ACGT");
    let mut left = RECORDS / 2;
    for (i, t) in data.chunks_exact_mut(RECORD_BP).enumerate() {
        if rng.below(RECORDS - i) < left {
            left -= 1;
            let copy = rng.edited(&q, edits, false);
            let start = rng.below(t.len() - copy.len() + 1);
            t[start..start + copy.len()].copy_from_slice(&copy);
        }
    }
    (q, data)
}

fn best_hits(pass: &mut Pass<'_>, bp: usize, edits: usize, k: usize) {
    let inputs = std::array::from_fn::<_, 4, _>(|seed| batch(seed, bp, edits));
    let batches = inputs
        .each_ref()
        .map(|(q, data)| (q.as_slice(), data.chunks_exact(RECORD_BP).collect::<Vec<_>>()));
    let make = || sassy::Searcher::<Dna>::new_fwd().only_best_match();
    let mut single = make();
    let mut many = make();
    let mut hits = 0;
    for (q, texts) in &batches {
        let mut batched = [None; RECORDS];
        for a in many.search_texts(q, texts, k) {
            let score = check_sassy(q, texts[a.text_idx], &a);
            assert!(batched[a.text_idx].replace(score).is_none());
        }
        for (i, &t) in texts.iter().enumerate() {
            let expected = Mode::Infix.rust_edlib(q, t, None).filter(|&d| d <= k);
            let bf = bitfront::infix_align_at_most(q, t, k).unwrap();
            assert_eq!(bf.as_ref().map(|a| a.score), expected);
            if let Some(a) = bf {
                check_bitfront(q, t, &a);
            }
            let found = single.search(q, t, k);
            assert!(found.len() <= 1);
            assert_eq!(found.first().map(|a| check_sassy(q, t, a)), expected);
            assert_eq!(batched[i], expected);
            hits += usize::from(expected.is_some());
        }
    }
    let records = batches.len() * RECORDS;
    let bitfront = |_: &mut ()| {
        for &(q, ref texts) in black_box(&batches) {
            for &t in texts {
                black_box(bitfront::infix_align_at_most(q, t, k).unwrap());
            }
        }
    };
    let search = |s: &mut sassy::Searcher<Dna>| {
        for &(q, ref texts) in black_box(&batches) {
            for &t in texts {
                black_box(s.search(q, t, k));
            }
        }
    };
    let search_texts = |s: &mut sassy::Searcher<Dna>| {
        for &(q, ref texts) in black_box(&batches) {
            black_box(s.search_texts(q, texts, k));
        }
    };
    let rows = match pass {
        Pass::Heap(probe) => Measurement::Heap([
            probe.peak(|| (), bitfront),
            probe.peak(make, search),
            probe.peak(make, search_texts),
        ]),
        Pass::Time(_) => Measurement::Time(samples(records, |engine| match engine {
            0 => bitfront(&mut ()),
            1 => search(&mut single),
            2 => search_texts(&mut many),
            _ => unreachable!(),
        })),
    };
    pass.report(
        &format!("Sassy,record,1,{bp},{k},,{records},{RECORD_BP},{hits}"),
        ["Bitfront", "search", "search_texts"],
        rows,
    );
}

const RECORD_COUNT: usize = 16;
const SLICE_BP: usize = 1 << 20;

// CI fetches just these contiguous, uppercase windows in chromosome order.
// A smoke run uses the same start of each record, not a prefix of the file.
fn windows(path: &str, smoke: bool) -> io::Result<Vec<Vec<u8>>> {
    let mut file = fs::File::open(path)?;
    if file.metadata()?.len() != (RECORD_COUNT * SLICE_BP) as u64 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "expected 16 GRCh38 windows of 1 MiB each",
        ));
    }
    let len = if smoke { 16 * 1024 } else { SLICE_BP };
    let mut texts = Vec::with_capacity(RECORD_COUNT);
    for i in 0..RECORD_COUNT {
        if smoke {
            file.seek(SeekFrom::Start((i * SLICE_BP) as u64))?;
        }
        let mut text = vec![0; len];
        file.read_exact(&mut text)?;
        texts.push(text);
    }
    Ok(texts)
}

// Seek directly to the selected windows in the indexed, uncompressed FASTA.
fn reference(path: &str) -> io::Result<Vec<Vec<u8>>> {
    let mut file = fs::File::open(path)?;
    let index = fs::read_to_string(format!("{path}.fai"))?;
    let mut texts = Vec::new();
    for (i, row) in index.lines().take(RECORD_COUNT).enumerate() {
        let mut fields = row.split_whitespace();
        assert_eq!(fields.next().unwrap(), format!("chr{}", i + 1));
        let [len, offset, width, stride] =
            std::array::from_fn(|_| fields.next().unwrap().parse::<usize>().unwrap());
        let mut t = Vec::new();
        for start in [10_000_000, 40_000_000] {
            assert!(start + SLICE_BP <= len);
            file.seek(SeekFrom::Start(
                (offset + start / width * stride + start % width) as u64,
            ))?;
            let breaks = (start % width + SLICE_BP - 1) / width;
            t.resize(SLICE_BP + breaks * (stride - width), 0);
            file.read_exact(&mut t)?;
            t.retain(|&c| !c.is_ascii_whitespace());
            t.make_ascii_uppercase();
            if !t.iter().all(|&c| c == b'N') {
                break;
            }
        }
        assert_eq!(t.len(), SLICE_BP);
        texts.push(t);
    }
    Ok(texts)
}

fn panels(pass: &mut Pass<'_>, texts: &[Vec<u8>]) {
    assert_eq!(texts.len(), RECORD_COUNT);
    assert!(texts.iter().flatten().all(|c| b"ACGT".contains(c)));
    let mut rng = SplitMix64::held_out(0);
    let queries: Vec<_> = texts
        .iter()
        .cycle()
        .take(128)
        .map(|t| {
            let start = rng.below(t.len() - 23 + 1);
            t[start..start + 23].to_vec()
        })
        .collect();
    let mut hash = DefaultHasher::new();
    (texts, &queries).hash(&mut hash);
    eprintln!("Sassy2 input fingerprint: {:016x}", hash.finish());
    let patterns: Vec<_> = queries.iter().map(Vec::as_slice).collect();
    for n in [8, 16, 24, 32, 48, 64, 128] {
        let make_panel = || Searcher::new(&patterns[..n], 3, Options::default()).unwrap();
        let make_v2 = || {
            let v2 = sassy::Searcher::<Iupac>::new_rc().with_max_n_frac(0.2);
            let encoded = v2.encode_patterns(&queries[..n]);
            (v2, encoded)
        };
        let mut panel = make_panel();
        let mut sassy = make_v2();
        let (v2, encoded) = &mut sassy;
        let mut hits = 0;
        for (i, t) in texts.iter().enumerate() {
            // Starts can differ on tied paths. Compare the full multiset of
            // (pattern, strand, end, cost) per record, not just the hit count.
            let mut bf = Vec::new();
            for h in panel.search_prepared(std::slice::from_ref(t)).unwrap() {
                let q = panel.pattern(h.pattern_index, h.strand).unwrap();
                check_bitfront(q, t, &h.alignment);
                bf.push((
                    h.pattern_index,
                    h.strand == Strand::Reverse,
                    h.alignment.target.end,
                    h.alignment.score,
                ));
            }
            let mut other = Vec::new();
            for h in v2.search_encoded_patterns(encoded, t, 3) {
                let rc = h.strand == sassy::Strand::Rc;
                let q = panel
                    .pattern(h.pattern_idx, if rc { Strand::Reverse } else { Strand::Forward })
                    .unwrap();
                other.push((h.pattern_idx, rc, h.text_end, check_sassy(q, t, h)));
            }
            bf.sort_unstable();
            other.sort_unstable();
            assert!(
                bf == other,
                "Sassy2 mismatch: {n} patterns, record {i}, {} vs {} hits",
                bf.len(),
                other.len()
            );
            hits += bf.len();
        }
        let bitfront = |panel: &mut Searcher<'_>| {
            for t in black_box(texts) {
                black_box(panel.search_prepared(std::slice::from_ref(t)).unwrap());
            }
        };
        let search = |(v2, encoded): &mut (sassy::Searcher<Iupac>, sassy::EncodedPatterns<Iupac>)| {
            for t in black_box(texts) {
                black_box(v2.search_encoded_patterns(encoded, t, 3));
            }
        };
        let rows = match pass {
            Pass::Heap(probe) => Measurement::Heap([
                probe.peak(make_panel, bitfront),
                probe.peak(make_v2, search),
            ]),
            Pass::Time(_) => Measurement::Time(samples(1, |engine| {
                if engine == 0 { bitfront(&mut panel); } else { search(&mut sassy); }
            })),
        };
        pass.report(
            &format!("Sassy2,scan,{n},23,3,,{},{},{hits}", texts.len(), texts[0].len()),
            ["Bitfront", "search_encoded_patterns"],
            rows,
        );
    }
}

pub fn run_figures() -> io::Result<()> {
    enum Input<'a> {
        Sassy,
        Windows(&'a str, bool),
        Indexed(&'a str),
    }
    let args: Vec<_> = env::args().skip(1).filter(|s| s != "--bench").collect();
    let input = match args.as_slice() {
        [flag] if flag == "--sassy" => Input::Sassy,
        [path] if !path.starts_with("--") => Input::Indexed(path),
        [flag, path] if flag == "--windows" => Input::Windows(path, false),
        [flag, path, smoke] if flag == "--windows" && smoke == "--smoke" => Input::Windows(path, true),
        _ => return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "expected indexed GRCh38 FASTA path, --sassy or --windows FILE [--smoke]",
        )),
    };
    assert_eq!(
        env::var("RAYON_NUM_THREADS").as_deref(),
        Ok("1"),
        "set RAYON_NUM_THREADS=1"
    );
    let heap_csv;
    let mut pass = if heap::in_worker() {
        Pass::Heap(heap::Probe::load()?)
    } else {
        eprintln!("Native build: {ARCH}");
        let mut child = heap::worker()?;
        // The heap worker runs in OUT_DIR, so resolve file arguments here.
        match input {
            Input::Sassy => { child.arg("--sassy"); }
            Input::Windows(path, smoke) => {
                child.arg("--windows").arg(env::current_dir()?.join(path));
                if smoke { child.arg("--smoke"); }
            }
            Input::Indexed(path) => { child.arg(env::current_dir()?.join(path)); }
        }
        let output = child.stderr(Stdio::inherit()).output()?;
        if !output.status.success() {
            return Err(io::Error::other(format!("heap measurement failed: {}", output.status)));
        }
        heap_csv = String::from_utf8(output.stdout).map_err(io::Error::other)?;
        println!(
            "arch,comparison,unit,patterns,pattern_bp,k,template_bp,records,target_bp,hits,engine,median_ns,ns1,ns2,ns3,ns4,ns5,ns6,ns7,ns8,ns9,peak_heap_bytes"
        );
        Pass::Time(heap_csv.lines())
    };
    for (bp, edits, k) in [
        (24, 2, 2),
        (64, 3, 3),
        (65, 3, 3),
        (128, 6, 6),
        (128, 6, 7),
        (128, 6, 8),
        (256, 13, 13),
    ] {
        best_hits(&mut pass, bp, edits, k);
    }
    if let Input::Windows(path, smoke) = input {
        panels(&mut pass, &windows(path, smoke)?);
    } else if let Input::Indexed(path) = input {
        panels(&mut pass, &reference(path)?);
        for bp in [1000, 2000, 5000, 10000, 20000, 50000, 100000] {
            let probe = match &pass {
                Pass::Heap(p) => Some(p),
                Pass::Time(_) => None,
            };
            let rows = affine::global_paths(bp, probe);
            pass.report(
                &format!("WFA2-lib,pair,,,,{bp},4,{bp},"),
                ["Bitfront", "Singletrack", "BiWFA"],
                rows,
            );
        }
    }
    if let Pass::Time(mut peaks) = pass {
        assert!(peaks.next().is_none(), "unexpected extra heap row");
    }
    Ok(())
}
