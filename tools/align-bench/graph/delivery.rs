//! Extra probes for graph.py batch. Keep counters out of the timed passes.
use super::*;
use std::{num::NonZeroUsize, sync::atomic::AtomicBool};

// The iterator takes an input view for byte accounting, then at least
// one more to compute the slot. Both revisions join before yielding.
// Count each admitted query only once, even if a scheduler asks again.
struct Tracked<'a> {
    query: &'a [u8],
    seen: AtomicBool,
    started: AtomicBool,
    issued: &'a AtomicUsize,
}

impl batch::Query for Tracked<'_> {
    fn request(&self, bound: Option<usize>) -> (&[u8], Option<usize>) {
        if self.seen.swap(true, Relaxed) && !self.started.swap(true, Relaxed) {
            self.issued.fetch_add(1, Relaxed);
        }
        (self.query, bound)
    }
}

fn worker(records: usize) -> batch::Aligner {
    let mut a = batch::Aligner::new(Default::default()).unwrap();
    a.set_batch_limits(
        NonZeroUsize::new(records).unwrap(),
        NonZeroUsize::new(1 << 20).unwrap(),
    );
    a
}

fn capacity(p: &Placement) -> (usize, usize) {
    let h = &p.alignment;
    (
        h.walk.capacity() * size_of::<usize>(),
        h.runs.capacity() * size_of::<bitfront::Run>(),
    )
}

fn memory(dag: &Dag, q: &[u8], want: &Placement, count: usize, limit: usize, slice: bool) {
    let issued = AtomicUsize::new(0);
    let reads = vec![q; count];
    let mut high = (0, 0, 0);
    let threads = rayon::current_num_threads();
    let floor = heap::live();
    heap::reset();
    let mut a = worker(limit);
    if slice {
        let rows = a.align_batch(&reads, dag);
        assert_eq!(rows.len(), count);
        for row in rows {
            let p = row.unwrap().unwrap();
            assert_eq!(&p, want);
            let (walk, runs) = capacity(&p);
            high.0 += 1;
            high.1 += walk;
            high.2 += runs;
        }
    } else {
        let source = reads.iter().map(|q| Tracked {
            query: q,
            seen: AtomicBool::new(false),
            started: AtomicBool::new(false),
            issued: &issued,
        });
        let mut completed = 0;
        let mut window = (0, 0, 0);
        let mut stream = a.alignments_against(source, dag);
        for i in 0..count {
            let p = stream.next().unwrap().unwrap().unwrap();
            assert_eq!(&p, want);
            if i == completed {
                completed = issued.load(Relaxed);
                assert!(completed > i);
                window = (completed - i, 0, 0);
            }
            assert_eq!(issued.load(Relaxed), completed);
            let (walk, runs) = capacity(&p);
            window.1 += walk;
            window.2 += runs;
            if window.1 + window.2 > high.1 + high.2 {
                high = window;
            }
        }
        assert!(stream.next().is_none());
    }
    let usage = heap::read(floor);
    drop(a);
    let residual = heap::live() - floor;
    let kind = if slice { "slice" } else { "stream" };
    println!(
        "window\twalk\t{threads}\t{kind}\t{limit}\t{count}\t{}\t{}\t{}\t{}\t{}\t{residual}",
        high.0,
        high.1,
        high.2,
        usage.peak,
        usage.live - residual
    );
}

// Exceed the per-worker estimate with a single deletion run, drop the
// iterator early and reuse the same worker on a different, small target.
fn recovery() {
    fn chain(n: usize) -> Dag {
        let mut b = bitfront::graph::DagBuilder::new();
        b.sequence(&vec![b'A'; n]);
        b.build().unwrap()
    }
    let n = (2 << 20) / size_of::<usize>() + 1;
    let large = chain(n);
    let small = chain(8);
    let floor = heap::live();
    heap::reset();
    let mut a = worker(1024);
    let mut paths = a.alignments_against(["", ""], &large);
    let hit = paths.next().unwrap().unwrap().unwrap();
    assert_eq!(hit.alignment.score, n + 5);
    assert!(hit.alignment.walk.iter().copied().eq(1..=n));
    let (ids, runs) = capacity(&hit);
    let first = heap::read(floor);
    drop(paths);
    let owned = heap::live() - floor;
    drop(hit);
    let idle = heap::live() - floor;
    heap::reset();
    let hit = a
        .alignments_against(["AAAAAAAA"], &small)
        .next()
        .unwrap()
        .unwrap()
        .unwrap();
    assert_eq!(hit.alignment.score, 0);
    assert!(hit.alignment.walk.iter().copied().eq(1..=8));
    drop(hit);
    let next = heap::read(floor);
    drop(a);
    let residual = heap::live() - floor;
    println!(
        "recovery\t{n}\t{ids}\t{runs}\t{}\t{}\t{owned}\t{idle}\t{}\t{}\t{residual}",
        first.peak, first.live, next.peak, next.live
    );
}

pub fn walk(plan: &Plan) {
    if cfg!(heap) {
        plan.single.install(recovery);
    }
    let word = b"ACGT".repeat(2048);
    let mut builder = bitfront::graph::DagBuilder::new();
    builder.sequence(&word);
    let dag = builder.build().unwrap();
    let q = &word[..32];
    let mut scalar = Aligner::new(2, 5, 1).unwrap();
    let want = scalar_path(&mut scalar, &dag, Request::new(q, None)).unwrap();
    assert_eq!(want.alignment.score, 8165);
    assert_eq!(want.alignment.query, 0..32);
    assert_eq!((want.start, want.end), (SOURCE, 8192));
    assert!(want.alignment.walk.iter().copied().eq(1..=8192));
    assert_eq!(plain(&want).runs, [(b'D', 8160), (b'=', 32)]);
    let reads = vec![Request::new(q, None); 1024];
    if !cfg!(heap) {
        println!("case\twalk\t1024\t32768\t32\t32\t32\t8192\t8193\t0");
    }
    for pool in [&plan.single, &plan.multi] {
        pool.install(|| {
            if cfg!(heap) {
                for (count, limit) in [
                    (1024, 1),
                    (1024, 16),
                    (1024, 128),
                    (1024, 1024),
                    (2048, 2048),
                    (4097, 2048),
                ] {
                    memory(&dag, q, &want, count, limit, false);
                }
                memory(&dag, q, &want, 1024, 1, true);
            } else {
                let mut a = worker(1024);
                let mut paths = a.alignments_against(&reads, &dag);
                for _ in &reads {
                    assert_eq!(paths.next().unwrap().unwrap().as_ref(), Some(&want));
                }
                assert!(paths.next().is_none());
                drop(paths);
                assert!(
                    a.scores_against(&reads, &dag)
                        .eq(std::iter::repeat_n(Ok(Some(8165)), 1024))
                );
                let n = rayon::current_num_threads();
                for r in 0..plan.rounds {
                    let start = Instant::now();
                    let mut paths = a.alignments_against(&reads, &dag);
                    black_box(paths.next().unwrap().unwrap());
                    let first = start.elapsed().as_nanos();
                    for p in paths {
                        black_box(p.unwrap());
                    }
                    let total = start.elapsed().as_nanos();
                    println!("first\twalk\tfirst-{n}\t{r}\t1\t{first}");
                    println!("first\twalk\tall-{n}\t{r}\t1\t{total}");
                }
            }
        });
    }
}

// Each cold write sees a freshly reloaded target. Preparation, buffer
// allocation and interpreting the snapshot are outside the observation.
pub fn index(plan: &Plan, name: &str, target: &Target, q: &Record, p: &Placement) {
    let mut snapshot = vec![];
    target.write_snapshot(&mut snapshot).unwrap();
    let mut out = BufWriter::new(Sink::default());
    let emit = |t: &Target, w: &mut BufWriter<Sink>| {
        assert!(t.write_gaf(w, &q.id, &q.data, Some(p)).unwrap());
    };
    if cfg!(heap) {
        let t = Target::read_snapshot(&snapshot[..]).unwrap();
        let floor = heap::live();
        heap::reset();
        emit(&t, &mut out);
        let usage = heap::read(floor);
        heap::reset();
        emit(&t, &mut out);
        let warm = heap::read(floor);
        println!(
            "index\t{name}\t{}\t{}\t{}\t{}",
            usage.peak, usage.live, usage.requests, warm.requests
        );
    } else {
        for r in 0..plan.rounds {
            let mut total = 0;
            let passes = 128;
            for _ in 0..passes {
                let t = Target::read_snapshot(&snapshot[..]).unwrap();
                let start = Instant::now();
                emit(&t, &mut out);
                total += start.elapsed().as_nanos();
                out.flush().unwrap();
            }
            println!("first\t{name}\tgaf\t{r}\t{passes}\t{total}");
        }
    }
    black_box(out.get_ref().0);
}
