//! Reconstruct both flanks of a disrupted repeat. When a shorter or
//! longer candidate fits all observations by containment, compare
//! nearby lengths by summing over all embeddings of the shorter word.

use super::super::{
    Consensus, Estimate, Graph, Reads, Result, alphabet,
    baseline::{reverse, subsequence},
    buffer, collect, copy, distance,
    evidence::Stats,
    filled, fit, join, period, pieces,
};
use std::cmp::Reverse;

struct Profile {
    short: Option<Vec<u8>>,
    long: Option<Vec<u8>>,
    equal: Option<Vec<u8>>,
    period: usize,
    left: usize,
    right: usize,
}

fn profile(old: &[u8], cap: &[u8], reads: &Reads) -> Result<Option<Profile>> {
    let (n, m) = (reads.len(), reads[0].len());
    let r = require!(
        period::strongest(old)?.into_iter().chain(period::strongest(cap)?).max_by_key(|v| v.covered)
    );
    if 3 * r.length() < m || r.length() < 50 || 5 * r.covered < 4 * r.length() {
        return Ok(None);
    }
    let p = r.motif.len();
    let len = 16usize.max(3 * p).div_ceil(p) * p;
    let motif = collect(r.motif.iter().copied().cycle().take(len))?;
    let fixed = reads.iter().filter(|w| w.windows(len).any(|s| s == motif)).count();
    if 4 * fixed < 3 * n {
        return Ok(None);
    }
    let backward = reverse(reads)?;
    let tail = collect(motif.iter().rev().copied())?;
    let mut last = 0;
    let mut first = None;
    for part in [3, 5, 64] {
        let need = n.div_ceil(part).max(2);
        if need == last {
            continue;
        }
        last = need;
        let Some(a) = pieces::prefix(reads, need, m, &motif)? else { continue };
        let Some(mut b) = pieces::prefix(&backward, need, m, &tail)? else { continue };
        if a.len() + b.len() > m || a.len() + b.len() < 2 * len + 8 {
            continue;
        }
        b.reverse();
        let mut q =
            Profile { short: None, long: None, equal: None, period: p, left: a.len(), right: b.len() };
        let mut prefix = buffer(3 * m / 2 + p)?;
        prefix.extend_from_slice(&a);
        while prefix.len() + b.len() <= 3 * m / 2 {
            let size = prefix.len() + b.len();
            if 3 * size >= 2 * m {
                let word = join(&[&prefix, &b])?;
                if size == m {
                    q.equal = Some(word);
                } else if size < m && reads.iter().all(|r| subsequence(&word, r)) {
                    q.short = Some(word);
                } else if size > m && reads.iter().all(|r| subsequence(r, &word)) {
                    q.long = Some(word);
                    break;
                }
            }
            prefix.extend_from_slice(&r.motif);
        }
        if q.short.is_some() || q.long.is_some() {
            return Ok(Some(q));
        }
        if first.is_none() {
            first = Some(q);
        }
    }
    Ok(first)
}

// A row accounts for a fixed number of copies. Column j means
// j deletions. Extending the open run is free.
fn minimum(s: &[u8], t: &[u8]) -> Result<Option<usize>> {
    let gap = require!(t.len().checked_sub(s.len()));
    let unreachable = t.len() + 2;
    let mut row = filled(gap + 1, 1)?;
    row[0] = 0;
    for (i, &b) in s.iter().enumerate() {
        let mut open = unreachable;
        let mut best = unreachable;
        for j in 0..=gap {
            let paired = if b == t[i + j] { row[j] } else { unreachable };
            open = open.min(best + 1);
            best = open.min(paired);
            row[j] = best;
        }
    }
    Ok((row[gap] < unreachable).then_some(row[gap]))
}

// Missing eleven-byte windows supported by a strict majority of
// distinct read indices. Count multiple occurrences in one read once.
fn missing(w: &[u8], reads: &Reads) -> Result<usize> {
    let mut available = collect(w.windows(11))?;
    available.sort_unstable();
    let mut other = collect(reads.iter().enumerate().flat_map(|(i, r)| {
        r.windows(11).filter(|x| available.binary_search(x).is_err()).map(move |x| (x, 1u64 << i))
    }))?;
    other.sort_unstable();
    Ok(other
        .chunk_by(|a, b| a.0 == b.0)
        .filter(|g| {
            let mask = g.iter().fold(0u64, |x, v| x | v.1);
            2 * mask.count_ones() as usize > reads.len()
        })
        .count())
}

struct Support {
    cost: usize,
    peak: usize,
    total: usize,
    single: bool,
    distinct: usize,
    purity: usize,
    clipped: usize,
}

fn support(w: &[u8], reads: &Reads, p: usize) -> Result<Support> {
    let (n, m) = (reads.len(), reads[0].len());
    let (mut total, mut peak, mut single) = (0, 0, false);
    let mut residual = [0isize; 256];
    let mut repeat = 0usize;
    for r in reads {
        let cost = if w.len() < m { minimum(w, r)? } else { minimum(r, w)? };
        if let Some(x) = cost {
            total += x;
            peak = peak.max(x);
            single |= x == 1;
        }
        let mut run = 0;
        for i in p..m {
            if r[i] == r[i - p] {
                run += 1;
                repeat += usize::from(run >= 5);
            } else {
                run = 0;
            }
        }
        for &c in r {
            residual[c as usize] += 1;
        }
        for &c in w {
            residual[c as usize] -= 1;
        }
    }
    let high = residual.iter().map(|x| x.unsigned_abs()).max().unwrap();
    let mut unique = collect(reads.iter())?;
    unique.sort_unstable();
    unique.dedup();
    Ok(Support {
        cost: Stats::scan(w, reads)?.cost,
        peak,
        total,
        single,
        distinct: unique.len(),
        purity: 1000 * repeat / (m * n),
        clipped: 1000 * high / (n * w.len().abs_diff(m)).max(1),
    })
}

// For k deletion runs there are C(deleted-1,k-1) C(copied+1,k)
// masks. Use the ratio of consecutive terms.
fn partition(copied: usize, deleted: usize, rho: f64) -> f64 {
    if deleted == 0 {
        return 1.;
    }
    let mut term = rho * (copied + 1) as f64;
    let mut sum = term;
    for k in 1..deleted.min(copied + 1) {
        term *= rho * ((deleted - k) * (copied + 1 - k)) as f64 / (k * (k + 1)) as f64;
        sum += term;
    }
    sum
}

// Only a copied byte can start a new deletion run after the prefix.
fn mass(s: &[u8], t: &[u8], rho: f64) -> Result<f64> {
    let d = t.len() - s.len();
    let mut row = filled(d + 1, rho)?;
    row[0] = 1.;
    for (i, &b) in s.iter().enumerate() {
        let (mut open, mut paired) = (0., 0.);
        for j in 0..=d {
            open += rho * paired;
            paired = if b == t[i + j] { row[j] } else { 0. };
            row[j] = open + paired;
        }
    }
    Ok(row[d])
}

fn likelihood(w: &[u8], reads: &Reads, k: usize) -> Result<Option<i64>> {
    let m = reads[0].len();
    let d = w.len().abs_diff(m);
    let n = w.len().min(m);
    let rho = (9. / ((n + 1) * d) as f64).min(1.);
    let z = partition(n, d, rho).ln();
    let extra = if w.len() < m { d as f64 * (k as f64).ln() } else { 0. };
    let mut log = 0.;
    for r in reads {
        let f = if w.len() < m { mass(w, r, rho)? } else { mass(r, w, rho)? };
        if f <= 0. {
            return Ok(None);
        }
        log += f.ln() - z - extra;
    }
    Ok(log.is_finite().then(|| fit::threshold(log)))
}

fn alternatives(q: &Profile, w: &[u8], reads: &Reads) -> Result<Option<Vec<u8>>> {
    let m = reads[0].len();
    let k = alphabet(reads)?.len();
    let mut best = None;
    for steps in 0..=4 {
        let d = steps * q.period;
        let i = q.left;
        let word = if steps == 0 {
            copy(w)?
        } else if w.len() < m && w.len() >= i + q.right + d && 3 * (w.len() - d) >= 2 * m {
            join(&[&w[..i], &w[i + d..]])?
        } else if w.len() > m && 2 * (w.len() + d) <= 3 * m {
            let more = collect(w[i - q.period..i].iter().copied().cycle().take(d))?;
            join(&[&w[..i], &more, &w[i..]])?
        } else {
            continue;
        };
        if let Some(value) = likelihood(&word, reads, k)? {
            let key = (value, Reverse(steps));
            if best.as_ref().is_none_or(|(old, _)| key > *old) {
                best = Some((key, word));
            }
        }
    }
    Ok(best.map(|(_, w)| w))
}

pub(super) fn estimate(
    g: &Graph,
    old: &Consensus,
    cap: &Consensus,
    reads: &Reads,
    current: &[u8],
) -> Result<Option<Estimate>> {
    let q = require!(profile(&old.sequence, &cap.sequence, reads)?);
    if q.long.is_some() && q.short.is_some() {
        return Ok(None);
    }
    let (n, m) = (reads.len(), reads[0].len());
    let cost = Stats::scan(current, reads)?.cost;
    if cost == 0 {
        return Ok(None);
    }
    let mut selected = None;
    if let Some(w) = q.short.as_ref().or(q.long.as_ref()) {
        let h = support(w, reads, q.period)?;
        let sparse = h.peak <= m.ilog2() as usize
            && h.total <= 4 * n
            && 5 * h.distinct >= 3 * n
            && h.purity >= 340
            && missing(w, reads)? <= 6;
        let forward = if w.len() < m {
            6 * h.cost <= 7 * cost
                && h.clipped < 460
                && (current.len() >= w.len() || !reads.iter().all(|r| subsequence(current, r)))
                && current.len() < m
                && 3 * (m - current.len()) >= 2 * (m - w.len())
        } else {
            4 * h.cost <= 7 * cost && q.period > 1
        };
        if sparse && forward && (h.single || n >= 9 && h.peak >= 5) {
            selected = Some(require!(alternatives(&q, w, reads)?));
        } else if h.peak < 2 * m.ilog2() as usize {
            return Ok(None);
        }
    }
    let word = if let Some(v) = selected {
        v
    } else {
        let w = require!(q.equal);
        let h = support(&w, reads, q.period)?;
        if 5 * h.cost > 7 * cost
            || h.cost > cost && q.short.is_some()
            || missing(&w, reads)? > 6
            || h.purity < 340
            || 10 * h.distinct < 7 * n
        {
            return Ok(None);
        }
        w
    };
    let v = Estimate::projected(g, word, cap, cap)?;
    if v.word.len() != m
        && 2 * distance(&v.answer.sequence, &v.word)? > v.word.len().abs_diff(m) + q.period
    {
        return Ok(None);
    }
    Ok(Some(v))
}

#[test]
fn all_small_deletion_masks() {
    use std::collections::BTreeMap;
    for n in 0..=6 {
        for bits in 0..1usize << n {
            let word: Vec<_> = (0..n).map(|i| ((bits >> i) & 1) as u8).collect();
            let mut options = BTreeMap::new();
            let mut total = vec![0.; n + 1];
            for mask in 0..1usize << n {
                let mut s = vec![];
                let mut runs = 0;
                let mut prev = false;
                for (i, &b) in word.iter().enumerate() {
                    let removed = mask & (1 << i) != 0;
                    if !removed {
                        s.push(b);
                    }
                    runs += usize::from(removed && !prev);
                    prev = removed;
                }
                let p = 0.25f64.powi(runs as i32);
                total[s.len()] += p;
                let entry = options.entry(s).or_insert((usize::MAX, 0.));
                entry.0 = entry.0.min(runs);
                entry.1 += p;
            }
            for (s, (runs, p)) in options {
                assert_eq!(minimum(&s, &word).unwrap(), Some(runs));
                assert_eq!(mass(&s, &word, 0.25).unwrap(), p);
            }
            for (i, v) in total.into_iter().enumerate() {
                assert!((partition(i, n - i, 0.25) - v).abs() < 1e-12);
            }
        }
    }
}
