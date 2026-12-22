//! Exact global gap fills for the patched minimap2 in the parent directory.
//! Each mapping thread keeps one aligner and its scratch space.

use bitfront::{
    Op,
    affine::{Aligner, Gap, Mode},
};
use std::{cell::RefCell, slice};

/// minimap2's match reward and mismatch, then open and extend for each piece.
type Scheme = [i32; 6];

struct Fill {
    scheme: Scheme,
    aligner: Aligner,
    words: Vec<u32>,
}

impl Fill {
    // With fixed ends, 2S = A(n+m) - 2(A+B)X - sum[2O + (2E+A)k]. The aligner
    // divides by any common factor itself and reports costs in these units.
    fn new(scheme: Scheme) -> Option<Self> {
        if scheme[0] <= 0 || scheme.iter().any(|v| !(0..=1 << 16).contains(v)) {
            return None;
        }
        let [a, b, o, e, p, f] = scheme.map(|v| v as usize);
        let first = Gap { open: 2 * o, extend: 2 * e + a };
        let second = Gap { open: 2 * p, extend: 2 * f + a };
        let mismatch = 2 * (a + b);
        let aligner = if first == second {
            Aligner::new(mismatch, first.open, first.extend)
        } else {
            Aligner::two_piece(mismatch, first, second)
        };
        Some(Self { scheme, aligner: aligner.ok()?, words: Vec::new() })
    }

    /// Return the similarity and leave a packed M/I/D CIGAR in `words`.
    fn run(&mut self, q: &[u8], t: &[u8]) -> Option<i32> {
        // An ambiguous column has its own score, even when both bytes agree.
        if q.is_empty() || t.is_empty() || !q.iter().chain(t).fold(true, |ok, &c| ok & (c < 4)) {
            return None;
        }
        let hit = self.aligner.align(q, t, Mode::Global).ok()?;
        let twice = i64::from(self.scheme[0]) * (q.len() + t.len()) as i64 - hit.score as i64;
        self.words.clear();
        for run in &hit.runs {
            let op = match run.op {
                Op::Match | Op::Mismatch => 0,
                Op::Insert => 1,
                Op::Delete => 2,
            };
            let len = (run.len as u32) << 4;
            match self.words.last_mut() {
                Some(last) if *last & 15 == op => *last += len,
                _ => self.words.push(len | op),
            }
        }
        i32::try_from(twice / 2).ok()
    }
}

thread_local!(static FILL: RefCell<Option<Fill>> = const { RefCell::new(None) });

/// Align `query` to `target`, encoded as 0..=3 for ACGT. Return 0 to decline,
/// otherwise the number of CIGAR words. They stay valid until this thread's
/// next call.
///
/// # Safety
/// `scheme` holds six values, the sequences hold `qlen` and `tlen` bytes and
/// the outputs are writable.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn bf_fill(
    scheme: *const i32, qlen: i32, query: *const u8, tlen: i32, target: *const u8,
    score: *mut i32, cigar: *mut *const u32,
) -> i32 {
    let (Ok(n), Ok(m)) = (usize::try_from(qlen), usize::try_from(tlen)) else { return 0 };
    if n == 0 || m == 0 {
        return 0;
    }
    let (scheme, q, t) = unsafe {
        (*scheme.cast::<Scheme>(), slice::from_raw_parts(query, n), slice::from_raw_parts(target, m))
    };
    FILL.with_borrow_mut(|slot| {
        if slot.as_ref().is_none_or(|fill| fill.scheme != scheme) {
            *slot = Fill::new(scheme);
        }
        let Some(fill) = slot else { return 0 };
        let Some(similarity) = fill.run(q, t) else { return 0 };
        unsafe {
            *score = similarity;
            *cigar = fill.words.as_ptr();
        }
        fill.words.len() as i32
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const HIFI: Scheme = [1, 4, 6, 2, 26, 1];
    const ONT: Scheme = [2, 4, 4, 2, 24, 1];
    const SINGLE: Scheme = [2, 4, 4, 2, 4, 2];

    fn gap(s: Scheme, k: usize) -> i32 {
        let k = k as i32;
        (s[2] + s[3] * k).min(s[4] + s[5] * k)
    }

    // Cubic and direct: every cell tries every length of a final gap.
    fn oracle(s: Scheme, q: &[u8], t: &[u8]) -> i32 {
        let mut h = vec![vec![i32::MIN / 2; t.len() + 1]; q.len() + 1];
        h[0][0] = 0;
        for i in 0..=q.len() {
            for j in 0..=t.len() {
                let mut best = h[i][j];
                if i > 0 && j > 0 {
                    best = best.max(h[i - 1][j - 1] + if q[i - 1] == t[j - 1] { s[0] } else { -s[1] });
                }
                best = (1..=i).fold(best, |v, k| v.max(h[i - k][j] - gap(s, k)));
                h[i][j] = (1..=j).fold(best, |v, k| v.max(h[i][j - k] - gap(s, k)));
            }
        }
        h[q.len()][t.len()]
    }

    fn replay(s: Scheme, q: &[u8], t: &[u8], words: &[u32]) -> i32 {
        let (mut i, mut j, mut score) = (0, 0, 0);
        for w in words {
            let k = (w >> 4) as usize;
            match w & 15 {
                0 => {
                    score += q[i..i + k].iter().zip(&t[j..j + k])
                        .map(|(x, y)| if x == y { s[0] } else { -s[1] }).sum::<i32>();
                    (i, j) = (i + k, j + k);
                }
                1 => (i, score) = (i + k, score - gap(s, k)),
                2 => (j, score) = (j + k, score - gap(s, k)),
                op => panic!("operation {op}"),
            }
        }
        assert_eq!((i, j), (q.len(), t.len()));
        score
    }

    fn call(s: Scheme, q: &[u8], t: &[u8]) -> Option<(i32, Vec<u32>)> {
        let (mut score, mut cigar) = (0, std::ptr::null());
        let n = unsafe {
            bf_fill(s.as_ptr(), q.len() as i32, q.as_ptr(), t.len() as i32, t.as_ptr(), &mut score, &mut cigar)
        };
        (n > 0).then(|| (score, unsafe { slice::from_raw_parts(cigar, n as usize) }.to_vec()))
    }

    #[test]
    fn scores_and_paths_match_cubic_similarity_through_scheme_changes() {
        let mut state = 7u64;
        let mut draw = |n: u64| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (state >> 33) % n
        };
        for round in 0..600 {
            let s = [HIFI, ONT, SINGLE][round % 3];
            let q: Vec<u8> = (0..1 + draw(60)).map(|_| draw(4) as u8).collect();
            let mut t = q.clone();
            for _ in 0..draw(6) {
                let at = draw(t.len() as u64 + 1) as usize;
                match draw(3) {
                    0 => { t.splice(at..at, (0..1 + draw(30)).map(|_| draw(4) as u8)); }
                    1 if at + 1 < t.len() => { t.remove(at); }
                    _ if at < t.len() => t[at] = draw(4) as u8,
                    _ => (),
                }
            }
            let (score, words) = call(s, &q, &t).unwrap();
            assert_eq!(score, oracle(s, &q, &t), "{s:?} {q:?} {t:?}");
            assert_eq!(replay(s, &q, &t, &words), score);
            assert!(words.windows(2).all(|w| w[0] & 15 != w[1] & 15));
        }
    }

    #[test]
    fn declines_ambiguous_or_empty_inputs_and_bad_schemes() {
        assert_eq!(call(ONT, &[0, 1, 4], &[0, 1, 4]), None);
        assert_eq!(call(ONT, &[], &[0]), None);
        assert_eq!(call(ONT, &[0], &[]), None);
        assert_eq!(call([0, 4, 4, 2, 24, 1], &[0], &[0]), None);
        assert_eq!(call([2, -4, 4, 2, 24, 1], &[0], &[0]), None);
        assert_eq!(call(ONT, &[0, 1], &[0, 1]), Some((4, vec![2 << 4])));
    }
}
