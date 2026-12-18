use bitfront::affine::{Aligner, Gap};
use rust_wfa2::aligner::{AlignmentScope, Heuristics, MemoryModel, WFAligner};

// Positive magnitudes in minimap2 order: A B O1 E1 O2 E2 score-N.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Scheme(pub [i32; 7]);

pub(super) const DUAL: Scheme = Scheme([2, 4, 4, 2, 24, 1, 1]);
pub(super) const SINGLE: Scheme = Scheme([2, 4, 4, 2, 4, 2, 1]);

impl Scheme {
    pub fn dual(self) -> bool {
        self.0[2..4] != self.0[4..6]
    }

    // 2S = A(n+m) - 2(A+B)X - sum[2O + (2E+A)k]. For odd A
    // retain doubled costs. The same length term applies to *both* gap pieces.
    fn divisor(self) -> i32 {
        if self.0[0] % 2 == 0 { 2 } else { 1 }
    }
    pub(super) fn costs(self) -> [i32; 5] {
        let [a, b, o, e, p, f, _] = self.0;
        [2 * (a + b), 2 * o, 2 * e + a, 2 * p, 2 * f + a].map(|v| v / self.divisor())
    }
    pub fn similarity(self, total: usize, cost: i32) -> i32 {
        let twice = self.0[0] * total as i32 - self.divisor() * cost;
        assert_eq!(twice % 2, 0);
        twice / 2
    }
    pub fn cost(self, total: usize, similarity: i32) -> i32 {
        (self.0[0] * total as i32 - 2 * similarity) / self.divisor()
    }
    pub fn bitfront(self) -> Aligner {
        let [x, o, e, p, f] = self.costs().map(|v| v as usize);
        if self.dual() {
            Aligner::two_piece(x, Gap { open: o, extend: e }, Gap { open: p, extend: f })
        } else {
            Aligner::new(x, o, e)
        }
        .unwrap()
    }
    pub fn wfa(self, path: bool, low: bool) -> WFAligner {
        let (scope, model) = if path {
            (AlignmentScope::Alignment, MemoryModel::MemorySingletrack)
        } else {
            (AlignmentScope::Score, MemoryModel::MemoryHigh)
        };
        let model = if low { MemoryModel::MemoryUltraLow } else { model };
        let [x, o, e, p, f] = self.costs();
        let b = WFAligner::builder(scope, model).with_heuristics(Heuristics::none()).with_max_num_threads(1);
        if self.dual() { b.affine2p(x, o, e, p, f) } else { b.affine(x, o, e) }.build().unwrap()
    }
    pub fn column(self, q: u8, t: u8) -> i32 {
        if q == b'N' || t == b'N' {
            -self.0[6]
        } else if q == t {
            self.0[0]
        } else {
            -self.0[1]
        }
    }
    fn gap(self, n: usize) -> i32 {
        let [_, _, o, e, p, f, _] = self.0;
        (o + e * n as i32).min(p + f * n as i32)
    }

    // Independent maximizing scalar DP, not the cost model. Track the best
    // origin-anchored prefix pair (possibly empty) and the best query end too.
    pub fn oracle(self, query: &[u8], target: &[u8]) -> Optima {
        self.scalar(query, target, false)
    }
    pub fn scalar(self, query: &[u8], target: &[u8], local: bool) -> Optima {
        const NEG: i32 = i32::MIN / 2;
        let [_, _, o, e, p, f, _] = self.0;
        let mut row = vec![[NEG; 3]; target.len() + 1];
        row[0][0] = 0;
        for (j, cell) in row.iter_mut().enumerate().skip(1) {
            cell[0] = if local { 0 } else { -self.gap(j) };
        }
        let mut best = 0;
        for (i, &q) in query.iter().enumerate() {
            let mut diag = row[0][0];
            let mut left = if local { 0 } else { -self.gap(i + 1) };
            row[0][0] = left;
            let (mut d, mut d2) = (NEG, NEG);
            for (&t, cell) in target.iter().zip(&mut row[1..]) {
                let above = cell[0];
                cell[1] = (above - o).max(cell[1]) - e;
                cell[2] = (above - p).max(cell[2]) - f;
                d = (left - o).max(d) - e;
                d2 = (left - p).max(d2) - f;
                left = (diag + self.column(q, t)).max(d).max(d2).max(cell[1]).max(cell[2]);
                if local {
                    left = left.max(0);
                }
                cell[0] = left;
                best = best.max(left);
                diag = above;
            }
        }
        Optima { global: row[target.len()][0], best, query_end: row[1..].iter().map(|r| r[0]).max().unwrap() }
    }

    // Packed SAM, query consumes I. Replay M against the bases, never assume
    // that every column of a mapper M run is a match.
    pub fn replay(self, q: &[u8], t: &[u8], words: impl IntoIterator<Item = u32>) -> Option<i32> {
        let (mut i, mut j, mut score) = (0, 0, 0);
        let mut prev = None;
        for word in words {
            let (op, n) = (word & 15, (word >> 4) as usize);
            if n == 0 || (prev == Some(op) && matches!(op, 1 | 2)) {
                return None;
            }
            match op {
                0 | 7 | 8 => {
                    for (&a, &b) in q.get(i..i + n)?.iter().zip(t.get(j..j + n)?) {
                        if op != 0 && (op == 7) != (a == b) {
                            return None;
                        }
                        score += self.column(a, b);
                    }
                    i += n;
                    j += n;
                }
                1 => {
                    score -= self.gap(n);
                    i += n;
                }
                2 => {
                    score -= self.gap(n);
                    j += n;
                }
                _ => return None,
            }
            prev = Some(op);
        }
        ((i, j) == (q.len(), t.len())).then_some(score)
    }
}

#[derive(Clone, Copy)]
pub(super) struct Optima {
    pub global: i32,
    pub best: i32,
    pub query_end: i32,
}

#[cfg(test)]
mod tests {
    use super::*;
    use bitfront::affine::Mode;

    #[test]
    fn both_pieces_and_odd_rewards_match_similarity_dp() {
        assert_eq!(DUAL.costs(), [6, 4, 3, 24, 2]);
        let hifi = Scheme([1, 4, 6, 2, 26, 1, 1]);
        assert_eq!(hifi.costs(), [10, 12, 5, 52, 3]);
        for s in [SINGLE, DUAL, hifi, Scheme([2, 8, 12, 2, 24, 1, 1])] {
            let mut bf = s.bitfront();
            for n in [1, 11, 12, 13, 19, 20, 21, 65] {
                let long = [b"ACT".as_slice(), &vec![b'G'; n], b"TCA"].concat();
                for (q, t) in [(&long[..], &b"ACCTCA"[..]), (b"ACCTCA", &long)] {
                    let score = s.oracle(q, t).global;
                    let cost = bf.score(q, t, Mode::Global).unwrap() as i32;
                    assert_eq!(s.similarity(q.len() + t.len(), cost), score);
                    assert_eq!(s.cost(q.len() + t.len(), score), cost);
                }
            }
        }
    }

    #[test]
    fn ambiguous_is_not_literal_and_lengths_must_match() {
        assert_eq!(DUAL.oracle(b"AN", b"AN").global, 1);
        assert_eq!(DUAL.replay(b"AN", b"AN", [2 << 4]), Some(1));
        assert_eq!(DUAL.replay(b"AG", b"AT", [2 << 4 | 7]), None);
        assert_eq!(DUAL.replay(b"AG", b"AT", [1 << 4]), None);
        assert_eq!(DUAL.replay(b"AG", b"AT", [3 << 4]), None);
    }
}
