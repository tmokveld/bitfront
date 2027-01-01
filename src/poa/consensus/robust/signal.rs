//! Choose among error models using the lengths and directions of gaps.
//! A unit-price alignment can distribute a long jump across a repeat.
//! Inspect the two-piece affine alignment as well when there is evidence
//! for longer gaps or substantial between-read variation.

use super::{
    Consensus, Estimate, Graph, InputTooLong, Reads, Result, alignment, distance, emission,
    evidence::Stats, fit, segments, splice,
};
use crate::{Op, affine::Mode};

mod duration;
mod interval;
mod packet;
mod scale;
mod varying;

#[derive(Default, Clone, Copy)]
pub(super) struct Gaps {
    pub mismatch: usize,
    pub up: usize,
    pub down: usize,
    pub thick: usize,
    pub long: usize,
    multi: usize,
    nlong: usize,
    far: usize,
    peak: usize,
    same: usize,
    repeated: usize,
    stretch: usize,
    informative: usize,
    density: usize,
    all: Contrast,
    diverse: Contrast,
}

#[derive(Default, Clone, Copy)]
struct Contrast {
    positive: usize,
    negative: usize,
    more: usize,
    less: usize,
}

impl Contrast {
    fn count(&mut self, [x, y]: [usize; 2], minimum: usize) {
        self.positive += y.saturating_sub(x);
        self.negative += x.saturating_sub(y);
        self.more += usize::from(y >= 2 * x + minimum);
        self.less += usize::from(x >= 2 * y + minimum);
    }
    fn weaker(self) -> usize {
        self.positive.min(self.negative)
    }
}

impl Gaps {
    pub fn gaps(self) -> usize {
        self.up + self.down
    }
    pub fn edits(self) -> usize {
        self.gaps() + self.mismatch
    }

    fn short(self) -> usize {
        self.all.positive + self.all.negative
    }

    fn opposing(self, n: usize) -> bool {
        let edits = self.edits();
        25 * self.short() >= 3 * edits
            && (20 * self.all.weaker() >= edits || 50 * self.diverse.weaker() >= edits)
            && 12 * self.all.more.min(self.all.less).max(self.diverse.more.min(self.diverse.less)) >= n
    }

    pub fn describe(w: &[u8], reads: &Reads, affine: bool) -> Result<Self> {
        let mut worker = segments::pair()?;
        let weights = fit::information(w)?;
        let mut s = Self {
            density: (1000. * weights.iter().sum::<f64>() / w.len().max(1) as f64).round() as usize,
            ..Self::default()
        };
        for r in reads {
            let path = if affine {
                worker.align(r, w, Mode::Global).map_err(|_| InputTooLong)?.runs
            } else {
                alignment(r, w)?.runs
            };
            let (mut i, mut j) = (0, 0);
            let mut longest = 0;
            let mut all = [0; 2];
            let mut diverse = [0; 2];
            for step in path {
                let n = step.len;
                if step.op == Op::Mismatch {
                    s.mismatch += n;
                }
                if matches!(step.op, Op::Insert | Op::Delete) {
                    let ins = step.op == Op::Insert;
                    let x = if ins { &r[j..j + n] } else { &w[i..i + n] };
                    let same = x.iter().all(|&c| c == x[0]);
                    let varied =
                        weights.get(i.min(w.len().saturating_sub(1))).is_some_and(|&p| p >= 0.55);
                    if ins {
                        s.up += n;
                    } else {
                        s.down += n;
                    }
                    if n < 6 {
                        all[usize::from(ins)] += n;
                        if varied {
                            diverse[usize::from(ins)] += n;
                        }
                    }
                    longest = longest.max(n);
                    if n >= 2 {
                        s.multi += n;
                        if n <= 3 && same {
                            s.same += n;
                        }
                        if varied {
                            s.informative += n;
                            if same {
                                s.repeated += n;
                            }
                        }
                    }
                    if n >= 4 {
                        s.thick += n;
                    }
                    if n >= 10 {
                        s.long += n;
                        s.nlong += 1;
                    }
                }
                if step.op != Op::Insert {
                    i += n;
                }
                if step.op != Op::Delete {
                    j += n;
                }
            }
            s.far += usize::from(longest >= 10);
            s.peak += longest;
            s.all.count(all, 3);
            s.diverse.count(diverse, 2);
            s.stretch += r.len().abs_diff(w.len());
        }
        Ok(s)
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Model {
    Simple,
    Mixed,
    Packet,
    Copy,
    Interval,
}

fn diagnose(old: &[u8], cap: &[u8], reads: &Reads, s: Stats) -> Result<Model> {
    let n = reads.len();
    if !(4..=64).contains(&n)
        || old.len().min(cap.len()) < 96
        || old.len().max(cap.len()) > 2048
        || reads.iter().any(|r| r.is_empty() || r.len() > 3072)
        || s.edits < 70.max(3 * n)
        || s.variance == 0.
    {
        return Ok(Model::Simple);
    }
    let u = Gaps::describe(cap, reads, false)?;
    let f = u.edits();
    if 25 * u.multi < 2 * f && s.variance < 1.5 {
        return Ok(Model::Simple);
    }
    let a = Gaps::describe(old, reads, true)?;
    let b = if old == cap { a } else { Gaps::describe(cap, reads, true)? };
    let e = a.edits();
    let k = b.edits();
    let medium = a.thick - a.long;
    let firm = 9 * b.all.weaker() >= k || 25 * b.diverse.weaker() >= k;
    if 10 * u.gaps() >= 7 * f
        && (20 * u.stretch >= 9 * f && b.opposing(n) && firm
            || 2 * u.stretch >= f
                && (a.opposing(n) || b.opposing(n))
                && 100 * a.same < 9 * e
                && 4 * medium < e)
    {
        return Ok(Model::Mixed);
    }
    if 25 * a.multi >= 12 * e
        && 10 * medium >= e
        && 9 * a.repeated <= 2 * a.informative
        && 20 * a.gaps() >= 11 * e
        && 100 * a.gaps() < 99 * e
        && (3 * a.up.abs_diff(a.down) >= a.gaps()
            || 20 * (b.thick - b.long) >= 3 * k && 3 * u.multi >= f)
    {
        return Ok(Model::Packet);
    }
    if 18 * a.same >= e
        && 4 * a.repeated >= a.informative.max(1)
        && 6 * a.multi >= e
        && 100 * u.gaps() < 97 * f
        && 40 * u.same >= 3 * f
    {
        return Ok(Model::Copy);
    }
    if 3 * a.far >= n
        && 6 * a.long >= e
        && 10 * a.long >= 7 * a.thick
        && 8 * a.peak >= e
        && 4 * a.mismatch >= e - a.long
        && 12 * b.peak >= k
        && 16 * b.long >= k
        && (5 * a.short() < e || 5 * b.short() < k)
        && (a.density < 600 || 4 * a.mismatch <= 3 * (e - a.long) && a.nlong <= 2 * a.far)
    {
        return Ok(Model::Interval);
    }
    Ok(Model::Simple)
}

pub(super) fn special(
    g: &Graph,
    old: &Consensus,
    cap: &Consensus,
    reads: &Reads,
    stats: Stats,
) -> Result<Option<Estimate>> {
    let model = diagnose(&old.sequence, &cap.sequence, reads, stats)?;
    if matches!(model, Model::Interval | Model::Simple)
        && let Some(v) = scale::estimate(g, cap, reads)?
    {
        return Ok(Some(v));
    }
    match model {
        Model::Simple => Ok(None),
        Model::Mixed => varying::estimate(g, cap, reads),
        Model::Packet => packet::estimate(g, old, cap, reads),
        Model::Copy => {
            let Some((word, [d3, d2, d1, _, u1, u2, u3])) = duration::estimate(&cap.sequence, reads)?
            else {
                return Ok(Some(Estimate::held(cap)?));
            };
            let (many, one) = if d3 + d2 + d1 >= u3 + u2 + u1 { (d3 + d2, d1) } else { (u3 + u2, u1) };
            if one > many {
                return Ok(None);
            }
            let v = Estimate::projected(g, word, old, cap)?;
            if reads.len() < 8 {
                let a = &v.answer.sequence;
                let separation = distance(a, &cap.sequence)?;
                if separation >= 4
                    && 2 * distance(&v.word, &cap.sequence)?.saturating_sub(distance(&v.word, a)?)
                        < separation
                {
                    return Ok(Some(splice::restrain(g, v, old, cap, reads, 3)?));
                }
            }
            Ok(Some(v))
        }
        Model::Interval => {
            let (v, gain) = require!(interval::estimate(g, old, cap, reads)?);
            let trusted = interval::strong(&old.sequence, &cap.sequence, reads)?;
            let a = &v.answer.sequence;
            let n = reads.len();
            let change = distance(a, &cap.sequence)?;
            let from_vote = distance(a, &old.sequence)?;
            let margin = gain as f64 / (emission::UNIT * (n * change.max(1)) as f64);
            let stable = trusted || from_vote < change && margin >= 0.45;
            let shallow = n <= 6 && (margin < 0.4 || margin < 0.95 && 4 * from_vote < change);
            if !stable || shallow || gain < 0 {
                return Ok(Some(splice::cut(g, v, old, cap, reads)?));
            }
            Ok(Some(v))
        }
    }
}
