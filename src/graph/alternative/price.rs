//! Temporary values for the two fields in the exclusion search.
//! The ordinary graph worker keeps its own representation and storage.
use super::{Cell, Error, INF, Mode, Prices, reserved};
use std::ops::{Add, Sub};

// At row i and topological rank v, a history has at most i + v charged
// steps. This also covers losing offers and the interior of either gap.
// On empty inputs still require the fees themselves to fit. A saturated
// product cannot pass the strict test.
pub(super) fn narrow<const N: usize>(
    prices: Prices<N>,
    mode: Mode,
    m: usize,
    vertices: usize,
) -> bool {
    let reward = match mode {
        Mode::Local { reward } => reward as u128,
        _ => 0,
    };
    let step = prices
        .first
        .into_iter()
        .fold(prices.mismatch.max(reward), u128::max);
    let span = (m as u128 + vertices as u128).max(1);
    step.saturating_mul(span) < u32::MAX as u128
}

pub(super) trait Value:
    Copy + Default + Ord + Into<u128> + Add<Output = Self> + Sub<Output = Self>
{
    const ZERO: Self;
    const DEAD: Self;
    fn fee(x: u128) -> Self;
    fn charge(self, fee: Self) -> Self;

    fn wide(self) -> u128 {
        if self == Self::DEAD { INF } else { self.into() }
    }
}

impl Value for u32 {
    const ZERO: Self = 0;
    const DEAD: Self = u32::MAX;
    fn fee(x: u128) -> Self {
        debug_assert!(x < Self::DEAD as u128);
        x as u32
    }
    fn charge(self, fee: Self) -> Self {
        self + fee
    }
}

impl Value for u128 {
    const ZERO: Self = 0;
    const DEAD: Self = INF;
    fn fee(x: u128) -> Self {
        x
    }
    fn charge(self, fee: Self) -> Self {
        // Reachable overflow differs from an unreachable cell. The two
        // operands are each bounded by twice the largest machine word.
        (self + fee).min(usize::MAX as u128 + 1)
    }
}

#[derive(Clone, Copy)]
pub(super) struct Entry<T, const N: usize> {
    pub best: T,
    pub insert: [T; N],
    pub delete: [T; N],
}

impl<T: Value, const N: usize> Entry<T, N> {
    pub const DEAD: Self = Self {
        best: T::DEAD,
        insert: [T::DEAD; N],
        delete: [T::DEAD; N],
    };

    // The shared traceback cursor reads exact wide prices, including
    // its own unreachable sentinel for an omitted predecessor.
    pub fn wide(self) -> Cell<N> {
        Cell {
            best: self.best.wide(),
            insert: self.insert.map(T::wide),
            delete: self.delete.map(T::wide),
        }
    }

    // Use the ordinary checkpoint schedule, with no retained workspace.
    pub fn history(len: usize, width: usize, stride: usize) -> Result<(Vec<Self>, usize), Error> {
        let saved = len.saturating_sub(1) / stride;
        let size = len
            .min(stride)
            .checked_add(1)
            .and_then(|n| n.checked_add(saved))
            .and_then(|n| n.checked_mul(width))
            .ok_or(Error::InputTooLong)?;
        let mut table = reserved(size)?;
        table.resize(size, Self::DEAD);
        Ok((table, saved * width))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::affine::Gap;

    #[test]
    fn strict_product_covers_both_lines_rewards_and_empty_inputs() {
        let top = u32::MAX as usize;
        let edge = top / 3;
        let local = |reward| Mode::Local { reward };
        let gap = |first| Gap {
            open: first - 1,
            extend: 1,
        };
        let prices = |x, y, z| Prices::new(x, [gap(y), gap(z)]).unwrap();
        let small = prices(1, 1, 1);
        assert!(narrow(small, local(edge - 1), 1, 2));
        assert!(!narrow(small, local(edge), 1, 2));
        for (cost, fits) in [(edge - 1, true), (edge, false), (edge + 1, false)] {
            for p in [prices(cost, 1, 1), prices(1, cost, 1), prices(1, 1, cost)] {
                assert_eq!(narrow(p, Mode::Global, 2, 1), fits);
            }
        }
        assert!(narrow(prices(top - 1, 1, 1), Mode::Infix, 0, 0));
        assert!(!narrow(prices(top, 1, 1), Mode::Infix, 0, 0));
        let huge = Prices::new(
            1,
            [Gap {
                open: usize::MAX,
                extend: usize::MAX,
            }],
        )
        .unwrap();
        assert!(!narrow(huge, Mode::Global, usize::MAX, usize::MAX));
        assert_eq!(u32::MAX.wide(), INF);
        assert_eq!((u32::MAX - 1).wide(), u32::MAX as u128 - 1);
    }
}
