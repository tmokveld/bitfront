//! Allow a diagonal's credit to survive a short gap. The higher cap
//! then needs fewer event charges for the same K=3 projections.

use super::{Balance, Model};

// Multiply prices by three. A match earns four and a mismatch loses
// eight. In addition to the extension, a fresh gap of length l costs
// at least min(18+3*l,30) by concavity up to four, then unit extension.
pub(super) const RATE: Balance = Balance { scale: 3, cap: 28 };

pub(super) fn eligible(model: Model) -> bool {
    model.mismatch() == 4 && model.extend() == 1 && model.gap(1) == 8 && model.gap(4) >= 14
}

// Lower bound on the loss of credit just before the most recent gap.
// Start with the full cap eight pairs back, then allow the best balance
// after either a paired step or a gap, which loses at least 21.
const LOSS: [u8; 256] = {
    let mut table = [0; 256];
    let mut word = 0;
    while word < 256 {
        let mut lost = 0;
        let mut bits = 8;
        while bits > 0 {
            bits -= 1;
            lost += if word >> bits & 1 == 0 { -4 } else { 8 };
            if lost < 0 { lost = 0; }
            if lost > 21 { lost = 21; }
        }
        table[word] = lost as u8;
        word += 1;
    }
    table
};

// Collapse eight base-four digits to one mismatch mask.
#[inline]
fn loss(diff: u32) -> i32 {
    let d = (diff | diff >> 1) & 0x5555;
    let d = (d | d >> 1) & 0x3333;
    let d = (d | d >> 2) & 0x0f0f;
    i32::from(LOSS[((d | d >> 4) & 255) as usize])
}

#[test]
fn packed_deficits_match_the_scalar_recurrence() {
    for d in 0..=0xffff {
        let mut expected = 0i32;
        for i in (0..8).rev() {
            let change = if d >> (2 * i) & 3 == 0 { -4 } else { 8 };
            expected = (expected + change).clamp(0, 21);
        }
        assert_eq!(loss(d), expected);
    }
}

// Invoked only on K=3 hits for x=4. Before an overflow every suffix
// of the terminal diagonal must have positive gain. At least six
// pairs are needed to exceed a gap's cost. The last three agree and
// at most one pair differs in the preceding triplet.
#[inline]
pub(super) fn possible(mut a: u32, mut b: u32) -> bool {
    let mut gain = if (a ^ b) & 4095 == 0 { 24 } else { 12 };
    a >>= 12;
    b >>= 12;
    for left in (1..=10).rev() {
        // Could this suffix have started just after a gap? Account for
        // that gap and the possible balance on the earlier diagonal.
        let mut spare = gain - 21;
        let mut len = 1;
        while spare > 0 {
            if len >= left { return true; }
            let mask = (1 << (2 * (left - len).min(8))) - 1;
            if loss((a >> (2 * len) ^ b) & mask) < spare
                || loss((b >> (2 * len) ^ a) & mask) < spare
            {
                return true;
            }
            spare -= 3;
            len += 1;
        }
        gain += if (a ^ b) & 3 == 0 { 4 } else { -8 };
        if gain <= 0 { return false; }
        if gain > RATE.cap { return true; }
        a >>= 2;
        b >>= 2;
    }
    true
}
