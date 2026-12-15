//! Independent of the installed-header checks in tests/consumer.cpp. Keep these
//! v1 records intact, including the two original options prefixes, on every SDK
//! build. New options fields belong in a separate, larger prefix.

use super::{Bytes, Hit, Location, Options, ScoreResult, SearchOptions};
use std::mem::offset_of;

macro_rules! record {
    ($ty:ty, $size:literal, $($field:ident: $offset:literal),+ $(,)?) => {
        const _: () = {
            assert!(size_of::<$ty>() == $size);
            assert!(align_of::<$ty>() == 8);
            $(assert!(offset_of!($ty, $field) == $offset);)+
        };
    };
}

record!(Bytes, 16, data: 0, len: 8);
record!(
    Options, 104,
    struct_size: 0, mode: 4, scoring: 8, has_cutoff: 12, cutoff: 16,
    reward: 24, mismatch: 32, gap_open: 40, gap_extend: 48,
    second_gap_open: 56, second_gap_extend: 64,
    query_prefix: 72, query_suffix: 80, target_prefix: 88, target_suffix: 96,
);
record!(
    SearchOptions, 32,
    struct_size: 0, alphabet: 4, mode: 8, strands: 12, ignore_case: 16,
    max_n_frac: 20, max_distance: 24,
);
record!(
    Location, 40,
    score: 0, query_start: 8, query_end: 16, target_start: 24, target_end: 32,
);
record!(ScoreResult, 16, score: 0, status: 8, reserved: 12);
record!(
    Hit, 80,
    location: 0, pattern_index: 40, text_index: 48, strand: 56, reserved: 60,
    cigar: 64, cigar_len: 72,
);
