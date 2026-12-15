//! Benchmark-only bindings to the Parasail 2.x C API. Use the dispatchers,
//! not reusable query profiles: each workload aligns independent pairs.

use crate::native::decode_run;
use super::oracle::{replay_two_piece, single_piece};
use bitfront::Op;
use std::{ffi::{CStr, c_char, c_int, c_void}, hint::black_box, slice};

type Sw = unsafe extern "C" fn(
    *const c_char, c_int, *const c_char, c_int, c_int, c_int, *const c_void,
) -> *mut c_void;

#[repr(C)]
struct Cigar {
    seq: *const u32,
    len: c_int,
    beg_query: c_int,
    beg_ref: c_int,
}

#[link(name = "parasail", kind = "static")]
unsafe extern "C" {
    fn parasail_matrix_create(alphabet: *const c_char, matches: c_int, mismatch: c_int) -> *mut c_void;
    fn parasail_matrix_free(matrix: *mut c_void);
    fn parasail_lookup_function(name: *const c_char) -> Option<Sw>;
    fn parasail_result_is_saturated(result: *const c_void) -> c_int;
    fn parasail_result_is_striped(result: *const c_void) -> c_int;
    fn parasail_result_is_scan(result: *const c_void) -> c_int;
    fn parasail_result_is_diag(result: *const c_void) -> c_int;
    fn parasail_result_get_score(result: *const c_void) -> c_int;
    fn parasail_result_get_end_query(result: *const c_void) -> c_int;
    fn parasail_result_get_end_ref(result: *const c_void) -> c_int;
    fn parasail_result_get_cigar(result: *mut c_void, q: *const c_char, n: c_int,
        t: *const c_char, m: c_int, matrix: *const c_void) -> *mut Cigar;
    fn parasail_result_free(result: *mut c_void);
    fn parasail_cigar_free(cigar: *mut Cigar);
}

pub(super) struct Matrix {
    raw: *mut c_void,
    costs: [usize; 4],
}

#[derive(Clone, Copy)]
pub(super) struct Kernel {
    name: &'static CStr,
    sw: Sw,
    trace: bool,
}

impl Kernel {
    pub fn new(name: &'static CStr) -> Self {
        // SAFETY: the standard (non-profile) SW functions have the Sw ABI.
        let sw = unsafe { parasail_lookup_function(name.as_ptr()) }.expect("missing Parasail SW function");
        Self { name, sw, trace: name.to_bytes().starts_with(b"sw_trace_") }
    }
}

impl Matrix {
    pub fn new(costs: [usize; 4]) -> Self {
        // X and Y are distinct literal flank symbols, not unknowns (score 0).
        let raw = unsafe { parasail_matrix_create(c"ACGTXY".as_ptr(), costs[0] as c_int, -(costs[1] as c_int)) };
        assert!(!raw.is_null(), "Parasail matrix allocation failed");
        Self { raw, costs }
    }

    pub fn run(&self, k: Kernel, q: &[u8], t: &[u8], expected: Option<usize>) {
        // The diagonal kernels also keep coordinates in signed 16-bit lanes.
        // Leave room for Parasail's saturation margin and SIMD padding.
        let [reward, _, open, extend] = self.costs;
        assert!(q.len().max(t.len()) <= 16_382 && (q.len().min(t.len()) + 1) * reward < i16::MAX as usize
            && q.len().div_ceil(8) * extend <= i16::MAX as usize, "Parasail 16-bit panel limit exceeded");
        assert!(!q.is_empty() && !t.is_empty(), "Parasail requires nonempty inputs");
        let (a, b) = (q.as_ptr().cast(), t.as_ptr().cast());
        let (n, m) = (q.len() as c_int, t.len() as c_int);
        // SAFETY: both slices and the matrix live through scoring and CIGAR
        // extraction. Parasail takes explicit lengths and owns both outputs.
        unsafe {
            // Parasail charges opening instead of the first extension.
            let result = (k.sw)(a, n, b, m, (open + extend) as c_int, extend as c_int, self.raw);
            assert!(!result.is_null(), "{:?} failed", k.name);
            let score = black_box(parasail_result_get_score(result));
            if let Some(want) = expected {
                assert!(parasail_result_is_striped(result) != 0 || parasail_result_is_scan(result) != 0
                    || parasail_result_is_diag(result) != 0, "{:?} did not dispatch to SIMD", k.name);
                assert_eq!(parasail_result_is_saturated(result), 0, "{:?} saturated", k.name);
                assert_eq!(score, want as i32, "{:?} on {n}x{m}", k.name);
            }
            if k.trace && score > 0 {
                let cigar = black_box(parasail_result_get_cigar(result, a, n, b, m, self.raw));
                assert!(!cigar.is_null(), "{:?} failed to trace", k.name);
                if let Some(want) = expected {
                    let i = parasail_result_get_end_query(result) as usize + 1;
                    let j = parasail_result_get_end_ref(result) as usize + 1;
                    (*cigar).replay(&q[..i], &t[..j], self.costs, want);
                }
                parasail_cigar_free(cigar);
            }
            parasail_result_free(result);
        }
    }
}

impl Drop for Matrix {
    fn drop(&mut self) {
        // SAFETY: the matrix is owned only by this instance.
        unsafe { parasail_matrix_free(self.raw) }
    }
}

impl Cigar {
    fn replay(&self, q: &[u8], t: &[u8], costs: [usize; 4], score: usize) {
        assert!(self.len > 0 && !self.seq.is_null());
        // SAFETY: a live parasail_cigar_t owns len packed SAM operations.
        let words = unsafe { slice::from_raw_parts(self.seq, self.len as usize) };
        let mut runs = words.iter().copied().map(decode_run).peekable();
        let (mut i, mut j) = (self.beg_query as usize, self.beg_ref as usize);
        // Parasail 2.6.2 emits the remaining unaligned prefix as one I/D
        // when traceback reaches an axis. A paid leading gap cannot be optimal.
        if i == 0 && j == 0 {
            match runs.peek() {
                Some(&(Op::Insert, n)) => { i += n; runs.next(); }
                Some(&(Op::Delete, n)) => { j += n; runs.next(); }
                _ => {}
            }
        }
        let (q, t) = (&q[i..], &t[j..]);
        replay_two_piece(q, t, single_piece(costs), score, runs);
    }
}
