//! Link the installed SDK, not a Rust copy of the FFI adapter. See docs/c-api.md.
use std::ffi::c_void;
use std::hint::black_box;
use std::ptr;
use std::time::Instant;

#[repr(C)]
#[derive(Clone, Copy)]
struct Bytes {
    data: *const u8,
    len: usize,
}

impl From<&[u8]> for Bytes {
    fn from(bytes: &[u8]) -> Self {
        Self {
            data: bytes.as_ptr(),
            len: bytes.len(),
        }
    }
}

#[link(name = "bitfront")]
unsafe extern "C" {
    fn bitfront_abi_version() -> u32;
    fn bitfront_score(q: Bytes, t: Bytes, options: *const c_void, out: *mut u64) -> i32;
}

fn time(n: usize, f: &impl Fn() -> u64) -> f64 {
    let start = Instant::now();
    for _ in 0..n {
        black_box(f());
    }
    start.elapsed().as_secs_f64() * 1e9 / n as f64
}

fn measure(query: &[u8], target: &[u8]) {
    let rust = || bitfront::distance(black_box(query), black_box(target)).unwrap() as u64;
    let ffi = || {
        let mut score = 0;
        let (q, t) = (black_box(query).into(), black_box(target).into());
        // SAFETY: inputs are live slices, output is exclusive, NULL selects defaults.
        let status = unsafe { bitfront_score(q, t, ptr::null(), &mut score) };
        assert_eq!(status, 0);
        score
    };
    assert_eq!(rust(), ffi());
    let mut n = 1;
    while time(n, &rust) * (n as f64) < 5_000_000.0 {
        n *= 2;
    }
    let mut direct = [0.0; 9];
    let mut shared = [0.0; 9];
    for i in 0..9 {
        if i % 2 == 0 {
            direct[i] = time(n, &rust);
            shared[i] = time(n, &ffi);
        } else {
            shared[i] = time(n, &ffi);
            direct[i] = time(n, &rust);
        }
    }
    direct.sort_by(f64::total_cmp);
    shared.sort_by(f64::total_cmp);
    let (a, b) = (direct[4], shared[4]);
    println!(
        "{},{n},{a:.2},{b:.2},{:+.2},{:+.2}",
        query.len(),
        b - a,
        100.0 * (b / a - 1.0)
    );
}

fn main() {
    // SAFETY: no arguments or ownership requirements.
    assert_eq!(unsafe { bitfront_abi_version() }, 1);
    println!("bytes,calls_per_round,rust_ns,shared_ns,delta_ns,delta_percent");
    // Deterministic DNA pairs with one substitution per 100 bytes (at least one).
    for len in [32, 256, 10_000] {
        let mut state = 71u32;
        let q: Vec<_> = (0..len)
            .map(|_| {
                state = state.wrapping_mul(1664525).wrapping_add(1013904223);
                b"ACGT"[(state >> 30) as usize]
            })
            .collect();
        let mut t = q.clone();
        for byte in t.iter_mut().skip(15).step_by(100) {
            *byte = if *byte == b'A' { b'T' } else { b'A' };
        }
        measure(&q, &t);
    }
}
