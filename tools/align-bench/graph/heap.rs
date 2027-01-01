//! Requested allocation sizes of the process, including Rayon workers. Compiled into
//! the memory binary only.

use std::alloc::{GlobalAlloc, Layout, System};
use std::sync::atomic::{AtomicIsize, AtomicUsize, Ordering::Relaxed};

static LIVE: AtomicIsize = AtomicIsize::new(0);
static PEAK: AtomicIsize = AtomicIsize::new(0);
static TRAFFIC: AtomicUsize = AtomicUsize::new(0);
static REQUESTS: AtomicUsize = AtomicUsize::new(0);

/// Peak and final live bytes since a starting point, plus the sum and
/// the number of requests.
pub struct Usage { pub peak: isize, pub live: isize, pub traffic: usize, pub requests: usize }

pub fn live() -> isize { LIVE.load(Relaxed) }

/// Give idle workers time to enter their first wait. On some platforms
/// the wait itself allocates, even after the pool has run a broadcast.
/// Check residuals too. A delay cannot guarantee that a worker has run.
#[cfg(heap)]
pub fn settle_pools() {
    std::thread::sleep(std::time::Duration::from_millis(20));
}

/// Start a measurement at the present amount of live memory.
pub fn reset() {
    PEAK.store(live(), Relaxed);
    TRAFFIC.store(0, Relaxed);
    REQUESTS.store(0, Relaxed);
}

pub fn read(floor: isize) -> Usage {
    Usage {
        peak: PEAK.load(Relaxed) - floor, live: live() - floor,
        traffic: TRAFFIC.load(Relaxed), requests: REQUESTS.load(Relaxed),
    }
}

fn grow(new: usize, old: usize) {
    TRAFFIC.fetch_add(new, Relaxed);
    REQUESTS.fetch_add(1, Relaxed);
    let delta = new as isize - old as isize;
    PEAK.fetch_max(LIVE.fetch_add(delta, Relaxed) + delta, Relaxed);
}

struct Meter;

#[cfg(heap)]
#[global_allocator]
static METER: Meter = Meter;

unsafe impl GlobalAlloc for Meter {
    unsafe fn alloc(&self, l: Layout) -> *mut u8 {
        let p = unsafe { System.alloc(l) };
        if !p.is_null() { grow(l.size(), 0); }
        p
    }
    unsafe fn alloc_zeroed(&self, l: Layout) -> *mut u8 {
        let p = unsafe { System.alloc_zeroed(l) };
        if !p.is_null() { grow(l.size(), 0); }
        p
    }
    unsafe fn realloc(&self, p: *mut u8, l: Layout, n: usize) -> *mut u8 {
        let q = unsafe { System.realloc(p, l, n) };
        if !q.is_null() { grow(n, l.size()); }
        q
    }
    unsafe fn dealloc(&self, p: *mut u8, l: Layout) {
        LIVE.fetch_sub(l.size() as isize, Relaxed);
        unsafe { System.dealloc(p, l) }
    }
}
