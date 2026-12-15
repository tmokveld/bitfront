use std::{env, ffi::OsString, io::{self, Write}, process::{Command, Stdio}};

const WORKER: &str = "BITFRONT_BENCH_HEAP_WORKER";

pub(super) fn in_worker() -> bool {
    env::var_os(WORKER).is_some()
}

/// Run the same executable with allocation hooks only in the child.
pub(super) fn worker() -> io::Result<Command> {
    let loader = if cfg!(target_os = "macos") {
        "DYLD_INSERT_LIBRARIES"
    } else if cfg!(all(target_os = "linux", target_env = "gnu")) {
        "LD_PRELOAD"
    } else {
        return Err(io::Error::new(io::ErrorKind::Unsupported, "Heap memory tables require macOS or Linux with glibc."));
    };
    // A relative loader path works even when Cargo's OUT_DIR contains spaces (LD_PRELOAD
    // splits on spaces as well as colons). Resolve input paths before changing directories.
    let mut libraries = OsString::from("./bitfront-heap.so");
    if let Some(existing) = env::var_os(loader).filter(|s| !s.is_empty()) {
        libraries.push(":");
        libraries.push(existing);
    }
    let mut command = Command::new(env::current_exe()?);
    command.current_dir(env!("OUT_DIR")).env(loader, libraries).env(WORKER, "1");
    Ok(command)
}

/// The worker's stdout shares the flushed timing report's file offset.
pub(super) fn append_tables(mut output: impl Write + Into<Stdio>) -> io::Result<()> {
    let mut child = match worker() {
        Err(e) if e.kind() == io::ErrorKind::Unsupported => return writeln!(output, "\n{e}"),
        other => other?,
    };
    let status = child.args(env::args_os().skip(1)).stdout(output).status()?;
    if status.success() { Ok(()) } else { Err(io::Error::other(format!("heap measurement failed: {status}"))) }
}

pub(super) struct Probe {
    begin: extern "C" fn(),
    live: extern "C" fn() -> usize,
    reset: extern "C" fn(),
    allocations: extern "C" fn() -> usize,
    allocated: extern "C" fn() -> usize,
    end: extern "C" fn() -> usize,
}

impl Probe {
    #[cfg(unix)]
    pub(super) fn load() -> io::Result<Self> {
        let process = libloading::os::unix::Library::this();
        // SAFETY: these signatures are the heap.c ABI. The preloaded image remains resident
        // for the life of the process, independently of this symbol lookup handle.
        let probe = unsafe { Self {
            begin: *process.get(b"bf_heap_begin\0").map_err(io::Error::other)?,
            live: *process.get(b"bf_heap_live\0").map_err(io::Error::other)?,
            reset: *process.get(b"bf_heap_reset\0").map_err(io::Error::other)?,
            allocations: *process.get(b"bf_heap_allocations\0").map_err(io::Error::other)?,
            allocated: *process.get(b"bf_heap_allocated\0").map_err(io::Error::other)?,
            end: *process.get(b"bf_heap_end\0").map_err(io::Error::other)?,
        } };
        // An ignored preload or a non-system Rust allocator must not produce convincing zeros.
        probe.begin();
        let allocation = std::hint::black_box(Box::new([0u8; 64]));
        let live = probe.live();
        let totals = probe.totals();
        probe.reset();
        drop(allocation);
        let after = probe.totals();
        if probe.end() != live || live < 64 || totals != (1, live) || after != (0, 0) {
            return Err(io::Error::other("heap sampler did not observe a Rust allocation"));
        }
        Ok(probe)
    }

    #[cfg(not(unix))]
    pub(super) fn load() -> io::Result<Self> {
        Err(io::Error::other("heap measurement requires macOS or Linux with glibc"))
    }

    /// Include cold growth, reuse and owned results, never another task's buffers.
    pub(super) fn peak<A>(&self, make: impl FnOnce() -> A, mut sweep: impl FnMut(&mut A)) -> usize {
        self.begin();
        let mut engine = make();
        sweep(&mut engine);
        sweep(&mut engine);
        drop(engine);
        self.end()
    }

    pub(super) fn begin(&self) { (self.begin)(); }
    pub(super) fn live(&self) -> usize { (self.live)() }
    pub(super) fn reset(&self) { (self.reset)(); }
    pub(super) fn totals(&self) -> (usize, usize) { ((self.allocations)(), (self.allocated)()) }
    pub(super) fn end(&self) -> usize { (self.end)() }
}
