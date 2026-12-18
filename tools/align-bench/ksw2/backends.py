"""Build isolated controls in a temporary project. Never patch a working tree.

Markers must match exactly once. A changed algorithm requires reviewing its
controls before comparing it. The default paired build never imports this file.
"""
import shutil


def edit(path, old, new):
    text = path.read_text()
    if text.count(old) != 1:
        raise ValueError(f'review benchmark marker {old!r} in {path.name}')
    path.write_text(text.replace(old, new))


# Take the global problem before any other solver. Trim common ends, but
# don't count an empty rectangle or a fallback as a SIMD invocation.
FORCE = """
        if !REVERSE && search.goal != Goal::Recover && search.starts.lo == 0 && search.starts.hi == 0
            && search.ends.lo == search.ends.hi && query.len()+target.len() <= super::grid::MAX_SPAN
            && let Some(model) = super::grid::Model::new(self)
        {
            let (prefix, suffix) = matching_ends(query, target);
            let result = self.workspace.grid.compute::<TRACE>(
                model, &query[prefix..query.len() - suffix], &target[prefix..target.len() - suffix],
                cutoff, usize::MAX,
            );
            if !TRACE || !matches!(result, Ok(Some(_))) { self.workspace.grid.release(); }
            if let Ok(result) = result {
                return Ok(result.map(|score| if TRACE {
                    Hit { score, path: Path::Grid { model, region: super::grid::Region::Global { prefix, suffix } } }
                } else {
                    Hit::wavefront(score, query.len(), target.len())
                }));
            }
        }
"""


def force(src, raw=False):
    marker = '        // At the first legal diagonal'
    fragment = FORCE.replace('matching_ends(query, target)', '(0, 0)') if raw else FORCE
    edit(src / 'compute.rs', marker, fragment + marker)
    # A declined grid keeps the exact wavefront. Never try it twice.
    marker = 'if search.goal != Goal::Recover\n                && let Break(hit) = self.adaptive'
    edit(src / 'compute.rs', marker, marker.replace('if ', 'if false && ', 1))


def wave(src):
    # Keep the same inexpensive root proofs. Skip the forecast, speculative
    # search and grid, leaving the full wavefront portfolio in place.
    marker = '        let extend = model.extend();'
    edit(src / 'compute/adaptive.rs', marker, '        if true { return Continue(()); }\n' + marker)


# One record per public call. Count actual M slots, including nulls,
# once regardless of how many pieces contribute. Do not time these copies.
FIELDS = """
attempts levels forward bidirectional sparse peak entered cells padded fills pilot refill
threshold estimate refined proof split edit edit_miss edit_ns trial trial_cells switched trial_ns
before_ns fill_ns trace_ns declined missing word_bound word_ns word_miss
""".split()
RUST = """
mod meter {
    use std::{cell::Cell, time::Instant};
    #[derive(Default, Copy, Clone)]
    pub struct Counts { MEMBERS }
    thread_local! { static LOG: Cell<Counts> = Cell::default(); }

    pub fn add(f: impl FnOnce(&mut Counts)) {
        LOG.with(|log| { let mut c = log.get(); f(&mut c); log.set(c); });
    }

    pub fn row(n: usize, band: fn(&mut Counts) -> &mut u64) {
        add(|c| {
            c.levels += 1;
            c.peak = c.peak.max(n as u64);
            *band(c) += n as u64;
        });
    }

    pub struct Guard(Instant);
    pub fn start() -> Guard {
        LOG.with(|log| log.set(Counts::default()));
        Guard(Instant::now())
    }

    impl Drop for Guard {
        fn drop(&mut self) {
            let elapsed = self.0.elapsed().as_nanos();
            let c = LOG.with(Cell::get);
            eprintln!("OBSERVE LABEL FORMAT total_ns={}", VALUES, elapsed);
        }
    }
}
"""


def instrument(src, label):
    path = src / 'mod.rs'
    text = path.read_text()
    for op in ('score', 'locate', 'summary', 'align'):
        marker = f'pub fn {op}_at_most('
        start = text.index('{', text.index(marker)) + 1
        text = text[:start] + '\n        let _meter = meter::start();' + text[start:]
    code = RUST.replace('LABEL', label).replace('MEMBERS', ''.join(f'pub {k}: u64,' for k in FIELDS))
    code = code.replace('FORMAT', ' '.join(k + '={}' for k in FIELDS))
    path.write_text(text + code.replace('VALUES', ','.join('c.' + k for k in FIELDS)))

    def after(file, marker, statements):
        edit(src / file, marker, marker + '\n' + statements.replace('log::', 'crate::affine::meter::'))

    def before(file, marker, statements):
        edit(src / file, marker, statements.replace('log::', 'crate::affine::meter::') + '\n' + marker)

    core = 'compute.rs'
    if label in ('grid', 'raw'):
        before(core, 'if !TRACE || !matches!(result,',
               'log::add(|c| c.declined=u64::from(result.is_err()));')
    route = 'compute/adaptive.rs'
    start = 'std::time::Instant::now()'
    after(core, 'let Scoring { mismatch, gaps, min_extend, .. } = scoring;', 'log::add(|c| c.attempts+=1);')
    after(core, 'let (old, dest) = matches.begin(score, band, UNREACHABLE)?;', 'log::row(dest.len(), |c| &mut c.sparse);')
    after('compute/dense.rs', 'let (old, dest) = begin(&mut self.matches, score, band, pad, max_cells)?;',
          'log::row(dest.len(), |c| &mut c.forward);')
    after('compute/dense/bidirectional.rs', 'let history = &self.matches.old;',
          'log::row(width, |c| &mut c.bidirectional);')
    after('grid/kernel.rs', 'let m = symbols.len() - 2 * PAD;', """
        log::add(|c| {
            c.fills += 1;
            c.cells += (q.len()*m) as u64;
            c.padded += (vectors(q.len(),m)*W) as u64;
        });
    """)
    after('grid/band.rs', 'let (left, right) = model.band(n, m, upper);', 'log::add(|c| c.pilot=c.cells);')
    after('grid.rs', 'let (n, m) = (q.len(), t.len());', 'log::add(|c| c.entered+=1);')
    before(route, 'let (query, target) = (search.query, search.target);', f'let dispatch={start};')
    after(route, 'self.simple::<TRACE>(search, model, cutoff, prefix, q, t) {', """
        log::add(|c| {c.proof+=1; c.before_ns=dispatch.elapsed().as_nanos() as u64;});
    """)
    after('compute/proof.rs', 'if !direct && !locked(model, short, long, k, score) { return Continue(()); }',
          'log::add(|c| c.split=if direct {1} else {2});')
    before(route, 'if bound.limit < threshold', """
        log::add(|c| {
            c.threshold=threshold as u64; c.estimate=bound.limit as u64;
            c.before_ns=dispatch.elapsed().as_nanos() as u64;
        });
    """)
    before(route, 'if estimate < threshold', """
        log::add(|c| { c.refined=estimate as u64; c.before_ns=dispatch.elapsed().as_nanos() as u64; });
    """)
    action = 'if let Ok(None) = rust_edlib::distance_at_most(q, t, n.abs_diff(m) + extra) {'
    edit(src / route, action, """
        let clock=std::time::Instant::now();
        let rejected=matches!(rust_edlib::distance_at_most(q, t, n.abs_diff(m) + extra), Ok(None));
        crate::affine::meter::add(|c| {
            c.edit=1; c.edit_miss=u64::from(rejected); c.edit_ns=clock.elapsed().as_nanos() as u64;
        });
        if rejected {
    """)
    before(route, 'let (missing, _) = grid::disjoint(small, big);', f'let hashing={start};')
    after(route, 'let lower = n.abs_diff(m) * extend + missing * model.disruption();', """
        log::add(|c| {
            c.missing=missing as u64; c.word_bound=lower as u64;
            c.word_ns=hashing.elapsed().as_nanos() as u64;
            c.word_miss=u64::from(lower>cutoff);
        });
    """)
    before(route, 'let hit = if let Some(s) = self.second {', f'let clock={start};')
    before(route, 'match hit {', """
        log::add(|c| {
            c.trial=trial as u64;
            c.trial_cells=c.forward+c.bidirectional+c.sparse;
            c.switched=u64::from(!hit.as_ref().is_ok_and(|h| h.is_some() || cutoff <= trial));
            c.trial_ns=clock.elapsed().as_nanos() as u64;
        });
    """)
    before(route, 'let result = self.workspace.grid.compute',
           f'log::add(|c| c.before_ns=dispatch.elapsed().as_nanos() as u64); let clock={start};')
    before(route, 'if !TRACE || !matches!(result,', """
        log::add(|c| {
            c.fill_ns=clock.elapsed().as_nanos() as u64;
            c.declined=u64::from(result.is_err());
        });
    """)
    before('trace.rs', 'let result = self.workspace.grid.trace',
           f'let clock={start}; let mut cells=0; log::add(|c| cells=c.cells);')
    before('trace.rs', 'self.workspace.grid.release();', """
        log::add(|c| {c.refill=c.cells-cells; c.trace_ns=clock.elapsed().as_nanos() as u64;});
    """)


def generate(root, directory, mode):
    variants = {}
    for name in ('wave', 'grid', 'raw', 'current'):
        if name == 'current' and mode != 'diagnose':
            continue
        label = name + 'log' if mode == 'diagnose' else name
        dest = directory / ('control_' + label)
        shutil.copytree(root / 'src', dest / 'src', ignore=shutil.ignore_patterns('._*'))
        shutil.copyfile(root / 'Cargo.toml', dest / 'Cargo.toml')
        src = dest / 'src/affine'
        if name == 'wave':
            wave(src)
        if name in ('grid', 'raw'):
            force(src, raw=name == 'raw')
        if mode == 'diagnose':
            instrument(src, name)
        variants[label] = dest
    return variants
