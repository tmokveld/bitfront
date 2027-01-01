//! Enumerate complete edit words in forward order. No score matrix, seed,
//! endpoint scanner or traceback stack participates in the reference.
use bitfront::{
    Alignment, Op,
    search::{
        Alphabet, Buffers, Continuation, Detail, Event, Match, Mode, Options, Overhang, Searcher, Strand,
        VisitError,
    },
};

fn bases(c: u8) -> &'static [u8] {
    match c {
        b'A' => b"A",
        b'C' => b"C",
        b'G' => b"G",
        b'T' | b'U' => b"T",
        b'R' => b"AG",
        b'Y' => b"CT",
        b'S' => b"CG",
        b'W' => b"AT",
        b'K' => b"GT",
        b'M' => b"AC",
        b'B' => b"CGT",
        b'D' => b"AGT",
        b'H' => b"ACT",
        b'V' => b"ACG",
        b'N' => b"ACGT",
        _ => b"",
    }
}

fn reverse(q: &[u8]) -> Vec<u8> {
    q.iter()
        .rev()
        .map(|c| {
            let i = b"ACGTURYSWKMBDHVN".iter().position(|b| b == c).unwrap();
            b"TGCAAYRSWMKVHDBN"[i]
        })
        .collect()
}

fn normalized(bytes: &[u8], o: Options) -> Vec<u8> {
    if o.alphabet == Alphabet::Literal && !o.ignore_case {
        bytes.to_vec()
    } else {
        bytes.to_ascii_uppercase()
    }
}

// Index by record, pattern, strand and virtual end. Keep both clipping
// counts and every edit, including the placement of tied gaps.
#[derive(Clone, Debug, Eq, PartialEq, Ord, PartialOrd)]
struct Word {
    key: (usize, usize, bool, usize),
    price: usize,
    left: usize,
    start: usize,
    end: usize,
    ops: Vec<u8>,
}

fn observed(id: usize, p: usize, rc: bool, m: usize, span: std::ops::Range<usize>, a: &Alignment) -> Word {
    let (left, right) = if rc {
        (m - span.end, span.start)
    } else {
        (span.start, m - span.end)
    };
    let mut ops = Vec::new();
    for r in &a.runs {
        let op = match r.op {
            Op::Match => b'=',
            Op::Mismatch => b'X',
            Op::Insert => b'I',
            Op::Delete => b'D',
        };
        assert!(r.len > 0 && ops.last() != Some(&op));
        ops.extend(std::iter::repeat_n(op, r.len));
    }
    Word {
        key: (id, p, rc, a.target.end + right),
        price: a.score,
        left,
        start: a.target.start,
        end: a.target.end,
        ops,
    }
}

fn unpack(queries: &[&[u8]], h: Match) -> Word {
    let p = h.pattern_index;
    observed(
        h.text_index,
        p,
        h.strand == Strand::Reverse,
        queries[p].len(),
        h.pattern,
        &h.alignment,
    )
}

#[derive(Default)]
struct Reference {
    // All equally acceptable scripts at each admitted ordinary end.
    all: Vec<Vec<Word>>,
    paths: Vec<Word>,
}

struct Problem<'a> {
    q: &'a [u8],
    t: &'a [u8],
    k: usize,
    o: Options,
    cap: usize,
}

impl Problem<'_> {
    fn equal(&self, a: u8, b: u8) -> bool {
        a == b || self.o.alphabet == Alphabet::Iupac && bases(a).iter().any(|c| bases(b).contains(c))
    }

    fn exact(&self, i: usize, r: usize, j: usize) -> bool {
        j + r - i <= self.t.len() && (i..r).all(|x| self.equal(self.q[x], self.t[j + x - i]))
    }

    fn admits(&self, start: usize, end: usize) -> bool {
        let span = &self.t[start..end];
        let n = span.iter().filter(|&&c| c == b'N').count();
        !span.is_empty()
            && (self.o.alphabet != Alphabet::Iupac || n as f32 / span.len() as f32 <= self.o.max_n_frac)
    }

    fn clip(&self, n: usize) -> usize {
        assert!(n <= 1 << 24);
        self.o
            .overhang
            .map_or(0, |h| (h.cost * n as f32).floor() as usize)
    }

    fn distinct(&self, w: &Word) -> bool {
        if w.ops.first() == Some(&b'D') || w.ops.last() == Some(&b'D') {
            return false;
        }
        // Assemble the geometry of the entire script first. At a gap
        // inspect both an alternate prefix and a straight continuation.
        let mut vertices = vec![(w.left, w.start)];
        for &op in &w.ops {
            let &(x, y) = vertices.last().unwrap();
            vertices.push((x + usize::from(op != b'D'), y + usize::from(op != b'I')));
        }
        let mut direction = None;
        for (h, &op) in w.ops.iter().enumerate() {
            if op == b'=' {
                direction = None;
            }
            if op != b'I' && op != b'D' {
                continue;
            }
            if direction.replace(op).is_some_and(|old| old != op) {
                return false;
            }
            let (i, j) = vertices[h + 1];
            let clip = i.saturating_sub(j);
            let start = j.saturating_sub(i);
            if clip <= self.cap
                && self.clip(clip) == 0
                && self.exact(clip, i, start)
                && self.admits(start, w.end)
            {
                return false;
            }
            // A later crossing preserves both ends. With no crossing the
            // shortcut must fit all remaining query bytes and pass its own
            // N test, which can depend on bytes far before the gap.
            let (x, y) = vertices[h];
            let crossing = vertices[h + 1..].iter().find(|&&(a, b)| a - x == b - y);
            let row = crossing.map_or(self.q.len(), |v| v.0);
            if self.exact(x, row, y) && (crossing.is_some() || self.admits(w.start, y + row - x)) {
                return false;
            }
        }
        true
    }

    fn extend(&self, i: usize, j: usize, paid: usize, w: &mut Word, out: &mut [Vec<Word>]) {
        if paid > self.k {
            return;
        }
        let right = self.q.len() - i;
        let price = paid + self.clip(right);
        if (right == 0 || j == self.t.len())
            && right <= self.cap
            && j > w.start
            && i > w.left
            && price <= self.k
        {
            w.price = price;
            w.end = j;
            w.key.3 = j + right;
            out[j + right].push(w.clone());
        }
        if i < self.q.len() && j < self.t.len() {
            let equal = self.equal(self.q[i], self.t[j]);
            w.ops.push(if equal { b'=' } else { b'X' });
            self.extend(i + 1, j + 1, paid + usize::from(!equal), w, out);
            w.ops.pop();
        }
        // Column zero assigns the maximum permitted prefix to clipping,
        // even at unit price. Row zero moves the start instead of paying D.
        if i < self.q.len() && (j > 0 || w.left == self.cap) {
            w.ops.push(b'I');
            self.extend(i + 1, j, paid + 1, w, out);
            w.ops.pop();
        }
        if j < self.t.len() && i > 0 {
            w.ops.push(b'D');
            self.extend(i, j + 1, paid + 1, w, out);
            w.ops.pop();
        }
    }

    fn groups(&self, id: usize, p: usize, rc: bool) -> Vec<Vec<Word>> {
        let mut out = vec![vec![]; self.t.len() + self.cap + 1];
        for start in 0..self.t.len() {
            for left in 0..=if start == 0 { self.cap } else { 0 } {
                let mut w = Word {
                    key: (id, p, rc, 0),
                    price: 0,
                    left,
                    start,
                    end: 0,
                    ops: vec![],
                };
                self.extend(left, start, self.clip(left), &mut w, &mut out);
            }
        }
        out
    }

    fn collect(&self, id: usize, p: usize, rc: bool, reference: &mut Reference) {
        for mut group in self.groups(id, p, rc) {
            if group.is_empty() {
                continue;
            }
            reference.paths.extend(
                group
                    .iter()
                    .filter(|w| self.admits(w.start, w.end) && self.distinct(w))
                    .cloned(),
            );
            group.sort();
            let best = &group[0];
            let edge = self.cap != 0 && (best.key.3 <= self.q.len() + self.k || best.key.3 > self.t.len());
            // Recover before filtering. At a discounted edge break equal
            // origin ties by the incoming pair, D, I order backwards.
            let mut chosen = (best.price, best.left, best.start);
            let end = best.end;
            let suffix = self.o.alphabet == Alphabet::Iupac
                && self.t[end.saturating_sub(self.q.len() + best.price)..end].contains(&b'N');
            if !edge && !suffix {
                // No particular start is required for a literal tie.
                chosen.2 = usize::MAX;
            }
            group.retain(|w| (w.price, w.left) == (chosen.0, chosen.1) && w.start <= chosen.2);
            if edge {
                let rank = |w: &Word| {
                    w.ops
                        .iter()
                        .rev()
                        .map(|&o| match o {
                            b'D' => 1,
                            b'I' => 2,
                            _ => 0,
                        })
                        .collect::<Vec<_>>()
                };
                let wanted = group.iter().map(rank).min().unwrap();
                group.retain(|w| rank(w) == wanted);
            }
            if self.admits(group[0].start, end) {
                reference.all.push(group);
            }
        }
    }
}

impl Reference {
    fn new(queries: &[&[u8]], texts: &[&[u8]], k: usize, o: Options) -> Self {
        let mut r = Self::default();
        for (id, &text) in texts.iter().enumerate() {
            let t = normalized(text, o);
            for (p, &query) in queries.iter().enumerate() {
                let q = normalized(query, o);
                let cap = o
                    .overhang
                    .map_or(0, |h| h.max.unwrap_or(q.len()).min(q.len() - 1));
                let forward = Problem {
                    q: &q,
                    t: &t,
                    k,
                    o,
                    cap,
                };
                forward.collect(id, p, false, &mut r);
                if o.reverse_complement {
                    let alt = reverse(&q);
                    if alt != q {
                        Problem { q: &alt, ..forward }.collect(id, p, true, &mut r);
                    }
                }
            }
        }
        r.paths.sort();
        assert!(r.paths.windows(2).all(|w| w[0] != w[1]));
        r
    }

    fn selected(&self, mode: Mode) -> Vec<&[Word]> {
        let mut result = vec![];
        match mode {
            Mode::Alignments => {
                for path in &self.paths {
                    result.push(std::slice::from_ref(path));
                }
            }
            Mode::All => result.extend(self.all.iter().map(Vec::as_slice)),
            Mode::Best => {
                for panel in self
                    .all
                    .chunk_by(|a, b| a[0].key.0 == b[0].key.0 && a[0].key.1 == b[0].key.1)
                {
                    let best = panel.iter().min_by_key(|g| (g[0].price, g[0].key)).unwrap();
                    result.push(best);
                }
            }
            Mode::Minima => {
                for run in self.all.chunk_by(|a, b| {
                    let (i, p, r, v) = a[0].key;
                    b[0].key == (i, p, r, v + 1)
                }) {
                    // Compare both neighbors of each maximal flat interval.
                    let mut start = 0;
                    for last in 0..run.len() {
                        let d = run[last][0].price;
                        if last + 1 == run.len() || d != run[last + 1][0].price {
                            if (start == 0 || d < run[start - 1][0].price)
                                && (last + 1 == run.len() || d < run[last + 1][0].price)
                            {
                                result.push(&run[last]);
                            }
                            start = last + 1;
                        }
                    }
                }
            }
        }
        result
    }
}

fn agrees(mode: Mode, expected: &[&[Word]], hits: &mut [Word]) -> bool {
    if expected.len() != hits.len() || !hits.is_sorted_by_key(|w| w.key) {
        return false;
    }
    if mode == Mode::Alignments {
        hits.sort();
    }
    expected.iter().zip(hits).all(|(group, h)| group.contains(h))
}

const MODES: [Mode; 4] = [Mode::All, Mode::Minima, Mode::Best, Mode::Alignments];

fn compare(queries: &[&[u8]], texts: &[&[u8]], k: usize, o: Options) -> [usize; 4] {
    let r = Reference::new(queries, texts, k, o);
    MODES.map(|mode| {
        let panel = Searcher::new(queries, k, Options { mode, ..o }).unwrap();
        let mut hits: Vec<_> = panel
            .search_many(texts)
            .unwrap()
            .into_iter()
            .map(|h| unpack(queries, h))
            .collect();
        let expected = r.selected(mode);
        if !agrees(mode, &expected, &mut hits) {
            let i = expected
                .iter()
                .zip(&hits)
                .position(|(g, a)| !g.contains(a))
                .unwrap_or(expected.len().min(hits.len()));
            let w = expected.get(i).map(|g| &g[0]).or_else(|| hits.get(i)).unwrap();
            panic!(
                "{mode:?} k={k} {o:?} query={:?} text={:?} at {i} of {} vs {}. Expected {:?}, found {:?}",
                String::from_utf8_lossy(queries[w.key.1]),
                String::from_utf8_lossy(texts[w.key.0]),
                expected.len(),
                hits.len(),
                expected.get(i),
                hits.get(i)
            );
        }
        hits.len()
    })
}

fn words(symbols: &[u8], min: usize, max: usize) -> Vec<Vec<u8>> {
    let mut result = vec![];
    for n in min..=max {
        for mut code in 0..symbols.len().pow(n as u32) {
            let mut w = vec![];
            for _ in 0..n {
                w.push(symbols[code % symbols.len()]);
                code /= symbols.len();
            }
            result.push(w);
        }
    }
    result
}

fn clipped(cost: f32, max: Option<usize>) -> Options {
    Options {
        overhang: Some(Overhang { cost, max }),
        ..Options::default()
    }
}

fn product(q: &[Vec<u8>], t: &[Vec<u8>], k: usize, o: Options) -> [usize; 4] {
    let texts: Vec<_> = t.iter().map(Vec::as_slice).collect();
    compare(&q.iter().map(Vec::as_slice).collect::<Vec<_>>(), &texts, k, o)
}

#[test]
fn complete_script_products() {
    let q = words(b"AC", 3, 3);
    let t = words(b"ACN", 0, 3);
    for o in [
        Options::default(),
        clipped(0.0, Some(1)),
        clipped(0.5, None),
        Options {
            max_n_frac: 0.5,
            ..clipped(1.0, None)
        },
        Options {
            alphabet: Alphabet::Dna,
            ..clipped(0.5, Some(1))
        },
        Options::literal(),
    ] {
        for k in [0, 1, 2] {
            eprintln!("{o:?} k={k} {:?}", product(&q, &t, k, o));
        }
    }
}

#[test]
fn ambiguity_unequal_spans_and_two_t_positions() {
    let q: &[&[u8]] = &[
        b"GATTC", b"AATCC", b"AtAt", b"uRAy", b"vHDB", b"SkwM", b"ACGN", b"CACA",
    ];
    let t: &[&[u8]] = &[
        b"GATC", b"nATCC", b"ANCC", b"tRAu", b"dVbh", b"nNtAC", b"AMCGT", b"CA!CACA", b"",
    ];
    for o in [
        Options::default(),
        clipped(0.0, None),
        clipped(0.5, Some(2)),
        Options {
            max_n_frac: 0.25,
            ..clipped(0.7, None)
        },
        Options {
            max_n_frac: 0.0,
            ..clipped(0.5, Some(1))
        },
        Options {
            max_n_frac: 1.0,
            ..clipped(1.0, None)
        },
    ] {
        eprintln!("{o:?} {:?}", compare(q, t, 3, o));
    }
    compare(
        &[b"n.A", b"B\0C"],
        &[b"N.a", b"b\0c"],
        2,
        Options {
            ignore_case: true,
            ..Options::literal()
        },
    );
    let r = Reference::new(&[b"GATTC"], &[b"GATC"], 1, Options::literal());
    assert_eq!(
        r.paths.iter().map(|h| h.ops.as_slice()).collect::<Vec<_>>(),
        [b"===I=", b"==I=="]
    );
}

#[test]
#[ignore = "larger product of clips, substitutions and exact shortcuts"]
fn longer_script_products() {
    let q = words(b"AC", 3, 4);
    let t = words(b"ACN", 4, 5);
    for max_n_frac in [0.0, 0.2, 1.0 / 3.0, 0.5, 1.0] {
        for base in [
            Options::default(),
            clipped(0.0, None),
            clipped(0.5, Some(2)),
            clipped(0.75, None),
            clipped(1.0, Some(1)),
        ] {
            let o = Options { max_n_frac, ..base };
            eprintln!("{o:?} k=2 {:?}", product(&q, &t, 2, o));
        }
    }
    let q = words(b"AC", 4, 4);
    for o in [
        Options::default(),
        clipped(0.5, Some(3)),
        Options {
            max_n_frac: 0.5,
            ..clipped(0.0, Some(2))
        },
    ] {
        eprintln!("{o:?} k=3 {:?}", product(&q, &t, 3, o));
    }
}

#[test]
fn tied_positive_spans_disagree_before_selection() {
    let o = Options {
        reverse_complement: false,
        ..Options::default()
    };
    let p = Problem {
        q: b"AAGTA",
        t: b"CANTA",
        k: 1,
        o,
        cap: 0,
    };
    let g = &p.groups(0, 0, false)[5];
    assert!(g.iter().all(|w| w.price == 1));
    assert!(g.iter().any(|w| w.start == 0 && p.admits(w.start, 5)));
    assert!(g.iter().any(|w| w.start == 1 && !p.admits(w.start, 5)));
    let r = Reference::new(&[p.q], &[p.t], 1, o);
    assert!(r.all.iter().any(|g| g[0].start == 0 && g[0].end == 5));
    compare(&[p.q], &[p.t], 1, o);
    compare(
        &[p.q],
        &[p.t],
        1,
        Options {
            max_n_frac: f32::from_bits(0.2f32.to_bits() - 1),
            ..o
        },
    );
    // Smallest possible axes for a positive tie of nonempty spans.
    // At end two the longer =X fails. The shorter =I still qualifies.
    let tiny = Reference::new(&[b"CA"], &[b"NC"], 1, o);
    assert!(tiny.all.is_empty());
    assert_eq!(tiny.paths.len(), 1);
    assert_eq!(tiny.paths[0].ops, b"=I");
    compare(&[b"CA"], &[b"NC"], 1, o);
    // At end three =D= and X= both cost one. Only the shorter
    // path passes. An ordinary hit cannot borrow its acceptance.
    let r = Reference::new(&[b"AA"], &[b"NCA"], 1, o);
    assert!(!r.all.iter().any(|g| g[0].end == 3));
    assert!(
        r.paths
            .iter()
            .any(|w| w.start == 1 && w.end == 3 && w.ops == b"X=")
    );
    compare(&[b"AA"], &[b"NCA"], 1, o);
    compare(
        &[b"AA"],
        &[b"NCA"],
        1,
        Options {
            reverse_complement: false,
            ..clipped(1.0, Some(1))
        },
    );
}

#[derive(Debug, PartialEq, Eq)]
enum Call {
    Path(Word),
    Point(usize, usize, bool, usize, usize, usize),
    End(usize, bool),
}

#[test]
fn each_detail_stops_on_the_exact_visitor_error_and_reuses_storage() {
    let q: &[&[u8]] = &[b"AAGTA", b"GATTC", b"AAGTA", b"ATAT"];
    let t: &[&[u8]] = &[b"CANTA", b"GATC", b"", b"NNNN", b"AT", b"AT"];
    let mut buffers = Buffers::default();
    for o in [clipped(0.5, Some(2)), Options::default()] {
        let r = Reference::new(q, t, 1, o);
        for mode in MODES {
            let panel = Searcher::new(q, 1, Options { mode, ..o }).unwrap();
            let expected = r.selected(mode);
            for (id, text) in t.iter().enumerate() {
                assert_eq!(
                    panel.contains(text).unwrap(),
                    expected.iter().any(|h| h[0].key.0 == id)
                );
            }
            for detail in [Detail::Presence, Detail::Endpoints, Detail::Alignments] {
                let mut run = |limit| {
                    let mut events = vec![];
                    let mut id = 0;
                    let result = panel.visit_batch(t, &mut buffers, detail, |record, event| {
                        assert_eq!(record, id);
                        events.push(match event {
                            Event::End { found } => {
                                id += 1;
                                Call::End(record, found)
                            }
                            Event::Match(h) => {
                                assert_eq!(h.text_index, record);
                                Call::Path(unpack(q, h))
                            }
                            Event::Endpoint {
                                pattern_index,
                                strand,
                                end,
                                right_clip,
                                score,
                            } => Call::Point(
                                record,
                                pattern_index,
                                strand == Strand::Reverse,
                                end,
                                right_clip,
                                score,
                            ),
                        });
                        if events.len() == limit { Err(limit) } else { Ok(()) }
                    });
                    if limit == usize::MAX {
                        assert_eq!(result, Ok(()));
                        assert_eq!(id, t.len());
                    } else {
                        assert_eq!(result, Err(VisitError::Visitor(limit)));
                    }
                    events
                };
                let events = run(usize::MAX);
                let mut projection = vec![];
                let mut seen = vec![];
                for (i, _) in t.iter().enumerate() {
                    let mut found = false;
                    for g in expected.iter().filter(|g| g[0].key.0 == i) {
                        found = true;
                        let Word {
                            key: (_, p, rc, v),
                            price,
                            end,
                            ..
                        } = g[0];
                        if detail != Detail::Presence {
                            projection.push(Call::Point(i, p, rc, end, v - end, price));
                        }
                    }
                    projection.push(Call::End(i, found));
                }
                let mut actual = vec![];
                for call in &events {
                    match call {
                        Call::Path(w) => {
                            assert_eq!(detail, Detail::Alignments);
                            let (i, p, rc, v) = w.key;
                            seen.push(w.clone());
                            actual.push(Call::Point(i, p, rc, w.end, v - w.end, w.price));
                        }
                        Call::Point(i, p, rc, end, right, price) => {
                            assert_eq!(detail, Detail::Endpoints);
                            actual.push(Call::Point(*i, *p, *rc, *end, *right, *price));
                        }
                        Call::End(i, found) => actual.push(Call::End(*i, *found)),
                    }
                }
                if mode == Mode::Alignments {
                    // Compare the price multiset inside each equal end only.
                    for list in [&mut projection, &mut actual] {
                        for group in list.chunk_by_mut(|a, b| {
                            matches!((a,b),
                            (Call::Point(i,p,r,e,c,_), Call::Point(j,q,s,f,d,_)) if (i,p,r,e,c)==(j,q,s,f,d))
                        }) {
                            group.sort_by_key(|a| {
                                if let Call::Point(_, _, _, _, _, price) = a {
                                    *price
                                } else {
                                    0
                                }
                            });
                        }
                    }
                }
                assert_eq!(actual, projection);
                if detail == Detail::Alignments {
                    assert!(agrees(mode, &expected, &mut seen));
                }
                for stop in 1..=events.len() {
                    assert_eq!(run(stop), events[..stop]);
                }
                assert_eq!(run(usize::MAX), events);
            }
        }
    }
}

#[test]
fn pruning_a_suffix_preserves_siblings_and_later_lanes() {
    let q: &[&[u8]] = &[b"GATTC", b"GATTC", b"AATCA"];
    for (t, o) in [
        (b"GATC".as_slice(), Options::default()),
        (b"GANTC", clipped(0.5, Some(2))),
    ] {
        let panel = Searcher::new(q, 2, o).unwrap();
        let r = Reference::new(q, &[t], 2, o);
        let walk = |prune: usize, stop: usize| {
            let mut calls = vec![];
            let control = panel
                .visit_alignments(t, true, |complete, h| {
                    let p = h.pattern_index;
                    let w = observed(
                        0,
                        p,
                        h.strand == Strand::Reverse,
                        q[p].len(),
                        h.pattern,
                        h.alignment,
                    );
                    assert!(w.start < w.end);
                    if !complete {
                        let right = w.key.3 - w.end;
                        let edge = o.overhang.map_or(0, |h| (h.cost * right as f32).floor() as usize);
                        assert_eq!(w.price, edge + w.ops.iter().filter(|&&x| x != b'=').count());
                    }
                    calls.push((complete, w));
                    if calls.len() == stop {
                        Continuation::Break
                    } else if calls.len() == prune {
                        Continuation::Prune
                    } else {
                        Continuation::Continue
                    }
                })
                .unwrap();
            assert_eq!(control.is_break(), stop > 0);
            calls
        };
        let full = walk(0, 0);
        let mut complete: Vec<_> = full.iter().filter(|e| e.0).map(|e| e.1.clone()).collect();
        let expected = r.selected(Mode::Alignments);
        assert!(agrees(Mode::Alignments, &expected, &mut complete));
        let mut direct: Vec<_> = panel
            .search_all_alignments(t)
            .unwrap()
            .into_iter()
            .map(|h| unpack(q, h))
            .collect();
        assert!(agrees(Mode::Alignments, &expected, &mut direct));
        let mut cuts = 0;
        for (i, (leaf, suffix)) in full.iter().enumerate() {
            assert_eq!(walk(0, i + 1), full[..=i]);
            let keep: Vec<_> = full
                .iter()
                .filter(|(_, w)| {
                    *leaf
                        || w.key != suffix.key
                        || w.ops.len() <= suffix.ops.len()
                        || !w.ops.ends_with(&suffix.ops)
                })
                .cloned()
                .collect();
            cuts += usize::from(keep.len() < full.len());
            assert_eq!(walk(i + 1, 0), keep);
        }
        assert!(cuts > 0);
    }
}

#[test]
fn the_comparison_detects_missing_duplicate_reordered_and_filtered_paths() {
    let r = Reference::new(&[b"GATTC", b"GATTC"], &[b"GATC"], 1, Options::literal());
    let mode = Mode::Alignments;
    let expected = r.selected(mode);
    assert!(agrees(mode, &expected, &mut r.paths.clone()));
    assert!(!agrees(mode, &expected, &mut r.paths.clone()[1..]));
    let mut wrong = r.paths.clone();
    wrong[1] = wrong[0].clone();
    assert!(!agrees(mode, &expected, &mut wrong));
    let mut wrong = r.paths.clone();
    wrong.swap(0, 2);
    assert!(!agrees(mode, &expected, &mut wrong));
    let o = Options {
        reverse_complement: false,
        ..Options::default()
    };
    let r = Reference::new(&[b"AA"], &[b"NCA"], 1, o);
    let unfiltered = Reference::new(&[b"AA"], &[b"NCA"], 1, Options { max_n_frac: 1.0, ..o });
    assert!(!agrees(mode, &r.selected(mode), &mut unfiltered.paths.clone()));
}
