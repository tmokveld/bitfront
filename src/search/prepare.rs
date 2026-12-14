use super::{Alphabet, Options, PreparedText, dna::base};
use rayon::prelude::*;
use std::borrow::Cow;
use std::ops::Range;

// Certify independently of the search windows: an ambiguous byte invalidates
// one block, not its whole chromosome. Smaller uncertified gaps are safe.
const BLOCK: usize = 16 * 1024;
const PARALLEL: usize = 256 * 1024;

pub(super) struct Record<'a> {
    text: Cow<'a, [u8]>,
    spans: Spans,
}

// Both a clean read and a read with no certificates fit inline.
enum Spans {
    Whole(Range<usize>),
    Parts(Vec<Range<usize>>),
}

impl PreparedText for Record<'_> {
    fn bytes(&self) -> &[u8] {
        &self.text
    }

    fn canonical_spans(&self) -> &[Range<usize>] {
        match &self.spans {
            Spans::Whole(span) => std::slice::from_ref(span),
            Spans::Parts(spans) => spans,
        }
    }
}

#[derive(PartialEq)]
enum Block {
    Clean,
    Other,
    Fold,
}

fn inspect(text: &[u8], fold: bool, classify: bool) -> Block {
    // Use reductions, not a branch per byte. Stop on lowercase: the copy
    // must touch this block anyway and can certify its normalized bytes.
    let mut clean = classify;
    for chunk in text.chunks(256) {
        let mut lower = false;
        let mut bases = true;
        for &b in chunk {
            lower |= b.is_ascii_lowercase();
            if clean {
                bases &= base(b);
            }
        }
        if fold && lower {
            return Block::Fold;
        }
        clean &= bases;
    }
    if clean { Block::Clean } else { Block::Other }
}

fn copy(src: &[u8], dst: &mut [u8], block: &mut Block, classify: bool) {
    if *block != Block::Fold {
        dst.copy_from_slice(src);
        return;
    }
    let mut clean = classify;
    for (&b, out) in src.iter().zip(dst) {
        let upper = b.to_ascii_uppercase();
        *out = upper;
        if classify {
            clean &= base(upper);
        }
    }
    *block = if clean { Block::Clean } else { Block::Other };
}

impl<'a> Record<'a> {
    fn borrowed(text: &'a [u8]) -> Self {
        Self {
            text: Cow::Borrowed(text),
            spans: Spans::Parts(Vec::new()),
        }
    }

    fn prepare(&mut self, options: Options, classify: bool) {
        let fold = options.ignore_case || options.alphabet != Alphabet::Literal;
        let text = self.text.as_ref();
        let len = text.len();
        if len == 0 || !(fold || classify) {
            return;
        }
        let parallel = len >= PARALLEL && rayon::current_num_threads() > 1;
        let check = |chunk: &[u8]| inspect(chunk, fold, classify);
        let mut single;
        let mut multiple: Vec<_>;
        let blocks = if len <= BLOCK {
            single = check(text);
            std::slice::from_mut(&mut single)
        } else {
            multiple = if parallel {
                text.par_chunks(BLOCK).map(check).collect()
            } else {
                text.chunks(BLOCK).map(check).collect()
            };
            multiple.as_mut_slice()
        };
        if blocks.contains(&Block::Fold) {
            let mut upper = vec![0; len];
            if parallel {
                text.par_chunks(BLOCK)
                    .zip(upper.par_chunks_mut(BLOCK))
                    .zip(blocks.par_iter_mut())
                    .for_each(|((src, dst), block)| copy(src, dst, block, classify));
            } else {
                for ((src, dst), block) in text.chunks(BLOCK).zip(upper.chunks_mut(BLOCK)).zip(&mut *blocks) {
                    copy(src, dst, block, classify);
                }
            }
            self.text = Cow::Owned(upper);
        }
        if classify {
            self.spans = certificates(blocks, len);
        }
    }
}

fn certificates(blocks: &[Block], len: usize) -> Spans {
    if blocks.iter().all(|block| *block == Block::Clean) {
        return Spans::Whole(0..len);
    }
    let mut spans = Vec::new();
    let mut start = 0;
    for run in blocks.chunk_by(|a, b| a == b) {
        let end = (start + run.len() * BLOCK).min(len);
        if run[0] == Block::Clean {
            spans.push(start..end);
        }
        start = end;
    }
    Spans::Parts(spans)
}

pub(super) fn one(options: Options, classify: bool, text: &[u8]) -> Record<'_> {
    let mut record = Record::borrowed(text);
    record.prepare(options, classify);
    record
}

pub(super) fn many<'a>(options: Options, classify: bool, texts: &'a [impl AsRef<[u8]>]) -> Vec<Record<'a>> {
    // Resolve AsRef on the caller's thread. Only the borrowed bytes, not
    // the caller's wrapper type, need to be shared with workers.
    let mut bytes = 0usize;
    let mut records: Vec<_> = texts
        .iter()
        .map(|text| {
            let text = text.as_ref();
            bytes = bytes.saturating_add(text.len());
            Record::borrowed(text)
        })
        .collect();
    if options.alphabet == Alphabet::Literal && !options.ignore_case && !classify {
        return records;
    }
    let prepare = |record: &mut Record<'_>| record.prepare(options, classify);
    if records.len() > 1 && bytes >= PARALLEL && rayon::current_num_threads() > 1 {
        records.par_iter_mut().for_each(prepare);
    } else {
        records.iter_mut().for_each(prepare);
    }
    records
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::rc::Rc;

    #[test]
    fn mixed_records_preserve_order_and_only_certify_normalized_bases() {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(2).build().unwrap();
        pool.install(|| {
            let mut long = vec![b'C'; PARALLEL + 3];
            long[0] = b'a';
            long[BLOCK - 1] = b't';
            long[BLOCK] = b'n';
            long[3 * BLOCK - 1] = 0xff;
            long[4 * BLOCK - 2] = b'a';
            long[PARALLEL] = b'g';
            let reads: [Rc<[u8]>; 5] = [
                Rc::from(&b"ACGT"[..]),
                Rc::from(long),
                Rc::from(&b""[..]),
                Rc::from(&b"acGt"[..]),
                Rc::from(&b"ACGU"[..]),
            ];
            let records = many(Options::default(), true, &reads);
            for (record, read) in records.iter().zip(&reads) {
                assert_eq!(record.bytes(), read.to_ascii_uppercase());
                if !read.iter().any(u8::is_ascii_lowercase) {
                    assert!(std::ptr::eq(record.bytes(), read.as_ref()));
                }
            }
            for i in [0, 3] {
                assert!(matches!(records[i].canonical_spans(), [span] if *span == (0..4)));
            }
            assert_eq!(
                records[1].canonical_spans(),
                &[0..BLOCK, 3 * BLOCK..reads[1].len()]
            );
            assert!(records[2].canonical_spans().is_empty());
            assert!(records[4].canonical_spans().is_empty());
        });
    }

    #[test]
    fn literal_and_dna_folding_preserve_non_ascii_bytes() {
        let text: Vec<_> = (0..=255u8).collect();
        let literal = Options::literal();
        assert!(
            one(Options::default(), false, b"acgt")
                .canonical_spans()
                .is_empty()
        );
        assert_eq!(one(literal, false, &text).bytes(), text);
        for options in [
            Options {
                ignore_case: true,
                ..literal
            },
            Options {
                alphabet: Alphabet::Dna,
                ..literal
            },
            Options::default(),
        ] {
            let record = one(options, false, &text);
            assert_eq!(record.bytes(), text.to_ascii_uppercase());
            assert!(record.canonical_spans().is_empty());
        }
    }
}
