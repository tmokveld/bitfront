use std::fmt::Write as _;
use std::ops::Range;

pub(super) struct Columns {
    query: Range<usize>,
    target: usize,
}

impl Columns {
    pub(super) fn parse(
        data: &[u8],
        index: u64,
        query_id: &mut String,
        target_id: &mut String,
    ) -> Result<Self, &'static str> {
        let mut tabs = memchr::memchr_iter(b'\t', data);
        let (qid, query, tid, target) = match (tabs.next(), tabs.next(), tabs.next(), tabs.next()) {
            (Some(a), None, None, None) => (&[][..], 0..a, &[][..], a + 1),
            (Some(a), Some(b), Some(c), None) => (&data[..a], a + 1..b, &data[b + 1..c], c + 1),
            _ => return Err("expected 2 or 4 tab-separated fields"),
        };
        for (id, raw, prefix) in [(query_id, qid, "query"), (target_id, tid, "target")] {
            id.clear();
            if raw.is_empty() {
                write!(id, "{prefix}{index}").unwrap();
            } else {
                id.push_str(std::str::from_utf8(raw).map_err(|_| "invalid UTF-8 record ID")?);
            }
        }
        Ok(Self { query, target })
    }

    pub(super) fn sequences<'a>(&self, data: &'a [u8]) -> (&'a [u8], &'a [u8]) {
        (&data[self.query.clone()], &data[self.target..])
    }
}
