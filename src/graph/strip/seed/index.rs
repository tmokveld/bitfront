//! A single group of independent queries can share the graph scan.
//! The index borrows its snapshot and lives only until the group joins.

use super::{Dag, Scan, Words, hash, reserved};
use std::sync::OnceLock;

pub(in crate::graph) struct WordGroup<'a> {
    dag: &'a Dag,
    saved: OnceLock<Option<Index>>,
}

impl<'a> WordGroup<'a> {
    pub fn new(dag: &'a Dag, queries: usize) -> Option<Self> {
        // At most two heads and two occurrences per rank. Reserve at
        // most 1 MiB across the group, regardless of worker count.
        let bytes = 2 * (size_of::<u32>() + size_of::<Occurrence>());
        if queries < 8 || !(768..=(1 << 20) / bytes).contains(&dag.width()) { return None; }
        Some(Self { dag, saved: OnceLock::new() })
    }

    // Only an eligible request reaches this point. A failed build
    // leaves the ordinary per-query scan available to every worker.
    pub(super) fn index(&self, dag: &Dag) -> Option<&Index> {
        if !std::ptr::eq(self.dag, dag) { return None; }
        self.saved.get_or_init(|| Index::new(dag)).as_ref()
    }
}

struct Occurrence {
    key: u64,
    remaining: u32,
    next: u32,
}

pub(super) struct Index {
    heads: Vec<u32>,
    posts: Vec<Occurrence>,
    shortest: usize,
    bits: u32,
    work: usize,
    limit: usize,
}

impl Index {
    fn new(dag: &Dag) -> Option<Self> {
        let width = dag.width();
        let size = width.next_power_of_two();
        let mut heads = reserved(size).ok()?;
        heads.resize(size, 0);
        let mut index = Self {
            heads, posts: reserved(2 * width).ok()?, shortest: 0,
            bits: size.ilog2(), work: 4 * width, limit: 2 * width,
        };
        index.shortest = index.scan(dag)?;
        Some(index)
    }

    pub(super) fn lookup(&self, words: &mut Words, count: usize) -> Option<usize> {
        for i in 0..count {
            let key = words.keys[i];
            let mut j = self.heads[hash(key, self.bits)];
            while j != 0 {
                words.work = words.work.checked_sub(1)?;
                let entry = &self.posts[j as usize - 1];
                if entry.key == key { words.hit(i + 1, entry.remaining as usize)?; }
                j = entry.next;
            }
        }
        Some(self.shortest)
    }
}

impl Scan for Index {
    fn budget(&mut self) -> &mut usize { &mut self.work }

    fn record(&mut self, key: u64, remaining: usize) -> Option<()> {
        if self.posts.len() == self.limit { return None; }
        let head = &mut self.heads[hash(key, self.bits)];
        self.posts.push(Occurrence { key, remaining: remaining as u32, next: *head });
        *head = self.posts.len() as u32;
        Some(())
    }
}
