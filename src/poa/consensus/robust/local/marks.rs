//! Reconsider substitutions inside an otherwise regular interval.
//! A return to the original byte refunds the penalty for changing it.

use super::super::{
    Estimate, Graph, Reads, Result, alphabet, copy,
    emission::{Rates, Scores, Workspace},
    filled, fit, project, push, repeat,
};
use super::data::Data;
use std::cmp::Reverse;

fn step(scores: &Scores, source: &[u8], w: &[u8], cost: i64, spacing: usize) -> Result<Option<Vec<u8>>> {
    let mut edits = Vec::new();
    for i in 4..w.len() - 4 {
        for (j, &c) in scores.letters.iter().enumerate() {
            if c == w[i] {
                continue;
            }
            let refund = if w[i] == source[i] { 0 } else { cost };
            let penalty = if c == source[i] { 0 } else { cost };
            let gain = scores.changes[i * scores.pitch + 2 * j + 2] + refund - penalty;
            if gain > 0 {
                push(&mut edits, (Reverse(gain), i, c))?;
            }
        }
    }
    if edits.is_empty() {
        return Ok(None);
    }
    edits.sort_unstable();
    let mut out = copy(w)?;
    let mut blocked = filled(w.len(), false)?;
    for (_, i, c) in edits {
        if blocked[i] {
            continue;
        }
        out[i] = c;
        blocked[i.saturating_sub(spacing)..(i + 1 + spacing).min(w.len())].fill(true);
    }
    Ok(Some(out))
}

pub(in super::super) fn revise(g: &Graph, v: &Estimate, reads: &Reads) -> Result<Option<Estimate>> {
    let w = &v.word;
    if !(140..=2048).contains(&w.len())
        || !(6..=64).contains(&reads.len())
        || reads.iter().any(|r| r.is_empty() || r.len() > 3072)
    {
        return Ok(None);
    }
    let region = match repeat::span(w)? {
        Some(r) => r,
        None => require!(repeat::lag(w)?),
    };
    let span = region.length();
    if region.motif.len() < 2 || span < 100 || span * 4 < w.len() || region.covered * 10 < span * 8 {
        return Ok(None);
    }
    let range = region.left..region.right;
    let original = &w[range.clone()];
    let letters = alphabet(reads)?;
    let mut rates = Rates { copy: 0.20, ..Rates::balanced(0.17) };
    let data = require!(Data::new(w, reads, rates, region)?);
    if data.disruptions * 9 > span {
        return Ok(None);
    }
    let weights = filled(span, 1.)?;
    let mut tmp = Workspace::default();
    let mut observe = |word: &[u8], p| {
        let mut score = Scores::new(word, &letters, Vec::new())?;
        for cut in &data.cuts {
            let ch = fit::individual(p, cut.scale).kernel(letters.len());
            if !score.observe(word, cut.local, 22, ch, &weights, &mut tmp)? {
                return Ok(None);
            }
        }
        Ok(Some(score))
    };
    for _ in 0..2 {
        let score = require!(observe(original, rates)?);
        rates = fit::update(rates, score.amounts, false, fit::Shrink::Free);
    }
    let mut scores = require!(observe(original, rates)?);
    let penalty = fit::threshold(10.);
    let mut current = copy(original)?;
    let mut last = fit::threshold(scores.log);
    for pass in 0..8 {
        let spacing = if pass < 2 { 44 } else { 26 };
        let Some(next) = step(&scores, original, &current, penalty, spacing)? else { break };
        let fresh = require!(observe(&next, rates)?);
        let n = next.iter().zip(original).filter(|(a, b)| a != b).count();
        let value = fit::threshold(fresh.log) - penalty * n as i64;
        if n * 10 > span || value <= last {
            break;
        }
        current = next;
        last = value;
        scores = fresh;
    }
    if current == original {
        return Ok(None);
    }
    let mut word = copy(w)?;
    word[range].copy_from_slice(&current);
    let answer = project::nearest(g, &word)?;
    Ok(Some(Estimate::new(word, answer)))
}
