use super::{
    Group, Pair,
    engine::{Engine, Job},
    native::EXT,
};
use std::{
    fmt::Write as _,
    io::{self, Write},
};

pub(super) const HEADER: &str = "engine,band,id,qlen,tlen,delta,w,z,bonus,flags,score,consumed_q,consumed_t,dropped,reach,trace_valid,reference,loss,status,source";

fn cell(v: Option<i32>) -> String {
    v.map(|x| x.to_string()).unwrap_or_default()
}

fn capture_matches(p: &Pair, fields: [i32; 8], words: &[u32]) {
    let c = p.capture.as_ref().unwrap();
    let mut sam = String::new();
    for &word in words {
        write!(sam, "{}{}", word >> 4, b"MID"[(word & 15) as usize] as char).unwrap();
    }
    if sam.is_empty() {
        sam.push('*');
    }
    assert_eq!(fields, c.fields, "captured call {}", c.id);
    assert_eq!(sam, c.cigar, "captured call {}", c.id);
}

// Check both the *returned* endpoint and the intended objective. An early
// prefix is not an alternative global path, even when its score is higher.
pub(super) fn validate(
    out: &mut impl Write,
    g: &Group,
    path: bool,
    jobs: &[Job],
    engines: &mut [Engine],
) -> io::Result<()> {
    let id = g.id(path);
    for p in &g.inputs {
        let s = p.scheme;
        if g.local() {
            let c = p.capture.as_ref().unwrap();
            let opt = s.scalar(&p.query, &p.target, true).best;
            for (&job, engine) in jobs.iter().zip(engines.iter_mut()) {
                let score = engine.run::<true>(job, path, p);
                assert_eq!(score, opt, "local score on call {}", c.id);
                if let Engine::Striped(a) = engine {
                    let v = a.result();
                    assert_eq!(v.fields[0], c.fields[0]);
                    assert_eq!(v.fields[3..5], c.fields[3..5]);
                    let (i, j) = ((v.fields[3] + 1) as usize, (v.fields[4] + 1) as usize);
                    assert_eq!(s.scalar(&p.query[..i], &p.target[..j], true).global, opt);
                }
                writeln!(
                    out,
                    "{id},{},{},{},{},{},-1,-1,-1,0,{score},,,0,0,,{opt},0,optimal,scalar",
                    job.key(),
                    c.id,
                    p.query.len(),
                    p.target.len(),
                    p.query.len().abs_diff(p.target.len())
                )?;
            }
            continue;
        }
        let oracle = (p.cells() <= 1_048_576).then(|| s.oracle(&p.query, &p.target));
        let mut global = oracle.map(|o| o.global);
        let mut extension = oracle.map(|o| (o.best, o.query_end));
        let mut source = if oracle.is_some() { "scalar" } else { "none" };
        let mut ext_source = source;
        // Determine references first so results are independent of output order.
        for (&job, engine) in jobs.iter().zip(engines.iter_mut()) {
            if !matches!(job, Job::Bitfront | Job::Wfa | Job::Native("ksw" | "uncut", _)) {
                continue;
            }
            let score = engine.run::<true>(job, path, p);
            if job.name() == "uncut" {
                let Engine::Ksw(a) = engine else { unreachable!() };
                let v = a.result();
                if let Some((best, end)) = extension {
                    assert_eq!((v.fields[2], v.fields[5]), (best, end), "{id}");
                } else {
                    extension = Some((v.fields[2], v.fields[5]));
                    ext_source = "uncut";
                }
            } else if let Some(expected) = global {
                assert_eq!(
                    score,
                    expected,
                    "{id},{} call {:?}",
                    job.name(),
                    p.capture.as_ref().map(|c| c.id)
                );
                if source != "scalar" {
                    source = "cross";
                }
            } else {
                global = Some(score);
                source = "single";
            }
        }
        for (&job, engine) in jobs.iter().zip(engines.iter_mut()) {
            if matches!(job, Job::Encode) {
                continue;
            }
            let cfg = job.params(p, path);
            let mut score = if matches!(job, Job::Bitfront | Job::Wfa) {
                global.unwrap()
            } else if matches!(job, Job::Native("ksw" | "uncut", _)) {
                0
            } else {
                engine.run::<true>(job, path, p)
            };
            let (mut i, mut j, mut dropped, mut reach) = (p.query.len(), p.target.len(), 0, 0);
            let mut valid = true;
            if let Engine::Ksw(a) = engine {
                let v = a.result();
                if matches!(job, Job::Captured) {
                    capture_matches(p, v.fields, v.cigar);
                }
                dropped = v.fields[1];
                reach = v.fields[7];
                (i, j, score) = v.endpoint(p, cfg);
                if path {
                    valid = v.replay(p, cfg) == Some(score);
                } else {
                    assert!(v.cigar.is_empty());
                }
                if matches!(job, Job::Native("ksw" | "uncut", _)) {
                    assert!(valid && dropped == 0, "{id}");
                }
            }
            let ext = cfg.flags & EXT != 0;
            let bonus = cfg.bonus;
            let reference = if ext { extension.map(|(best, end)| best.max(end + bonus)) } else { global };
            let partial = !ext && (dropped != 0 || i != p.query.len() || j != p.target.len());
            let objective = score + if reach != 0 { bonus } else { 0 };
            let loss = reference.filter(|_| !partial && valid).map(|x| x - objective);
            let status = if !valid {
                "invalid"
            } else if partial {
                "incomplete"
            } else {
                match loss {
                    Some(0) => "optimal",
                    Some(v) if v > 0 => "suboptimal",
                    Some(_) => "excess",
                    None => "unknown",
                }
            };
            let cid = p.capture.as_ref().map_or(0, |c| c.id);
            let trace = if path { if valid { "1" } else { "0" } } else { "" };
            let src = if ext { ext_source } else { source };
            let flags = cfg.flags;
            writeln!(
                out,
                "{id},{},{cid},{},{},{},{},{},{bonus},{flags},{score},{i},{j},{dropped},{reach},{trace},{},{},{status},{src}",
                job.key(),
                p.query.len(),
                p.target.len(),
                p.query.len().abs_diff(p.target.len()),
                cfg.w,
                cfg.z,
                cell(reference),
                cell(loss)
            )?;
        }
    }
    Ok(())
}
