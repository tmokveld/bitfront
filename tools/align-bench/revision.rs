use bitfront_bench::{run_with_revision, score_with};

fn main() {
    run_with_revision(env!("BITFRONT_PREVIOUS_COMMIT"), cfg!(feature = "infix"), |mode, query, target, cutoff| {
        score_with!(previous, mode, query, target, cutoff, feature = "infix")
    });
}
