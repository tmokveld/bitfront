// Mirror the library root for the test oracles without shipping them in Bitfront.
use bitfront::*;

#[path = "../../src/affine/tests/oracle.rs"]
pub mod affine_oracle;
#[path = "../../src/tests/local/oracle.rs"]
pub mod local_oracle;
#[path = "../../src/tests/oracle.rs"]
pub mod unit;

// Keep the query length independent of edits to the target. Zero-length inputs
// are useful, and limits bound the scalar reference work even on artifact replay.
pub fn pair(bytes: &[u8], split: u8, max_query: usize, max_target: usize) -> (&[u8], &[u8]) {
    let n = usize::from(split) % (bytes.len().min(max_query) + 1);
    let (query, target) = bytes.split_at(n);
    (query, &target[..target.len().min(max_target)])
}
