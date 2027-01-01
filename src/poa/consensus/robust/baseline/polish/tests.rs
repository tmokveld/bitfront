use super::*;

// Independent sum over full scripts for a tiny, unbanded model.
// Consume a column by skipping a draft byte, pairing two bytes or
// adding an extra observed byte. No row scaling or shared prefixes.
fn mass(word: &[u8], read: &[u8], t: Weights) -> f64 {
    if word.is_empty() && read.is_empty() {
        return 1.;
    }
    let mut sum = 0.;
    if let Some((&a, tail)) = word.split_first() {
        sum += t.skip * mass(tail, read, t);
        if let Some((&b, rest)) = read.split_first() {
            sum += (if a == b { t.same } else { t.other }) * mass(tail, rest, t);
        }
    }
    if !read.is_empty() {
        sum += t.extra * mass(word, &read[1..], t);
    }
    sum
}

#[test]
fn full_width_letter_scores_agree_with_all_scripts() {
    let t = Weights { same: 0.78, other: 0.085, skip: 0.073, extra: 0.031 };
    let letters = [0x00, 0xfe];
    let words: Vec<Vec<_>> = (1..32)
        .map(|mut k| {
            let mut w = Vec::new();
            while k > 1 {
                w.push(letters[k % 2]);
                k /= 2;
            }
            w
        })
        .collect();
    let mut pass = Pass::default();
    for word in &words {
        for read in &words {
            let mut scores = vec![0; 5 * (word.len() + 1)];
            assert!(
                pass.observe(word, read, 10, t, Votes::Letters(&letters, &mut scores)).unwrap()
            );
            let z = mass(word, read, t);
            for (i, row) in scores.chunks_exact(5).enumerate() {
                let score = |n, offer: &[u8]| {
                    let next = [&word[..i], offer, &word[i + n..]].concat();
                    ((mass(&next, read, t) / z).ln() * 1024.).round() as i64
                };
                if i < word.len() {
                    assert_eq!(row[0], score(1, &[]));
                }
                for (k, letter) in letters.iter().enumerate() {
                    let one = std::slice::from_ref(letter);
                    assert_eq!(row[2 * k + 1], score(0, one));
                    if i < word.len() {
                        assert_eq!(row[2 * k + 2], score(1, one));
                    }
                }
            }
        }
    }
}
