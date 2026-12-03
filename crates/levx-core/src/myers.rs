//! Myers/Hyyrö bit-vector Levenshtein distance, generalised two ways:
//! multi-word (patterns longer than 64 symbols) and multi-lane (one pattern
//! against `L` texts at once, laid out so the lane loop auto-vectorises).

use std::array;

/// Match masks of one 64-symbol pattern block, indexed by `code & 7`.
/// Codes ≥ 4 (unknown bases) have empty masks and therefore never match.
pub type PeqBlock = [u64; 8];
/// Vertical delta vectors (`+1` bits, `-1` bits) of one block, per lane.
pub type State<const L: usize> = ([u64; L], [u64; L]);

/// Builds the match masks of `pattern` into `peq`, reusing its allocation.
pub fn build_peq(pattern: &[u8], peq: &mut Vec<PeqBlock>) {
    peq.clear();
    peq.resize(pattern.len().div_ceil(64), [0; 8]);
    for (i, &code) in pattern.iter().enumerate() {
        if code < 4 {
            peq[i / 64][code as usize] |= 1 << (i % 64);
        }
    }
}

/// Edit distance between the first `m` pattern symbols described by `peq` and
/// each of `L` texts of one common length. With `search` off this is the global
/// (Levenshtein) distance; with it on, the smallest distance between the pattern
/// and any substring of the text. `state` needs at least `⌈m/64⌉` blocks.
#[inline(always)]
pub fn kernel<const L: usize>(
    peq: &[PeqBlock],
    m: usize,
    texts: [&[u8]; L],
    search: bool,
    state: &mut [State<L>],
) -> [u16; L] {
    let blocks = m.div_ceil(64);
    let (peq, state) = (&peq[..blocks], &mut state[..blocks]);
    let n = texts[0].len();
    let texts = texts.map(|t| &t[..n]);
    state.fill(([!0; L], [0; L]));
    let (last, last_bit) = (blocks - 1, (m - 1) % 64);
    let mut score = [m as i32; L];
    let mut best = score;
    // `t` indexes every lane's text, which an iterator over one of them cannot do.
    #[allow(clippy::needless_range_loop)]
    for t in 0..n {
        let codes: [usize; L] = array::from_fn(|l| (texts[l][t] & 7) as usize);
        // Horizontal deltas entering the first block: the top matrix row counts
        // text symbols for a global distance and is free when searching.
        let (mut ph_in, mut mh_in) = ([u64::from(!search); L], [0u64; L]);
        for (b, (masks, (pv, mv))) in peq.iter().zip(state.iter_mut()).enumerate() {
            let out_bit = if b == last { last_bit } else { 63 };
            let eq: [u64; L] = array::from_fn(|l| masks[codes[l]]);
            for l in 0..L {
                let xv = eq[l] | mv[l];
                let eq = eq[l] | mh_in[l];
                let xh = ((eq & pv[l]).wrapping_add(pv[l]) ^ pv[l]) | eq;
                let ph = mv[l] | !(xh | pv[l]);
                let mh = pv[l] & xh;
                let (ph_out, mh_out) = ((ph >> out_bit) & 1, (mh >> out_bit) & 1);
                let (ph, mh) = ((ph << 1) | ph_in[l], (mh << 1) | mh_in[l]);
                pv[l] = mh | !(xv | ph);
                mv[l] = ph & xv;
                ph_in[l] = ph_out;
                mh_in[l] = mh_out;
            }
        }
        for l in 0..L {
            score[l] += ph_in[l] as i32 - mh_in[l] as i32;
            best[l] = best[l].min(score[l]);
        }
    }
    (if search { best } else { score }).map(|s| s as u16)
}

/// Distance between `pattern` and `text`: global, or to the best-matching
/// substring of `text` when `search` is on.
pub fn distance(pattern: &[u8], text: &[u8], search: bool) -> u16 {
    if pattern.is_empty() {
        return if search { 0 } else { text.len() as u16 };
    }
    let mut peq = Vec::new();
    build_peq(pattern, &mut peq);
    kernel::<1>(
        &peq,
        pattern.len(),
        [text],
        search,
        &mut vec![([0], [0]); peq.len()],
    )[0]
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::synth::Rng;

    /// Textbook dynamic programme; unknown bases (code ≥ 4) never match.
    pub fn reference(a: &[u8], b: &[u8], search: bool) -> u16 {
        let mut row: Vec<u16> = (0..=a.len() as u16).collect();
        let mut best = row[a.len()];
        for (j, &y) in b.iter().enumerate() {
            let mut diagonal = row[0];
            row[0] = if search { 0 } else { j as u16 + 1 };
            for (i, &x) in a.iter().enumerate() {
                let substitution = diagonal + u16::from(x != y || x >= 4);
                diagonal = row[i + 1];
                row[i + 1] = substitution.min(diagonal + 1).min(row[i] + 1);
            }
            best = best.min(row[a.len()]);
        }
        if search {
            best
        } else {
            row[a.len()]
        }
    }

    fn random(rng: &mut Rng, len: usize, alphabet: u64) -> Vec<u8> {
        (0..len).map(|_| rng.below(alphabet) as u8).collect()
    }

    #[test]
    fn matches_reference_across_block_boundaries() {
        let mut rng = Rng::new(7);
        for len in [1, 2, 10, 63, 64, 65, 100, 127, 128, 129, 200, 1000] {
            for alphabet in [2, 4, 5] {
                let a = random(&mut rng, len, alphabet);
                let unrelated = random(&mut rng, len + len / 2, alphabet);
                // A lightly mutated, shifted copy exercises the low-distance regime.
                let mut related = a.repeat(2);
                for _ in 0..len / 5 {
                    let at = rng.below(related.len() as u64) as usize;
                    related[at] = rng.below(4) as u8;
                }
                related.rotate_left(len / 7);
                for text in [&unrelated, &related] {
                    for (search, text) in
                        [(false, &text[..len]), (true, &text[..]), (false, &text[..])]
                    {
                        assert_eq!(
                            distance(&a, text, search),
                            reference(&a, text, search),
                            "len {len} search {search}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn lanes_agree_with_scalar_and_prefixes_share_masks() {
        let mut rng = Rng::new(11);
        let pattern = random(&mut rng, 300, 4);
        let texts: [Vec<u8>; 4] = array::from_fn(|_| random(&mut rng, 500, 4));
        let mut peq = Vec::new();
        build_peq(&pattern, &mut peq);
        let mut state = vec![([0; 4], [0; 4]); peq.len()];
        for (m, n, search) in [
            (10, 10, false),
            (100, 100, false),
            (300, 300, false),
            (10, 500, true),
            (100, 199, true),
        ] {
            let got = kernel::<4>(
                &peq,
                m,
                array::from_fn(|l| &texts[l][..n]),
                search,
                &mut state,
            );
            for l in 0..4 {
                assert_eq!(
                    got[l],
                    reference(&pattern[..m], &texts[l][..n], search),
                    "m {m} lane {l}"
                );
            }
        }
    }

    #[test]
    fn identical_unknown_and_empty() {
        assert_eq!(distance(&[0, 1, 2, 3], &[0, 1, 2, 3], false), 0);
        assert_eq!(distance(&[1, 2], &[0, 1, 2, 3], true), 0);
        assert_eq!(distance(&[4, 4, 4], &[4, 4, 4], false), 3);
        assert_eq!(distance(&[], &[0, 1], false), 2);
        assert_eq!(distance(&[], &[0, 1], true), 0);
    }
}
