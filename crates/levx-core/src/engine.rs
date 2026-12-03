//! Grid layout, resolution tiers and row-wise distance computation.

use crate::myers::{build_peq, kernel, PeqBlock, State};
use crate::seq::{parse_bp, Genome};
use std::ops::Range;

/// Value of a pair that was not computed (inter-chromosomal pairs when `trans` is off).
pub const MISSING: u16 = u16::MAX;
/// Texts compared against one pattern simultaneously.
pub const LANES: usize = 8;
const LONGEST_WINDOW: usize = MISSING as usize - 1;

/// Pairs separated by at most `max_separation` bp are compared over `window` bp.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Tier {
    pub max_separation: u64,
    pub window: usize,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Params {
    /// Distance in bp between consecutive grid points.
    pub grid: usize,
    /// Tiers by increasing separation; the last one also covers everything beyond it.
    pub tiers: Vec<Tier>,
    /// Also compare each window against the reverse complement of the other.
    pub both_strands: bool,
    /// Also compare loci on different sequences, with the last tier's window.
    pub trans: bool,
    /// Instead of the Levenshtein distance between two windows, search the
    /// window of the first locus in the whole grid cell of the second: the
    /// distance to its best-matching substring. Unlike the global distance,
    /// this does not depend on how a repeat happens to be phased on the grid.
    pub local: bool,
}

impl Default for Params {
    fn default() -> Self {
        Self {
            grid: 1_000,
            tiers: vec![
                Tier {
                    max_separation: 100_000,
                    window: 10,
                },
                Tier {
                    max_separation: 1_000_000,
                    window: 100,
                },
                Tier {
                    max_separation: u64::MAX,
                    window: 1_000,
                },
            ],
            both_strands: false,
            trans: false,
            local: false,
        }
    }
}

impl Params {
    /// Grid and tiers for a genome of `total_len` bp sampled at about
    /// `target_points` points: the farthest pairs are compared over a whole grid
    /// cell (at most 1 kb), closer ones over a half and a quarter of that.
    pub fn auto(total_len: u64, target_points: usize) -> Self {
        let raw = (total_len / target_points.max(1) as u64).max(10);
        let magnitude = 10u64.pow(raw.ilog10());
        let grid = [1, 2, 5, 10]
            .into_iter()
            .map(|k| k * magnitude)
            .find(|&g| g >= raw)
            .unwrap_or(raw);
        let far = grid.min(1_000) as usize;
        let mut tiers = vec![
            Tier {
                max_separation: 100 * grid,
                window: (far / 4).max(16),
            },
            Tier {
                max_separation: 1_000 * grid,
                window: (far / 2).max(16),
            },
            Tier {
                max_separation: u64::MAX,
                window: far.max(16),
            },
        ];
        tiers.dedup_by(|next, kept| {
            let same = next.window == kept.window;
            if same {
                kept.max_separation = next.max_separation;
            }
            same
        });
        Self {
            grid: grid as usize,
            tiers,
            ..Self::default()
        }
    }

    /// Parses `separation:window` pairs such as `100k:10,1M:100,inf:1000`.
    pub fn parse_tiers(spec: &str) -> Result<Vec<Tier>, String> {
        spec.split(',')
            .map(|tier| {
                let invalid =
                    || format!("invalid tier '{tier}' (expected separation:window, e.g. 100k:10)");
                let (separation, window) = tier.split_once(':').ok_or_else(invalid)?;
                Ok(Tier {
                    max_separation: parse_bp(separation).ok_or_else(invalid)?,
                    window: parse_bp(window).ok_or_else(invalid)? as usize,
                })
            })
            .collect()
    }

    pub fn max_window(&self) -> usize {
        self.tiers.iter().map(|t| t.window).max().unwrap_or(0)
    }

    /// Length of the text a window of `window` bp is compared against.
    pub fn text_len(&self, window: usize) -> usize {
        if self.local {
            self.grid + window - 1
        } else {
            window
        }
    }

    fn validate(&self) -> Result<(), String> {
        if self.grid == 0 {
            return Err("grid spacing must be at least 1 bp".into());
        }
        if self.tiers.is_empty() {
            return Err("at least one resolution tier is required".into());
        }
        if let Some(t) = self
            .tiers
            .iter()
            .find(|t| !(1..=LONGEST_WINDOW).contains(&t.window))
        {
            return Err(format!(
                "window of {} bp is outside 1..={LONGEST_WINDOW}",
                t.window
            ));
        }
        if self
            .tiers
            .windows(2)
            .any(|w| w[0].max_separation >= w[1].max_separation)
        {
            return Err("tier separations must be strictly increasing".into());
        }
        Ok(())
    }
}

/// A run of grid points `js` compared against one row with the same window.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Segment {
    /// Tier index, or the number of tiers for inter-chromosomal pairs.
    pub class: usize,
    pub window: usize,
    /// Sequence holding `js`.
    pub chrom: usize,
    pub js: Range<usize>,
}

/// Per-thread buffers reused across rows.
#[derive(Default)]
pub struct Scratch {
    peq: Vec<PeqBlock>,
    state: Vec<State<LANES>>,
}

pub struct Engine {
    genome: Genome,
    params: Params,
    /// Grid-point index range of every sequence.
    ranges: Vec<Range<usize>>,
    /// Largest index separation covered by each tier but the last.
    steps: Vec<usize>,
    /// Reverse-complemented sequences, when both strands are compared.
    reverse: Vec<Vec<u8>>,
    max_window: usize,
}

impl Engine {
    /// Validates `params` against `genome` and returns the grid-point range of every sequence.
    pub fn layout(genome: &Genome, params: &Params) -> Result<Vec<Range<usize>>, String> {
        params.validate()?;
        let span = params.text_len(params.max_window());
        let mut n = 0;
        let mut ranges = Vec::with_capacity(genome.seqs.len());
        for seq in &genome.seqs {
            let len = seq.codes.len();
            if len > u32::MAX as usize {
                return Err(format!("sequence '{}' is longer than 4 Gbp", seq.name));
            }
            let points = if len < span {
                0
            } else {
                (len - span) / params.grid + 1
            };
            ranges.push(n..n + points);
            n += points;
        }
        if n < 2 {
            return Err(format!(
                "fewer than two grid points: a sequence must span at least {} bp (grid {} bp, longest window {} bp)",
                params.grid + span,
                params.grid,
                params.max_window()
            ));
        }
        Ok(ranges)
    }

    pub fn new(genome: Genome, params: Params) -> Result<Self, String> {
        let ranges = Self::layout(&genome, &params)?;
        let (n, max_window) = (ranges[ranges.len() - 1].end, params.max_window());
        let steps = params.tiers[..params.tiers.len() - 1]
            .iter()
            .map(|t| (t.max_separation / params.grid as u64).min(n as u64) as usize)
            .collect();
        let reverse = if params.both_strands {
            genome.seqs.iter().map(|s| s.reverse_complement()).collect()
        } else {
            Vec::new()
        };
        Ok(Self {
            genome,
            params,
            ranges,
            steps,
            reverse,
            max_window,
        })
    }

    pub fn into_genome(self) -> Genome {
        self.genome
    }

    pub fn genome(&self) -> &Genome {
        &self.genome
    }

    pub fn params(&self) -> &Params {
        &self.params
    }

    /// Number of grid points.
    pub fn n(&self) -> usize {
        self.ranges.last().map_or(0, |r| r.end)
    }

    pub fn ranges(&self) -> &[Range<usize>] {
        &self.ranges
    }

    /// Number of distance classes: one per tier plus one for inter-chromosomal pairs.
    pub fn classes(&self) -> usize {
        self.params.tiers.len() + 1
    }

    pub fn class_window(&self, class: usize) -> usize {
        self.params.tiers[class.min(self.params.tiers.len() - 1)].window
    }

    /// Sequence index and start position (bp) of grid point `i`.
    pub fn locate(&self, i: usize) -> (usize, usize) {
        let chrom = self.ranges.partition_point(|r| r.end <= i);
        (chrom, (i - self.ranges[chrom].start) * self.params.grid)
    }

    /// Number of forward pairs that are actually computed.
    pub fn pairs(&self) -> u64 {
        let triangle = |n: usize| (n as u64) * (n as u64).saturating_sub(1) / 2;
        if self.params.trans {
            triangle(self.n())
        } else {
            self.ranges.iter().map(|r| triangle(r.len())).sum()
        }
    }

    /// Runs of columns `j > i` of row `i` that share a window, in column order.
    #[inline(always)]
    pub fn segments(&self, i: usize) -> impl Iterator<Item = Segment> + '_ {
        let chrom = self.locate(i).0;
        let end = self.ranges[chrom].end;
        let mut from = i + 1;
        let cis = self
            .params
            .tiers
            .iter()
            .enumerate()
            .filter_map(move |(class, tier)| {
                let to = self
                    .steps
                    .get(class)
                    .map_or(end, |&step| end.min(i + step + 1));
                let js = from..to.max(from);
                from = js.end;
                (!js.is_empty()).then_some(Segment {
                    class,
                    window: tier.window,
                    chrom,
                    js,
                })
            });
        let (class, window) = (self.params.tiers.len(), self.class_window(usize::MAX));
        let trans = self.ranges[if self.params.trans {
            chrom + 1
        } else {
            self.ranges.len()
        }..]
            .iter()
            .zip(chrom + 1..)
            .filter(|(js, _)| !js.is_empty())
            .map(move |(js, chrom)| Segment {
                class,
                window,
                chrom,
                js: js.clone(),
            });
        cis.chain(trans)
    }

    /// Computes row `i`: `forward[j - i - 1]` for `j > i` and, when both strands are
    /// compared, `reverse[j - i]` for `j ≥ i` (so `reverse[0]` measures how
    /// palindromic the locus is). Pairs that are not computed are [`MISSING`].
    pub fn row(&self, i: usize, scratch: &mut Scratch, forward: &mut [u16], reverse: &mut [u16]) {
        #[cfg(target_arch = "x86_64")]
        if is_x86_feature_detected!("avx2") {
            // SAFETY: AVX2 support was just verified at run time.
            return unsafe { self.row_avx2(i, scratch, forward, reverse) };
        }
        self.row_generic(i, scratch, forward, reverse);
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    unsafe fn row_avx2(
        &self,
        i: usize,
        scratch: &mut Scratch,
        forward: &mut [u16],
        reverse: &mut [u16],
    ) {
        self.row_generic(i, scratch, forward, reverse);
    }

    #[inline(always)]
    fn row_generic(
        &self,
        i: usize,
        scratch: &mut Scratch,
        forward: &mut [u16],
        reverse: &mut [u16],
    ) {
        let n = self.n();
        let (grid, both, local) = (
            self.params.grid,
            self.params.both_strands,
            self.params.local,
        );
        assert_eq!(
            forward.len(),
            n - i - 1,
            "forward buffer must hold columns i+1..n"
        );
        assert_eq!(
            reverse.len(),
            if both { n - i } else { 0 },
            "reverse buffer must hold columns i..n"
        );
        let (chrom, pos) = self.locate(i);
        let Scratch { peq, state } = scratch;
        build_peq(
            &self.genome.seqs[chrom].codes[pos..pos + self.max_window],
            peq,
        );
        state.resize(peq.len(), ([0; LANES], [0; LANES]));

        if both {
            let window = self.params.tiers[0].window;
            let strand = &self.reverse[chrom];
            let end = strand.len() - pos;
            let text = &strand[end - self.params.text_len(window)..end];
            reverse[0] = kernel(peq, window, [text; LANES], local, state)[0];
        }
        for Segment {
            window, chrom, js, ..
        } in self.segments(i)
        {
            let first = (js.start - self.ranges[chrom].start) * grid;
            let codes = &self.genome.seqs[chrom].codes;
            let text = self.params.text_len(window);
            fill(
                peq,
                window,
                local,
                state,
                &mut forward[js.start - i - 1..js.end - i - 1],
                |k| &codes[first + k * grid..][..text],
            );
            if both {
                let strand = &self.reverse[chrom];
                let last = strand.len() - first;
                fill(
                    peq,
                    window,
                    local,
                    state,
                    &mut reverse[js.start - i..js.end - i],
                    |k| &strand[last - k * grid - text..last - k * grid],
                );
            }
        }
        if !self.params.trans {
            let computed = self.ranges[chrom].end - i;
            forward[computed - 1..].fill(MISSING);
            if both {
                reverse[computed..].fill(MISSING);
            }
        }
    }
}

/// Fills `out[k]` with the distance between the pattern and `text(k)`, `LANES` at a time.
#[inline(always)]
fn fill<'a>(
    peq: &[PeqBlock],
    window: usize,
    search: bool,
    state: &mut [State<LANES>],
    out: &mut [u16],
    text: impl Fn(usize) -> &'a [u8],
) {
    let last = out.len() - 1;
    for (chunk, lanes) in out.chunks_mut(LANES).enumerate() {
        let texts = std::array::from_fn(|l| text((chunk * LANES + l).min(last)));
        lanes.copy_from_slice(&kernel(peq, window, texts, search, state)[..lanes.len()]);
    }
}

/// Borrowed dense `n × n` matrix: forward distances above the diagonal;
/// below it their mirror or, when both strands were compared, the
/// reverse-complement distances (diagonal included).
#[derive(Clone, Copy)]
pub struct MatrixView<'a> {
    pub n: usize,
    pub data: &'a [u16],
}

impl<'a> MatrixView<'a> {
    pub fn new(n: usize, data: &'a [u16]) -> Result<Self, String> {
        if data.len() == n * n {
            Ok(Self { n, data })
        } else {
            Err(format!(
                "matrix holds {} cells, expected {n}×{n}",
                data.len()
            ))
        }
    }

    #[inline(always)]
    pub fn at(&self, row: usize, col: usize) -> u16 {
        self.data[row * self.n + col]
    }
}

/// Owned dense matrix assembled from rows.
pub struct Matrix {
    pub n: usize,
    pub data: Vec<u16>,
}

impl Matrix {
    pub fn zeros(n: usize) -> Self {
        Self {
            n,
            data: vec![0; n * n],
        }
    }

    pub fn view(&self) -> MatrixView<'_> {
        MatrixView {
            n: self.n,
            data: &self.data,
        }
    }

    /// Stores a row produced by [`Engine::row`].
    pub fn scatter(&mut self, i: usize, forward: &[u16], reverse: &[u16]) {
        let n = self.n;
        self.data[i * n + i + 1..(i + 1) * n].copy_from_slice(forward);
        let below = if reverse.is_empty() {
            forward
        } else {
            &reverse[1..]
        };
        for (k, &d) in below.iter().enumerate() {
            self.data[(i + 1 + k) * n + i] = d;
        }
        self.data[i * n + i] = reverse.first().copied().unwrap_or(0);
    }

    /// Computes the whole matrix on the calling thread.
    pub fn compute(engine: &Engine) -> Self {
        let n = engine.n();
        let both = engine.params().both_strands;
        let mut matrix = Self::zeros(n);
        let mut scratch = Scratch::default();
        let (mut forward, mut reverse) = (vec![0; n], vec![0; n]);
        for i in 0..n {
            let reverse = &mut reverse[..if both { n - i } else { 0 }];
            engine.row(i, &mut scratch, &mut forward[..n - i - 1], reverse);
            matrix.scatter(i, &forward[..n - i - 1], reverse);
        }
        matrix
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::myers::tests::reference;
    use crate::synth::synthesize;

    fn tiers() -> Vec<Tier> {
        Params::parse_tiers("1k:10,5k:70,inf:130").unwrap()
    }

    #[test]
    fn rows_match_reference_for_every_tier_strand_trans_pair_and_mode() {
        for local in [false, true] {
            let genome = synthesize(24_000, 2, 3).0;
            let params = Params {
                grid: 200,
                tiers: tiers(),
                both_strands: true,
                trans: true,
                local,
            };
            let engine = Engine::new(genome, params).unwrap();
            let matrix = Matrix::compute(&engine);
            let n = engine.n();
            assert_eq!(engine.pairs(), (n * (n - 1) / 2) as u64);
            let mut classes = vec![0usize; engine.classes()];
            for i in 0..n {
                let (ci, pi) = engine.locate(i);
                let a = &engine.genome().seqs[ci].codes;
                let own = rc(&a[pi..pi + engine.params().text_len(10)]);
                assert_eq!(
                    matrix.view().at(i, i),
                    reference(&a[pi..pi + 10], &own, local)
                );
                for seg in engine.segments(i) {
                    classes[seg.class] += seg.js.len();
                    for j in seg.js {
                        let (cj, pj) = engine.locate(j);
                        assert_eq!(cj, seg.chrom);
                        let b = &engine.genome().seqs[cj].codes
                            [pj..pj + engine.params().text_len(seg.window)];
                        let pattern = &a[pi..pi + seg.window];
                        assert_eq!(
                            matrix.view().at(i, j),
                            reference(pattern, b, local),
                            "forward {i},{j}"
                        );
                        assert_eq!(
                            matrix.view().at(j, i),
                            reference(pattern, &rc(b), local),
                            "reverse {i},{j}"
                        );
                    }
                }
            }
            assert!(
                classes.iter().all(|&count| count > 0),
                "every class is exercised: {classes:?}"
            );
        }
    }

    fn rc(codes: &[u8]) -> Vec<u8> {
        crate::seq::Sequence {
            name: String::new(),
            codes: codes.to_vec(),
        }
        .reverse_complement()
    }

    #[test]
    fn cis_only_marks_trans_pairs_missing_and_mirrors() {
        let genome = synthesize(12_000, 2, 5).0;
        let engine = Engine::new(
            genome,
            Params {
                grid: 500,
                tiers: tiers(),
                ..Params::default()
            },
        )
        .unwrap();
        let matrix = Matrix::compute(&engine);
        let view = matrix.view();
        let boundary = engine.ranges()[0].end;
        assert!(boundary > 1 && boundary < engine.n() - 1);
        for i in 0..engine.n() {
            assert_eq!(view.at(i, i), 0);
            for j in 0..engine.n() {
                assert_eq!(view.at(i, j), view.at(j, i));
                assert_eq!(view.at(i, j) == MISSING, (i < boundary) != (j < boundary));
            }
        }
    }

    #[test]
    fn auto_parameters_scale_with_genome_size() {
        let small = Params::auto(40_000, 2_000);
        assert_eq!((small.grid, small.tiers.len()), (20, 2));
        assert_eq!(
            small.tiers[0],
            Tier {
                max_separation: 20_000,
                window: 16
            }
        );
        let large = Params::auto(250_000_000, 2_000);
        assert_eq!(large.grid, 200_000);
        assert_eq!(
            large.tiers.iter().map(|t| t.window).collect::<Vec<_>>(),
            [250, 500, 1000]
        );
        assert_eq!(large.tiers[1].max_separation, 200_000_000);
    }

    #[test]
    fn invalid_parameters_are_rejected() {
        let genome = || synthesize(5_000, 1, 1).0;
        let bad = |params| Engine::new(genome(), params).is_err();
        assert!(bad(Params {
            grid: 0,
            ..Params::default()
        }));
        assert!(bad(Params {
            tiers: vec![],
            ..Params::default()
        }));
        assert!(bad(Params {
            tiers: Params::parse_tiers("5k:10,1k:20").unwrap(),
            ..Params::default()
        }));
        assert!(bad(Params {
            grid: 10_000,
            ..Params::default()
        }));
        assert!(Params::parse_tiers("10k").is_err());
    }
}
