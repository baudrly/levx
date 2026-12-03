//! Recurrence scan: for every grid point, at which downstream shifts does its
//! window occur again? Shifts are resolved to the base pair, far below the grid
//! spacing, which exposes what the grid matrix blurs: tandem arrays with long
//! units (megasatellites), their exact period and copy number, direct repeat
//! pairs, and the shifts at which the genome as a whole recurs.

use crate::engine::Engine;
use crate::myers::{build_peq, scan};
use std::ops::Range;

/// Display byte of a shift bin no column of the sequence falls into.
pub const OUT_OF_RANGE: u8 = 0;
/// Recurrences kept per locus; later ones still count in the map.
const MOST_HITS: usize = 512;
/// Stretch without a recurrence tolerated inside a repeat, in bp, besides one
/// period: an element inserted into an array silences the loci it covers.
const LONGEST_GAP: usize = 5_000;
/// Harmonics of a period accepted as the same repeat.
const HARMONICS: u32 = 4;

#[derive(Clone, Debug, PartialEq)]
pub struct Settings {
    /// Longest shift examined, in bp.
    pub max_shift: usize,
    /// Smallest identity of a recurrence, in (0, 1].
    pub min_identity: f32,
    /// Shift bins of the map, logarithmically spaced.
    pub bins: usize,
}

impl Default for Settings {
    fn default() -> Self {
        Self {
            max_shift: 200_000,
            min_identity: 0.7,
            bins: 320,
        }
    }
}

/// The window of grid point `locus` occurs again `shift` bp downstream.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Hit {
    pub locus: u32,
    pub shift: u32,
    pub distance: u16,
}

/// A run of consecutive loci that recur at one common shift.
#[derive(Clone, Debug, PartialEq)]
pub struct Repeat {
    pub chrom: usize,
    /// Extent in bp, half-open: the whole array, or the first copy of a pair.
    pub start: usize,
    pub end: usize,
    /// Median shift between a locus and its next copy, in bp.
    pub period: u32,
    /// Units in the array for tandem repeats; 2 for a separated pair.
    pub copies: f32,
    /// Mean identity between a window and its next copy.
    pub identity: f32,
    pub loci: u32,
    /// Whether copies are adjacent (an array) or separated by other sequence.
    pub tandem: bool,
}

/// Map rows and recurrences of a range of loci.
pub struct Batch {
    map: Vec<u8>,
    hits: Vec<Hit>,
}

pub struct Recurrence {
    pub window: usize,
    /// Shift bounds of the bins, in bp: bin `b` covers `edges[b]..edges[b + 1]`.
    pub edges: Vec<u32>,
    /// One row of `edges.len() - 1` bytes per grid point: [`OUT_OF_RANGE`], or
    /// 1–255 for the best identity found in that shift bin.
    pub map: Vec<u8>,
    pub hits: Vec<Hit>,
    /// Fraction of loci with a recurrence in each bin.
    pub spectrum: Vec<f32>,
    /// Tandem arrays, then pairs; each by decreasing number of loci.
    pub repeats: Vec<Repeat>,
}

/// Precomputed geometry of a scan.
pub struct Plan {
    window: usize,
    /// Shifts below this overlap the window too much to be told from it.
    min_shift: usize,
    threshold: i32,
    /// Rise that separates two recurrences: a recurrence is a local minimum of
    /// the distance profile standing out by at least this much.
    rise: i32,
    edges: Vec<u32>,
    /// Bin of every text column, `u16::MAX` before the first full-length match.
    bin_of_column: Vec<u16>,
}

impl Plan {
    /// Scans with the window of the engine's last tier.
    pub fn new(engine: &Engine, settings: &Settings) -> Result<Self, String> {
        let window = engine.class_window(usize::MAX);
        let min_shift = (window / 2).max(1);
        if !(settings.min_identity > 0.0 && settings.min_identity <= 1.0) {
            return Err("minimum identity must be in (0, 1]".into());
        }
        if settings.max_shift <= min_shift
            || settings.bins < 2
            || settings.bins >= u16::MAX as usize
        {
            return Err(format!(
                "the longest shift must exceed {min_shift} bp (half a window)"
            ));
        }
        // Logarithmic bin edges, kept distinct where they would fall under 1 bp apart.
        let ratio = (settings.max_shift + 1) as f64 / min_shift as f64;
        let mut edges = vec![min_shift as u32];
        for k in 1..=settings.bins {
            let edge =
                (min_shift as f64 * ratio.powf(k as f64 / settings.bins as f64)).round() as u32;
            if edge > edges[edges.len() - 1] {
                edges.push(edge);
            }
        }
        // Text column `t` ends a full-length match at shift `min_shift + t + 1 - window`.
        let mut bin = 0;
        let bin_of_column = (0..settings.max_shift + window - min_shift)
            .map(|t| {
                let shift = (min_shift + t + 1).saturating_sub(window) as u32;
                if shift < edges[0] {
                    return u16::MAX;
                }
                while shift >= edges[bin + 1] {
                    bin += 1;
                }
                bin as u16
            })
            .collect();
        let threshold = ((1.0 - settings.min_identity) * window as f32) as i32;
        Ok(Self {
            window,
            min_shift,
            threshold,
            rise: (window as i32 / 25).max(4),
            edges,
            bin_of_column,
        })
    }

    pub fn bins(&self) -> usize {
        self.edges.len() - 1
    }

    /// Scans grid points `loci`; ranges are independent of each other.
    pub fn batch(&self, engine: &Engine, loci: Range<usize>) -> Batch {
        #[cfg(target_arch = "x86_64")]
        if is_x86_feature_detected!("avx2") {
            // SAFETY: AVX2 support was just verified at run time.
            return unsafe { self.batch_avx2(engine, loci) };
        }
        self.batch_generic(engine, loci)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    unsafe fn batch_avx2(&self, engine: &Engine, loci: Range<usize>) -> Batch {
        self.batch_generic(engine, loci)
    }

    #[inline(always)]
    fn batch_generic(&self, engine: &Engine, loci: Range<usize>) -> Batch {
        let (window, bins) = (self.window, self.bins());
        let mut map = Vec::with_capacity(loci.len() * bins);
        let mut hits = Vec::new();
        let mut peq = Vec::new();
        let mut state = Vec::new();
        let mut best = vec![i32::MAX; bins];
        for locus in loci {
            let (chrom, pos) = engine.locate(locus);
            let codes = &engine.genome().seqs[chrom].codes;
            build_peq(&codes[pos..pos + window], &mut peq);
            state.resize(peq.len(), ([0], [0]));
            best.fill(i32::MAX);
            let from = (pos + self.min_shift).min(codes.len());
            let text = &codes[from..(from + self.bin_of_column.len()).min(codes.len())];
            let first_hit = hits.len();
            // Follow the distance profile down into each valley and up out of it;
            // a valley whose floor is under the threshold is a recurrence.
            let mut floor: Option<(i32, usize)> = None;
            let mut ceiling = i32::MAX;
            let mut close = |floor: &mut Option<(i32, usize)>| {
                let valley = floor
                    .take()
                    .filter(|&(distance, _)| distance <= self.threshold);
                if let Some((distance, t)) = valley.filter(|_| hits.len() - first_hit < MOST_HITS) {
                    let shift = (self.min_shift + t + 1 - window) as u32;
                    hits.push(Hit {
                        locus: locus as u32,
                        shift,
                        distance: distance as u16,
                    });
                }
            };
            scan(&peq, window, text, &mut state, |t, score| {
                let bin = self.bin_of_column[t];
                if bin == u16::MAX {
                    return;
                }
                best[bin as usize] = best[bin as usize].min(score);
                match floor {
                    Some((lowest, _)) if score >= lowest + self.rise => {
                        close(&mut floor);
                        ceiling = score;
                    }
                    Some((lowest, _)) if score >= lowest => {}
                    None if score > ceiling - self.rise => ceiling = ceiling.max(score),
                    _ => floor = Some((score, t)),
                }
            });
            close(&mut floor);
            map.extend(best.iter().map(|&score| match score {
                i32::MAX => OUT_OF_RANGE,
                score => {
                    1 + ((1.0 - score as f32 / window as f32).clamp(0.0, 1.0) * 254.0).round() as u8
                }
            }));
        }
        Batch { map, hits }
    }

    /// Assembles batches, in order, and calls repeats.
    pub fn finish(&self, engine: &Engine, batches: impl IntoIterator<Item = Batch>) -> Recurrence {
        let (n, bins) = (engine.n(), self.bins());
        let mut map = Vec::with_capacity(n * bins);
        let mut hits = Vec::new();
        for batch in batches {
            map.extend(batch.map);
            hits.extend(batch.hits);
        }
        let mut spectrum = vec![0f32; bins];
        for hit in &hits {
            let bin = self.edges.partition_point(|&edge| edge <= hit.shift) - 1;
            spectrum[bin.min(bins - 1)] += 1.0 / n as f32;
        }
        let repeats = self.repeats(engine, &hits);
        Recurrence {
            window: self.window,
            edges: self.edges.clone(),
            map,
            hits,
            spectrum,
            repeats,
        }
    }

    /// Shift and distance of each locus's nearest copy. That is its first
    /// recurrence, unless the unit is shorter than half a window: the first
    /// recurrence is then a multiple of the unit, which is the typical spacing
    /// of the recurrences instead. A locus whose profile never rises, as inside
    /// a microsatellite, has no resolvable period.
    fn nearest_copies(&self, n: usize, hits: &[Hit]) -> Vec<Option<(u32, u16)>> {
        let mut nearest = vec![None; n];
        let mut spacings = Vec::new();
        for of_locus in hits.chunk_by(|a, b| a.locus == b.locus) {
            let first = of_locus[0];
            spacings.clear();
            spacings.extend(
                of_locus
                    .windows(2)
                    .map(|pair| pair[1].shift - pair[0].shift),
            );
            let period = if spacings.is_empty() {
                if first.shift as usize <= self.min_shift {
                    continue;
                }
                first.shift
            } else {
                let middle = spacings.len() / 2;
                let typical = *spacings.select_nth_unstable(middle).1;
                let cut_off =
                    typical < first.shift && ((first.shift - typical) as usize) < self.min_shift;
                if cut_off {
                    typical
                } else {
                    first.shift
                }
            };
            nearest[first.locus as usize] = Some((period, first.distance));
        }
        nearest
    }

    fn repeats(&self, engine: &Engine, hits: &[Hit]) -> Vec<Repeat> {
        struct Run {
            first: usize,
            last: usize,
            reference: u32,
            periods: Vec<u32>,
            distance: u64,
        }
        let grid = engine.params().grid;
        let nearest = self.nearest_copies(engine.n(), hits);
        let mut repeats = Vec::new();
        for (chrom, range) in engine.ranges().iter().enumerate() {
            let length = engine.genome().seqs[chrom].codes.len();
            // Runs still within reach; a locus joins the first one it agrees with, so
            // a stray locus cannot split an array, and it opens its own run otherwise.
            let mut open: Vec<Run> = Vec::new();
            let mut close = |mut run: Run| {
                if run.periods.len() < 2 {
                    return;
                }
                let middle = run.periods.len() / 2;
                let period = *run.periods.select_nth_unstable(middle).1;
                let start = (run.first - range.start) * grid;
                // In an array the recurring loci fill the unit; in a pair they are a small part of the shift.
                let tandem = 2 * run.periods.len() * grid >= period as usize;
                let beyond = if tandem { period as usize } else { 0 };
                let end = ((run.last - range.start) * grid + self.window + beyond).min(length);
                repeats.push(Repeat {
                    chrom,
                    start,
                    end,
                    period,
                    copies: if tandem {
                        (end - start) as f32 / period as f32
                    } else {
                        2.0
                    },
                    identity: 1.0 - run.distance as f32 / (run.periods.len() * self.window) as f32,
                    loci: run.periods.len() as u32,
                    tandem,
                });
            };
            let reach = |run: &Run| 1 + (LONGEST_GAP + run.reference as usize) / grid;
            for i in range.clone() {
                let Some((shift, distance)) = nearest[i] else {
                    continue;
                };
                let (expired, active) = std::mem::take(&mut open)
                    .into_iter()
                    .partition(|run| i - run.last > reach(run));
                open = active;
                expired.into_iter().for_each(&mut close);
                // Where a copy has diverged, a locus first recurs at a multiple of the
                // period: `Ok(k)` if this locus sits at `k` periods, `Err(k)` if the
                // run so far was measured at `k` periods and this locus shows the unit.
                let near = |shift: u32, base: u32| {
                    let multiple =
                        ((shift as f32 / base as f32).round() as u32).clamp(1, HARMONICS);
                    (shift.abs_diff(multiple * base) <= (shift / 25).max(3)).then_some(multiple)
                };
                let joined = open.iter_mut().find_map(|run| {
                    let harmonic = near(shift, run.reference)
                        .map(Ok)
                        .or_else(|| near(run.reference, shift).map(Err))?;
                    Some((run, harmonic))
                });
                match joined {
                    Some((run, harmonic)) => {
                        if let Err(multiple) = harmonic {
                            run.periods
                                .iter_mut()
                                .for_each(|period| *period /= multiple);
                            run.reference = shift;
                        }
                        run.last = i;
                        run.periods.push(shift / harmonic.unwrap_or(1));
                        run.distance += distance as u64;
                    }
                    None => open.push(Run {
                        first: i,
                        last: i,
                        reference: shift,
                        periods: vec![shift],
                        distance: distance as u64,
                    }),
                }
            }
            open.into_iter().for_each(&mut close);
        }
        repeats.sort_by_key(|r| (std::cmp::Reverse((r.tandem, r.loci)), r.chrom, r.start));
        repeats
    }
}

/// Scans every grid point on the calling thread.
pub fn recurrence(engine: &Engine, settings: &Settings) -> Result<Recurrence, String> {
    let plan = Plan::new(engine, settings)?;
    Ok(plan.finish(engine, [plan.batch(engine, 0..engine.n())]))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::Params;
    use crate::seq::{Genome, Sequence};
    use crate::synth::Rng;

    fn random(rng: &mut Rng, len: usize) -> Vec<u8> {
        (0..len).map(|_| rng.below(4) as u8).collect()
    }

    /// 60 kb of random sequence with a 9-copy array of a 1 237 bp unit at 20 kb
    /// (2 % divergence per copy) and a 3 kb segment at 5 kb copied to 45 kb.
    fn genome() -> Genome {
        let mut rng = Rng::new(21);
        let mut codes = random(&mut rng, 60_000);
        let unit = random(&mut rng, 1_237);
        for copy in 0..9 {
            for (k, &base) in unit.iter().enumerate() {
                codes[20_000 + copy * 1_237 + k] = if rng.below(50) == 0 {
                    rng.below(4) as u8
                } else {
                    base
                };
            }
        }
        let segment = codes[5_000..8_000].to_vec();
        codes[45_000..48_000].copy_from_slice(&segment);
        Genome {
            seqs: vec![Sequence {
                name: "chr".into(),
                codes,
            }],
        }
    }

    fn scan_genome(grid: usize) -> (Engine, Recurrence) {
        let tiers = Params::parse_tiers("inf:200").unwrap();
        let engine = Engine::new(
            genome(),
            Params {
                grid,
                tiers,
                ..Params::default()
            },
        )
        .unwrap();
        let settings = Settings {
            max_shift: 50_000,
            ..Settings::default()
        };
        let recurrence = recurrence(&engine, &settings).unwrap();
        (engine, recurrence)
    }

    #[test]
    fn period_is_exact_far_below_the_grid_spacing() {
        for grid in [500, 1_000] {
            let (_, recurrence) = scan_genome(grid);
            let array = recurrence
                .repeats
                .iter()
                .find(|r| r.tandem)
                .expect("the array is called");
            assert_eq!(array.period, 1_237, "grid {grid}");
            assert!(
                array.start.abs_diff(20_000) <= grid
                    && array.end.abs_diff(20_000 + 9 * 1_237) <= grid,
                "{array:?}"
            );
            assert!(
                (array.copies - 9.0).abs() < 1.0 && array.identity > 0.93,
                "{array:?}"
            );
            let pair = recurrence
                .repeats
                .iter()
                .find(|r| !r.tandem)
                .expect("the copied segment is called");
            assert_eq!((pair.period, pair.copies), (40_000, 2.0));
            assert!(
                pair.start.abs_diff(5_000) <= grid && pair.identity > 0.99,
                "{pair:?}"
            );
            assert_eq!(recurrence.repeats.len(), 2, "{:?}", recurrence.repeats);
        }
    }

    #[test]
    fn map_and_spectrum_show_the_period_and_its_multiples() {
        let (engine, recurrence) = scan_genome(500);
        let bins = recurrence.edges.len() - 1;
        assert_eq!(recurrence.map.len(), engine.n() * bins);
        assert!(recurrence.edges.windows(2).all(|pair| pair[0] < pair[1]));
        assert_eq!((recurrence.edges[0], recurrence.edges[bins]), (100, 50_001));
        let bin_of = |shift: u32| recurrence.edges.partition_point(|&edge| edge <= shift) - 1;
        let inside = &recurrence.map[42 * bins..43 * bins];
        for multiple in 1..=4 {
            assert!(
                inside[bin_of(multiple * 1_237)] > 240,
                "multiple {multiple} at locus 42"
            );
            assert!(recurrence.spectrum[bin_of(multiple * 1_237)] > 0.02);
        }
        assert!(inside[bin_of(1_850)] < 170 && recurrence.spectrum[bin_of(1_850)] == 0.0);
        // Shifts running past the end of the sequence are marked as such.
        let last = &recurrence.map[(engine.n() - 1) * bins..];
        assert_eq!(last[bins - 1], OUT_OF_RANGE);
        assert!(recurrence
            .hits
            .iter()
            .all(|hit| hit.shift >= 100 && hit.distance <= 60));
    }

    #[test]
    fn synthetic_megasatellite_is_recovered() {
        use crate::synth::{synthesize, MEGASATELLITE_COPIES};
        let (genome, features) = synthesize(400_000, 1, 8);
        let planted = features
            .iter()
            .find(|f| f.kind == "megasatellite")
            .unwrap()
            .span
            .clone();
        let engine = Engine::new(genome, Params::auto(400_000, 800)).unwrap();
        let recurrence = recurrence(&engine, &Settings::default()).unwrap();
        let unit = planted.len() / MEGASATELLITE_COPIES;
        let called = recurrence
            .repeats
            .iter()
            .find(|r| {
                r.tandem
                    && r.start < planted.end
                    && r.end > planted.start
                    && r.period.abs_diff(unit as u32) <= 60
            })
            .unwrap_or_else(|| {
                panic!("no array with a {unit} bp unit in {:?}", recurrence.repeats)
            });
        assert!(
            (called.copies - MEGASATELLITE_COPIES as f32).abs() <= 1.5,
            "{called:?}"
        );
        // The satellite's 160 bp unit is shorter than half the 500 bp window and
        // still resolved, from the spacing of its recurrences.
        let satellite = features
            .iter()
            .find(|f| f.kind == "satellite")
            .unwrap()
            .span
            .clone();
        let inside = |r: &&Repeat| r.tandem && r.start < satellite.end && r.end > satellite.start;
        let fine = recurrence
            .repeats
            .iter()
            .filter(inside)
            .max_by_key(|r| r.loci);
        assert!(
            fine.is_some_and(|r| r.period.abs_diff(160) <= 3 && r.copies > 100.0),
            "{fine:?}"
        );
    }

    #[test]
    fn settings_are_validated() {
        let (engine, _) = scan_genome(1_000);
        let rejected = |settings: Settings| Plan::new(&engine, &settings).is_err();
        assert!(rejected(Settings {
            max_shift: 100,
            ..Settings::default()
        }));
        assert!(rejected(Settings {
            min_identity: 0.0,
            ..Settings::default()
        }));
        assert!(rejected(Settings {
            bins: 1,
            ..Settings::default()
        }));
    }
}
