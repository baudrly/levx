//! Summaries of a distance matrix: background levels, display scaling,
//! distance-decay curves, per-locus tracks and the strongest repeats.

use crate::engine::{Engine, MatrixView, Segment, MISSING};
use std::collections::HashMap;

/// Corrected similarity at or above which two loci may count as repeats of each other.
pub const REPEAT_SIMILARITY: f32 = 0.5;
/// Significance a repeat must also reach; short windows only pass when identical.
pub const REPEAT_SIGNIFICANCE: f32 = 2.6;
/// Display bytes map corrected similarity from `[-DISPLAY_FLOOR, 1]`; byte 0 is "missing".
pub const DISPLAY_FLOOR: f32 = 0.25;

/// Median distance of every class (tiers, then inter-chromosomal): the distance
/// expected between unrelated windows of that length in this genome.
pub struct Background {
    pub medians: Vec<f32>,
}

impl Background {
    pub fn new(engine: &Engine, matrix: MatrixView) -> Self {
        let mut histograms: Vec<Vec<u64>> = (0..engine.classes())
            .map(|class| vec![0; engine.class_window(class) + 1])
            .collect();
        for i in 0..matrix.n {
            for Segment { class, js, .. } in engine.segments(i) {
                for &d in &matrix.data[i * matrix.n..][js] {
                    histograms[class][d as usize] += 1;
                }
            }
        }
        let medians = histograms
            .iter()
            .map(|histogram| {
                let half = histogram.iter().sum::<u64>().div_ceil(2);
                let mut seen = 0;
                let median = histogram.iter().position(|&count| {
                    seen += count;
                    seen >= half
                });
                median.unwrap_or(0).max(1) as f32
            })
            .collect();
        Self { medians }
    }

    /// Similarity above background: 0 for unrelated windows, 1 for identical ones.
    #[inline(always)]
    pub fn corrected(&self, class: usize, d: u16) -> f32 {
        1.0 - d as f32 / self.medians[class]
    }

    /// Drop below the background distance in units of its square root, which
    /// tracks the spread of distances between unrelated windows of that length.
    #[inline(always)]
    pub fn significance(&self, class: usize, d: u16) -> f32 {
        self.corrected(class, d) * self.medians[class].sqrt()
    }

    /// Significance of a pair that qualifies as a repeat.
    #[inline(always)]
    pub fn repeat(&self, class: usize, d: u16) -> Option<f32> {
        let significance = self.significance(class, d);
        (self.corrected(class, d) >= REPEAT_SIMILARITY && significance >= REPEAT_SIGNIFICANCE)
            .then_some(significance)
    }
}

/// Raw identity `1 - d / window`.
#[inline(always)]
pub fn identity(d: u16, window: usize) -> f32 {
    1.0 - d as f32 / window as f32
}

/// Visits every computed pair as `(i, j, class, window, forward, reverse)`;
/// `reverse` is `None` unless both strands were compared.
fn for_each_pair(
    engine: &Engine,
    matrix: MatrixView,
    mut f: impl FnMut(usize, usize, usize, usize, u16, Option<u16>),
) {
    let both = engine.params().both_strands;
    for i in 0..matrix.n {
        for Segment {
            class, window, js, ..
        } in engine.segments(i)
        {
            for j in js {
                f(
                    i,
                    j,
                    class,
                    window,
                    matrix.at(i, j),
                    both.then(|| matrix.at(j, i)),
                );
            }
        }
    }
}

/// Quantises the matrix to one byte per cell for display (0 = missing, 1–255 = low to high
/// similarity), either background-corrected or as raw identity.
pub fn display_bytes(
    engine: &Engine,
    matrix: MatrixView,
    background: &Background,
    corrected: bool,
) -> Vec<u8> {
    let n = matrix.n;
    let both = engine.params().both_strands;
    let quantise = |class: usize, window: usize, d: u16| {
        let value = if corrected {
            (background.corrected(class, d) + DISPLAY_FLOOR) / (1.0 + DISPLAY_FLOOR)
        } else {
            identity(d, window)
        };
        1 + (value.clamp(0.0, 1.0) * 254.0).round() as u8
    };
    let mut bytes = vec![0u8; n * n];
    for i in 0..n {
        bytes[i * n + i] = if both {
            quantise(0, engine.class_window(0), matrix.at(i, i))
        } else {
            u8::MAX
        };
    }
    for_each_pair(engine, matrix, |i, j, class, window, forward, reverse| {
        bytes[i * n + j] = quantise(class, window, forward);
        bytes[j * n + i] = quantise(class, window, reverse.unwrap_or(forward));
    });
    bytes
}

/// Mean identity as a function of separation, in logarithmic bins. Returns flat
/// `[separation_bp, forward_identity, reverse_identity]` triples (reverse is NaN
/// unless both strands were compared); only pairs on the same sequence count.
pub fn decay(engine: &Engine, matrix: MatrixView) -> Vec<f32> {
    let bin = |separation: usize| (2.0 * (separation as f32).log2()) as usize;
    let mut sums = vec![[0f64; 4]; bin(matrix.n.max(2)) + 1];
    let trans = engine.classes() - 1;
    for_each_pair(engine, matrix, |i, j, class, window, forward, reverse| {
        if class != trans {
            let sum = &mut sums[bin(j - i)];
            sum[0] += 1.0;
            sum[1] += (j - i) as f64;
            sum[2] += identity(forward, window) as f64;
            sum[3] += reverse.map_or(f64::NAN, |d| identity(d, window) as f64);
        }
    });
    let grid = engine.params().grid as f64;
    sums.iter()
        .filter(|sum| sum[0] > 0.0)
        .flat_map(|&[count, separation, forward, reverse]| {
            [separation * grid / count, forward / count, reverse / count].map(|v| v as f32)
        })
        .collect()
}

/// Per-locus tracks, concatenated: GC fraction of the grid cell (NaN when it is
/// all unknown bases), then the fraction of other loci that repeat it.
pub fn tracks(engine: &Engine, matrix: MatrixView, background: &Background) -> Vec<f32> {
    let n = matrix.n;
    let grid = engine.params().grid;
    let mut out = Vec::with_capacity(2 * n);
    out.extend((0..n).map(|i| {
        let (chrom, pos) = engine.locate(i);
        let codes = &engine.genome().seqs[chrom].codes;
        let cell = &codes[pos..(pos + grid).min(codes.len())];
        let (mut gc, mut known) = (0u32, 0u32);
        for &code in cell {
            gc += u32::from(code == 1 || code == 2);
            known += u32::from(code < 4);
        }
        gc as f32 / known as f32
    }));
    let mut partners = vec![0u32; n];
    for_each_pair(engine, matrix, |i, j, class, _, forward, reverse| {
        let best = forward.min(reverse.unwrap_or(MISSING));
        if background.repeat(class, best).is_some() {
            partners[i] += 1;
            partners[j] += 1;
        }
    });
    out.extend(partners.iter().map(|&p| p as f32 / (n - 1) as f32));
    out
}

/// A connected patch of repeat cells on one strand: a duplication shows up as
/// a diagonal run, a satellite array as a filled square.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Block {
    /// Inclusive bounding box, rows then columns.
    pub rows: (u32, u32),
    pub cols: (u32, u32),
    pub cells: u32,
    pub reverse: bool,
    /// Summed significance of the cells; blocks are ranked by it.
    pub weight: f32,
    /// Most significant cell: position, distance, window and corrected similarity.
    pub peak: (u32, u32),
    pub distance: u16,
    pub window: u16,
    pub similarity: f32,
}

/// The `count` heaviest repeat blocks, heaviest first.
pub fn repeat_blocks(
    engine: &Engine,
    matrix: MatrixView,
    background: &Background,
    count: usize,
) -> Vec<Block> {
    const MOST_CELLS: usize = 1 << 22;
    struct Cell {
        at: (u32, u32, bool),
        significance: f32,
        class: usize,
        distance: u16,
        window: u16,
    }
    let mut cells: Vec<Cell> = Vec::new();
    let strongest = |cells: &mut Vec<Cell>| {
        if cells.len() > MOST_CELLS {
            cells.select_nth_unstable_by(MOST_CELLS, |a, b| {
                b.significance.total_cmp(&a.significance)
            });
            cells.truncate(MOST_CELLS);
        }
    };
    for_each_pair(engine, matrix, |i, j, class, window, forward, reverse| {
        for (distance, reverse) in [(Some(forward), false), (reverse, true)] {
            if let Some((distance, significance)) =
                distance.and_then(|d| Some((d, background.repeat(class, d)?)))
            {
                cells.push(Cell {
                    at: (i as u32, j as u32, reverse),
                    significance,
                    class,
                    distance,
                    window: window as u16,
                });
            }
        }
        if cells.len() > 2 * MOST_CELLS {
            strongest(&mut cells);
        }
    });
    strongest(&mut cells);

    // Union cells that touch, diagonally included.
    let index: HashMap<(u32, u32, bool), u32> = cells
        .iter()
        .enumerate()
        .map(|(k, c)| (c.at, k as u32))
        .collect();
    let mut parent: Vec<u32> = (0..cells.len() as u32).collect();
    fn root(parent: &mut [u32], mut k: u32) -> u32 {
        while parent[k as usize] != k {
            parent[k as usize] = parent[parent[k as usize] as usize];
            k = parent[k as usize];
        }
        k
    }
    for (k, cell) in cells.iter().enumerate() {
        let (i, j, reverse) = cell.at;
        let neighbours = [
            (i.wrapping_sub(1), j.wrapping_sub(1)),
            (i.wrapping_sub(1), j),
            (i.wrapping_sub(1), j + 1),
            (i, j.wrapping_sub(1)),
        ];
        for other in neighbours
            .iter()
            .filter_map(|&(i, j)| index.get(&(i, j, reverse)))
        {
            let (a, b) = (root(&mut parent, k as u32), root(&mut parent, *other));
            parent[a.max(b) as usize] = a.min(b);
        }
    }
    let mut blocks: HashMap<u32, (Block, f32)> = HashMap::new();
    for (k, cell) in cells.iter().enumerate() {
        let (i, j, reverse) = cell.at;
        let (block, peak) = blocks.entry(root(&mut parent, k as u32)).or_insert((
            Block {
                rows: (i, i),
                cols: (j, j),
                cells: 0,
                reverse,
                weight: 0.0,
                peak: (i, j),
                distance: 0,
                window: 0,
                similarity: 0.0,
            },
            f32::NEG_INFINITY,
        ));
        block.rows = (block.rows.0.min(i), block.rows.1.max(i));
        block.cols = (block.cols.0.min(j), block.cols.1.max(j));
        block.cells += 1;
        block.weight += cell.significance;
        if cell.significance > *peak {
            *peak = cell.significance;
            block.peak = (i, j);
            block.distance = cell.distance;
            block.window = cell.window;
            block.similarity = background.corrected(cell.class, cell.distance);
        }
    }
    let mut blocks: Vec<Block> = blocks.into_values().map(|(block, _)| block).collect();
    blocks.sort_unstable_by(|a, b| {
        b.weight
            .total_cmp(&a.weight)
            .then(a.peak.cmp(&b.peak))
            .then(a.reverse.cmp(&b.reverse))
    });
    blocks.truncate(count);
    blocks
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::{Matrix, Params};
    use crate::synth::synthesize;

    fn setup(both_strands: bool) -> (Engine, Matrix) {
        let (genome, _) = synthesize(120_000, 2, 9);
        let tiers = Params::parse_tiers("4k:10,20k:50,inf:200").unwrap();
        let params = Params {
            grid: 200,
            tiers,
            both_strands,
            trans: true,
            local: true,
        };
        let engine = Engine::new(genome, params).unwrap();
        let matrix = Matrix::compute(&engine);
        (engine, matrix)
    }

    #[test]
    fn background_sits_near_random_expectation() {
        let (engine, matrix) = setup(false);
        let background = Background::new(&engine, matrix.view());
        assert_eq!(background.medians.len(), engine.classes());
        for (class, &median) in background.medians.iter().enumerate() {
            let relative = median / engine.class_window(class) as f32;
            assert!((0.2..0.6).contains(&relative), "class {class}: {relative}");
        }
        assert_eq!(background.corrected(0, 0), 1.0);
    }

    #[test]
    fn planted_duplications_are_among_the_heaviest_blocks() {
        let (engine, matrix) = setup(true);
        let view = matrix.view();
        let background = Background::new(&engine, view);
        let blocks = repeat_blocks(&engine, view, &background, 12);
        assert!(blocks.windows(2).all(|w| w[0].weight >= w[1].weight));
        let n0 = engine.ranges()[0].len() as f32;
        let covers = |b: &Block, row: f32, col: f32| {
            let inside = |(lo, hi): (u32, u32), at: f32| {
                (lo as f32 - 3.0..=hi as f32 + 3.0).contains(&(at * n0))
            };
            inside(b.rows, row) && inside(b.cols, col)
        };
        let direct = blocks
            .iter()
            .find(|b| !b.reverse && covers(b, 0.13, 0.73))
            .expect("direct duplication");
        assert!(
            direct.cells >= 10 && direct.rows.1 - direct.rows.0 >= 10,
            "{direct:?}"
        );
        assert!(
            blocks.iter().any(|b| b.reverse && covers(b, 0.24, 0.86)),
            "inverted duplication"
        );
        assert!(
            blocks
                .iter()
                .any(|b| b.cols.0 as usize >= engine.ranges()[1].start),
            "inter-chromosomal block"
        );
        assert!(blocks
            .iter()
            .all(|b| b.similarity >= REPEAT_SIMILARITY && b.window > 0));
    }

    #[test]
    fn display_tracks_and_decay_have_expected_shapes() {
        let (engine, matrix) = setup(true);
        let view = matrix.view();
        let n = view.n;
        let background = Background::new(&engine, view);
        for corrected in [false, true] {
            let bytes = display_bytes(&engine, view, &background, corrected);
            assert_eq!(bytes.len(), n * n);
            assert!(
                bytes.iter().all(|&b| b > 0),
                "nothing is missing with trans pairs"
            );
        }
        let tracks = tracks(&engine, view, &background);
        assert_eq!(tracks.len(), 2 * n);
        assert!(tracks[..n]
            .iter()
            .filter(|gc| !gc.is_nan())
            .all(|gc| (0.0..=1.0).contains(gc)));
        let satellite = (0.46 * engine.ranges()[0].len() as f32) as usize;
        assert!(
            tracks[n + satellite] > 10.0 * tracks[n + 3].max(1e-4),
            "satellite loci have many partners"
        );
        let decay = decay(&engine, view);
        assert_eq!(decay.len() % 3, 0);
        assert!(decay
            .chunks(3)
            .all(|bin| bin[0] > 0.0 && (0.0..=1.0).contains(&bin[1]) && bin[2].is_finite()));
        assert!(decay.chunks(3).map(|bin| bin[0]).is_sorted());
    }
}
