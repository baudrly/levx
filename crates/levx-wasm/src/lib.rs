//! Browser bindings: every web worker owns a `Session`; workers compute rows,
//! and one of them analyses the assembled matrix.

use levx_core::export::{for_each_pair_in_matrix, write_npy, Compression, PairWriter};
use levx_core::period::{self, Recurrence, Settings};
use levx_core::stats::{self, Background};
use levx_core::synth::{synthesize, to_fasta};
use levx_core::{colormap, fold, Engine, Genome, MatrixView, Params, Scratch, Tier};
use std::fmt::Display;
use wasm_bindgen::prelude::*;

fn js_error(error: impl Display) -> JsError {
    JsError::new(&error.to_string())
}

/// Suggested `[grid, separation, window, separation, window, …]` for a genome of
/// `total_len` bp and about `target_points` grid points; the last separation is infinite.
#[wasm_bindgen]
pub fn suggest(total_len: f64, target_points: u32) -> Vec<f64> {
    let params = Params::auto(total_len as u64, target_points as usize);
    let tiers = params.tiers.iter().flat_map(|t| {
        let separation = if t.max_separation == u64::MAX {
            f64::INFINITY
        } else {
            t.max_separation as f64
        };
        [separation, t.window as f64]
    });
    std::iter::once(params.grid as f64).chain(tiers).collect()
}

#[wasm_bindgen]
pub fn colormaps() -> Vec<String> {
    colormap::COLORMAPS
        .iter()
        .map(|(name, _)| name.to_string())
        .collect()
}

/// 256 RGB triples of the named colour map.
#[wasm_bindgen]
pub fn colormap(name: &str) -> Result<Vec<u8>, JsError> {
    colormap::lut(name)
        .map(|lut| lut.concat())
        .ok_or_else(|| js_error(format!("unknown colour map '{name}'")))
}

enum Stage {
    Loaded(Genome),
    Configured(Engine),
}

#[wasm_bindgen]
pub struct Session {
    stage: Stage,
    /// Planted features of a synthetic genome, as a JSON array.
    features: String,
    matrix: Vec<u16>,
    background: Option<Background>,
    recurrence: Option<Recurrence>,
}

impl Session {
    fn loaded(genome: Genome, features: String) -> Result<Session, JsError> {
        if genome.seqs.is_empty() {
            return Err(js_error(
                "no sequence found: expected FASTA or plain nucleotide text",
            ));
        }
        Ok(Session {
            stage: Stage::Loaded(genome),
            features,
            matrix: Vec::new(),
            background: None,
            recurrence: None,
        })
    }

    fn genome(&self) -> &Genome {
        match &self.stage {
            Stage::Loaded(genome) => genome,
            Stage::Configured(engine) => engine.genome(),
        }
    }

    fn engine(&self) -> Result<&Engine, JsError> {
        match &self.stage {
            Stage::Configured(engine) => Ok(engine),
            Stage::Loaded(_) => Err(js_error("session is not configured")),
        }
    }

    fn scanned(&self) -> Result<&Recurrence, JsError> {
        self.recurrence
            .as_ref()
            .ok_or_else(|| js_error("no recurrence scan has run"))
    }

    fn analysed(&self) -> Result<(&Engine, MatrixView<'_>, &Background), JsError> {
        let engine = self.engine()?;
        let background = self
            .background
            .as_ref()
            .ok_or_else(|| js_error("no matrix loaded"))?;
        Ok((
            engine,
            MatrixView {
                n: engine.n(),
                data: &self.matrix,
            },
            background,
        ))
    }
}

#[wasm_bindgen]
impl Session {
    /// Parses plain or gzip-compressed FASTA.
    #[wasm_bindgen(constructor)]
    pub fn new(fasta: &[u8]) -> Result<Session, JsError> {
        Self::loaded(
            Genome::from_bytes(fasta).map_err(js_error)?,
            "[]".to_owned(),
        )
    }

    /// Deterministic synthetic genome with planted repeats.
    pub fn synthetic(length: f64, chromosomes: u32, seed: f64) -> Result<Session, JsError> {
        let (genome, features) = synthesize(length as usize, chromosomes as usize, seed as u64);
        let features: Vec<String> = features
            .iter()
            .map(|f| {
                format!(
                    r#"{{"kind":"{}","chrom":{},"start":{},"end":{}}}"#,
                    f.kind, f.chrom, f.span.start, f.span.end
                )
            })
            .collect();
        Self::loaded(genome, format!("[{}]", features.join(",")))
    }

    pub fn names(&self) -> Vec<String> {
        self.genome().seqs.iter().map(|s| s.name.clone()).collect()
    }

    pub fn lengths(&self) -> Vec<f64> {
        self.genome()
            .seqs
            .iter()
            .map(|s| s.codes.len() as f64)
            .collect()
    }

    pub fn features(&self) -> String {
        self.features.clone()
    }

    pub fn fasta(&self) -> Vec<u8> {
        to_fasta(self.genome())
    }

    /// Sets the grid and tiers (`[separation, window, …]`, as returned by `suggest`).
    pub fn configure(
        &mut self,
        grid: f64,
        tiers: &[f64],
        both_strands: bool,
        trans: bool,
        local: bool,
    ) -> Result<(), JsError> {
        let tiers = tiers
            .chunks_exact(2)
            .map(|t| Tier {
                max_separation: if t[0].is_finite() {
                    t[0] as u64
                } else {
                    u64::MAX
                },
                window: t[1] as usize,
            })
            .collect();
        let params = Params {
            grid: grid as usize,
            tiers,
            both_strands,
            trans,
            local,
        };
        Engine::layout(self.genome(), &params).map_err(js_error)?;
        let placeholder = Stage::Loaded(Genome::default());
        let genome = match std::mem::replace(&mut self.stage, placeholder) {
            Stage::Loaded(genome) => genome,
            Stage::Configured(engine) => engine.into_genome(),
        };
        self.stage = Stage::Configured(Engine::new(genome, params).map_err(js_error)?);
        self.matrix = Vec::new();
        self.background = None;
        self.recurrence = None;
        Ok(())
    }

    /// Number of grid points.
    pub fn n(&self) -> Result<u32, JsError> {
        Ok(self.engine()?.n() as u32)
    }

    /// First grid point of every sequence, then the total.
    pub fn offsets(&self) -> Result<Vec<u32>, JsError> {
        let engine = self.engine()?;
        Ok(engine
            .ranges()
            .iter()
            .map(|r| r.start)
            .chain([engine.n()])
            .map(|i| i as u32)
            .collect())
    }

    /// Rows `from..to`, concatenated: per row `i`, forward distances to columns
    /// `i+1..n`, then (with both strands) reverse-complement distances to `i..n`.
    pub fn rows(&self, from: u32, to: u32) -> Result<Vec<u16>, JsError> {
        let engine = self.engine()?;
        let n = engine.n();
        let both = engine.params().both_strands;
        let width = |i: usize| (n - i - 1, if both { n - i } else { 0 });
        let rows = from as usize..(to as usize).min(n);
        let mut out = vec![0u16; rows.clone().map(|i| width(i).0 + width(i).1).sum()];
        let mut scratch = Scratch::default();
        let mut rest = out.as_mut_slice();
        for i in rows {
            let (forward, tail) = rest.split_at_mut(width(i).0);
            let (reverse, tail) = tail.split_at_mut(width(i).1);
            engine.row(i, &mut scratch, forward, reverse);
            rest = tail;
        }
        Ok(out)
    }

    /// Takes the assembled `n × n` matrix (forward above the diagonal; mirror or
    /// reverse-complement below) for the analyses that follow.
    pub fn load(&mut self, matrix: Vec<u16>) -> Result<(), JsError> {
        let engine = self.engine()?;
        let view = MatrixView::new(engine.n(), &matrix).map_err(js_error)?;
        self.background = Some(Background::new(engine, view));
        self.matrix = matrix;
        Ok(())
    }

    /// Median distance of each tier, then of inter-chromosomal pairs.
    pub fn medians(&self) -> Result<Vec<f32>, JsError> {
        Ok(self.analysed()?.2.medians.clone())
    }

    /// One byte per cell: 0 = not computed, 1–255 = similarity.
    pub fn display(&self, corrected: bool) -> Result<Vec<u8>, JsError> {
        let (engine, matrix, background) = self.analysed()?;
        Ok(stats::display_bytes(engine, matrix, background, corrected))
    }

    /// `[separation_bp, forward_identity, reverse_identity]` triples.
    pub fn decay(&self) -> Result<Vec<f32>, JsError> {
        let (engine, matrix, _) = self.analysed()?;
        Ok(stats::decay(engine, matrix))
    }

    /// GC fraction of every locus, then its repeat density.
    pub fn tracks(&self) -> Result<Vec<f32>, JsError> {
        let (engine, matrix, background) = self.analysed()?;
        Ok(stats::tracks(engine, matrix, background))
    }

    /// Heaviest repeat blocks as `[row0, row1, col0, col1, cells, reverse, peak_row,
    /// peak_col, distance, window, similarity, weight]` records.
    pub fn blocks(&self, count: u32) -> Result<Vec<f32>, JsError> {
        let (engine, matrix, background) = self.analysed()?;
        Ok(
            stats::repeat_blocks(engine, matrix, background, count as usize)
                .iter()
                .flat_map(|b| {
                    let integers = [
                        b.rows.0,
                        b.rows.1,
                        b.cols.0,
                        b.cols.1,
                        b.cells,
                        b.reverse as u32,
                        b.peak.0,
                        b.peak.1,
                    ];
                    integers.map(|v| v as f32).into_iter().chain([
                        b.distance as f32,
                        b.window as f32,
                        b.similarity,
                        b.weight,
                    ])
                })
                .collect(),
        )
    }

    /// 3-D fold coordinates as `[x, y, z]` triples.
    pub fn fold(&self, landmarks: u32) -> Result<Vec<f32>, JsError> {
        let (engine, matrix, background) = self.analysed()?;
        Ok(fold::fold(engine, matrix, background, landmarks as usize))
    }

    /// All pairs as an Arrow IPC file.
    pub fn arrow(&self) -> Result<Vec<u8>, JsError> {
        let (engine, matrix, _) = self.analysed()?;
        let mut writer =
            PairWriter::new(Vec::new(), engine, Compression::None).map_err(js_error)?;
        for i in 0..matrix.n {
            let mut outcome = Ok(());
            for_each_pair_in_matrix(engine, matrix, i, |pair| {
                if outcome.is_ok() {
                    outcome = writer.push(pair);
                }
            });
            outcome.map_err(js_error)?;
        }
        writer.finish().map_err(js_error)
    }

    /// Scans every locus for downstream copies of its window, up to `max_shift` bp
    /// away; returns the window length. The getters below read the result.
    pub fn scan_periods(
        &mut self,
        max_shift: f64,
        min_identity: f32,
        bins: u32,
    ) -> Result<u32, JsError> {
        let settings = Settings {
            max_shift: max_shift as usize,
            min_identity,
            bins: bins as usize,
        };
        let recurrence = period::recurrence(self.engine()?, &settings).map_err(js_error)?;
        let window = recurrence.window as u32;
        self.recurrence = Some(recurrence);
        Ok(window)
    }

    /// One row of bytes per locus: 0 = past the sequence end, 1–255 = best identity per shift bin.
    pub fn period_map(&self) -> Result<Vec<u8>, JsError> {
        Ok(self.scanned()?.map.clone())
    }

    /// Shift bounds of the bins in bp.
    pub fn period_edges(&self) -> Result<Vec<u32>, JsError> {
        Ok(self.scanned()?.edges.clone())
    }

    /// Fraction of loci recurring in each shift bin.
    pub fn period_spectrum(&self) -> Result<Vec<f32>, JsError> {
        Ok(self.scanned()?.spectrum.clone())
    }

    /// Repeats as `[chrom, start, end, period, copies, identity, loci, tandem]` records.
    pub fn period_repeats(&self) -> Result<Vec<f64>, JsError> {
        let record = |r: &period::Repeat| {
            let integers = [r.chrom, r.start, r.end, r.period as usize].map(|v| v as f64);
            integers.into_iter().chain([
                r.copies as f64,
                r.identity as f64,
                r.loci as f64,
                r.tandem as u8 as f64,
            ])
        };
        Ok(self.scanned()?.repeats.iter().flat_map(record).collect())
    }

    /// The dense matrix as a NumPy `.npy` file.
    pub fn npy(&self) -> Result<Vec<u8>, JsError> {
        let (_, matrix, _) = self.analysed()?;
        let mut out = Vec::with_capacity(128 + 2 * matrix.data.len());
        write_npy(&mut out, matrix.n, matrix.data).map_err(js_error)?;
        Ok(out)
    }
}
