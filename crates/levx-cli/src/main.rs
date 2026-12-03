use clap::{Args, Parser, Subcommand, ValueEnum};
use flate2::{write::GzEncoder, Compression as GzLevel};
use indicatif::{ProgressBar, ProgressStyle};
use levx_core::export::{for_each_pair_in_row, write_npy, Compression, Pair, PairWriter};
use levx_core::period::{Plan, Settings, OUT_OF_RANGE};
use levx_core::seq::parse_bp;
use levx_core::stats::{display_bytes, Background};
use levx_core::synth::{synthesize, to_fasta};
use levx_core::{colormap, fold, Engine, Genome, Matrix, Params, Scratch, Tier};
use rayon::prelude::*;
use std::error::Error;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::time::Instant;

type Fallible<T = ()> = Result<T, Box<dyn Error + Send + Sync>>;

/// Colour of cells that were not computed.
const MISSING_RGB: [u8; 3] = [0x1a, 0x22, 0x33];
/// Cells computed between two flushes to the outputs.
const BLOCK_CELLS: usize = 1 << 25;

#[derive(Parser)]
#[command(version, about, max_term_width = 100)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Compute pairwise Levenshtein distances between loci of a FASTA file.
    Compute(Box<Compute>),
    /// Find where each locus recurs downstream, to the base pair: tandem arrays with
    /// long units (megasatellites), repeat pairs, and the shifts the genome favours.
    Periods(Periods),
    /// Generate a synthetic genome with planted repeats, duplications and inversions.
    Synth(Synth),
}

#[derive(Args)]
struct Compute {
    /// FASTA file, plain or gzip-compressed.
    fasta: PathBuf,
    /// Write all pairs as an Arrow IPC (Feather v2) table.
    #[arg(short, long, value_name = "FILE")]
    output: Option<PathBuf>,
    /// Write all pairs as tab-separated text.
    #[arg(long, value_name = "FILE")]
    tsv: Option<PathBuf>,
    /// Write the dense distance matrix as a NumPy array (65535 = not computed).
    #[arg(long, value_name = "FILE")]
    npy: Option<PathBuf>,
    /// Render the similarity matrix as a PNG image.
    #[arg(long, value_name = "FILE")]
    png: Option<PathBuf>,
    /// Write 3-D fold coordinates (loci with similar sequence are pulled together) as TSV.
    #[arg(long, value_name = "FILE")]
    fold: Option<PathBuf>,

    /// Distance between grid points, e.g. 1000, 5k, 0.1M.
    #[arg(short, long, value_name = "BP", value_parser = bp, default_value = "1k")]
    grid: u64,
    /// Resolution tiers as separation:window pairs; the last one covers everything beyond it.
    #[arg(
        short,
        long,
        value_name = "SPEC",
        default_value = "100k:10,1M:100,inf:1k"
    )]
    tiers: String,
    /// Choose grid and tiers automatically for about this many grid points.
    #[arg(short, long, value_name = "POINTS", conflicts_with_all = ["grid", "tiers"])]
    auto: Option<usize>,
    /// Also compare each window with the reverse complement of the other.
    #[arg(short, long)]
    both_strands: bool,
    /// Also compare loci on different sequences, using the last tier's window.
    #[arg(long)]
    trans: bool,
    /// Search each window in the whole grid cell of the other locus (best substring match)
    /// instead of comparing two windows end to end; insensitive to how repeats fall on the grid.
    #[arg(short, long)]
    local: bool,
    /// Restrict to a sequence or interval (name or name:start-end); repeatable.
    #[arg(short, long, value_name = "REGION")]
    region: Vec<String>,

    /// Worker threads; defaults to all cores.
    #[arg(short = 'j', long, value_name = "N")]
    threads: Option<usize>,
    /// Compression of the Arrow file.
    #[arg(long, value_enum, default_value = "none")]
    compression: Codec,
    /// Colour map of the PNG.
    #[arg(long, value_parser = colormap::COLORMAPS.map(|(name, _)| name), default_value = "cyanotype")]
    colormap: String,
    /// Colour the PNG by raw identity instead of similarity above background.
    #[arg(long)]
    raw: bool,
    /// Largest PNG side in pixels; bigger matrices are downsampled.
    #[arg(long, value_name = "PX", default_value_t = 2048)]
    png_size: usize,
    /// Landmarks of the fold embedding; more is slower and more faithful.
    #[arg(long, value_name = "N", default_value_t = 400)]
    landmarks: usize,
    /// Do not show progress.
    #[arg(short, long)]
    quiet: bool,
}

#[derive(Args)]
struct Periods {
    /// FASTA file, plain or gzip-compressed.
    fasta: PathBuf,
    /// Write the repeats as TSV here instead of standard output.
    #[arg(short, long, value_name = "FILE")]
    output: Option<PathBuf>,
    /// Render the recurrence map: position across, shift up (log scale), brighter = more identical.
    #[arg(long, value_name = "FILE")]
    png: Option<PathBuf>,
    /// Write the fraction of loci recurring at each shift as TSV.
    #[arg(long, value_name = "FILE")]
    spectrum: Option<PathBuf>,
    /// Distance between scanned loci.
    #[arg(short, long, value_name = "BP", value_parser = bp, default_value = "500")]
    grid: u64,
    /// Length of the window searched for; units shorter than half of it are
    /// only seen through their multiples.
    #[arg(short, long, value_name = "BP", value_parser = bp, default_value = "250")]
    window: u64,
    /// Longest shift examined.
    #[arg(short, long, value_name = "BP", value_parser = bp, default_value = "200k")]
    max_shift: u64,
    /// Smallest identity between a window and a copy.
    #[arg(short = 'i', long, value_name = "FRACTION", default_value_t = 0.7)]
    min_identity: f32,
    /// Shift bins of the map and spectrum.
    #[arg(long, value_name = "N", default_value_t = 320)]
    bins: usize,
    /// Restrict to a sequence or interval (name or name:start-end); repeatable.
    #[arg(short, long, value_name = "REGION")]
    region: Vec<String>,
    /// Worker threads; defaults to all cores.
    #[arg(short = 'j', long, value_name = "N")]
    threads: Option<usize>,
    /// Colour map of the PNG.
    #[arg(long, value_parser = colormap::COLORMAPS.map(|(name, _)| name), default_value = "cyanotype")]
    colormap: String,
}

#[derive(Args)]
struct Synth {
    /// Output FASTA; a .gz extension compresses it.
    #[arg(short, long, value_name = "FILE")]
    output: PathBuf,
    /// Total length, e.g. 500k, 2M.
    #[arg(short, long, value_name = "BP", value_parser = bp, default_value = "1M")]
    length: u64,
    /// Number of sequences.
    #[arg(short, long, value_name = "N", default_value_t = 2)]
    chromosomes: usize,
    #[arg(short, long, default_value_t = 1)]
    seed: u64,
    /// Write the planted features as BED.
    #[arg(long, value_name = "FILE")]
    bed: Option<PathBuf>,
}

#[derive(Clone, Copy, ValueEnum)]
enum Codec {
    None,
    Lz4,
    Zstd,
}

fn bp(text: &str) -> Result<u64, String> {
    parse_bp(text)
        .ok_or_else(|| format!("'{text}' is not a base-pair quantity (try 1000, 5k, 0.1M)"))
}

fn create(path: &Path) -> Fallible<BufWriter<File>> {
    let file = File::create(path).map_err(|e| format!("cannot create {}: {e}", path.display()))?;
    Ok(BufWriter::with_capacity(1 << 20, file))
}

fn main() -> ExitCode {
    let outcome = match Cli::parse().command {
        Command::Compute(args) => compute(*args),
        Command::Periods(args) => periods(args),
        Command::Synth(args) => synth(args),
    };
    match outcome {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("error: {error}");
            ExitCode::FAILURE
        }
    }
}

/// Reads the FASTA file, restricts it to `regions` and sizes the thread pool.
fn load(fasta: &Path, regions: &[String], threads: Option<usize>) -> Fallible<Genome> {
    if let Some(threads) = threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build_global()?;
    }
    let genome =
        Genome::from_path(fasta).map_err(|e| format!("cannot read {}: {e}", fasta.display()))?;
    Ok(if regions.is_empty() {
        genome
    } else {
        genome.select(regions)?
    })
}

fn periods(args: Periods) -> Fallible {
    /// Loci scanned per parallel task.
    const TASK: usize = 16;
    let started = Instant::now();
    let genome = load(&args.fasta, &args.region, args.threads)?;
    let tiers = vec![Tier {
        max_separation: u64::MAX,
        window: args.window as usize,
    }];
    let engine = Engine::new(
        genome,
        Params {
            grid: args.grid as usize,
            tiers,
            ..Params::default()
        },
    )?;
    let settings = Settings {
        max_shift: args.max_shift as usize,
        min_identity: args.min_identity,
        bins: args.bins,
    };
    let plan = Plan::new(&engine, &settings)?;
    let n = engine.n();
    let batches: Vec<_> = (0..n)
        .into_par_iter()
        .step_by(TASK)
        .map(|from| plan.batch(&engine, from..(from + TASK).min(n)))
        .collect();
    let recurrence = plan.finish(&engine, batches);
    let names: Vec<&str> = engine
        .genome()
        .seqs
        .iter()
        .map(|s| s.name.as_str())
        .collect();

    let mut out: Box<dyn Write> = match &args.output {
        Some(path) => Box::new(create(path)?),
        None => Box::new(std::io::stdout().lock()),
    };
    writeln!(
        out,
        "chrom\tstart\tend\tperiod\tcopies\tidentity\tloci\tkind"
    )?;
    for r in &recurrence.repeats {
        let kind = if r.tandem { "tandem" } else { "pair" };
        writeln!(
            out,
            "{}\t{}\t{}\t{}\t{:.1}\t{:.3}\t{}\t{kind}",
            names[r.chrom], r.start, r.end, r.period, r.copies, r.identity, r.loci
        )?;
    }
    out.flush()?;
    if let Some(path) = &args.spectrum {
        let mut out = create(path)?;
        writeln!(out, "shift_from\tshift_to\tfraction_of_loci")?;
        for (edges, fraction) in recurrence.edges.windows(2).zip(&recurrence.spectrum) {
            writeln!(out, "{}\t{}\t{fraction:.5}", edges[0], edges[1])?;
        }
        out.flush()?;
    }
    if let Some(path) = &args.png {
        // Two pixel rows per shift bin, long shifts on top; identity 50 % to 100 % spans the colours.
        let lut = colormap::lut(&args.colormap).ok_or("unknown colour map")?;
        let bins = plan.bins();
        let mut rgb = Vec::with_capacity(6 * n * bins);
        for row in (0..2 * bins).rev() {
            rgb.extend(
                (0..n).flat_map(|locus| match recurrence.map[locus * bins + row / 2] {
                    OUT_OF_RANGE => MISSING_RGB,
                    byte => lut[(2.0 * (byte as f32 - 128.0)).clamp(0.0, 255.0) as usize],
                }),
            );
        }
        encode_png(create(path)?, n, 2 * bins, &rgb)?;
    }
    let tandem = recurrence.repeats.iter().filter(|r| r.tandem).count();
    eprintln!(
        "{n} loci every {} bp, {} bp window, shifts to {} bp: {tandem} tandem arrays, {} repeat pairs in {:.1?}",
        args.grid,
        recurrence.window,
        args.max_shift,
        recurrence.repeats.len() - tandem,
        started.elapsed()
    );
    Ok(())
}

fn synth(args: Synth) -> Fallible {
    let (genome, features) = synthesize(args.length as usize, args.chromosomes, args.seed);
    let fasta = to_fasta(&genome);
    let mut out = create(&args.output)?;
    if args.output.extension().is_some_and(|ext| ext == "gz") {
        let mut encoder = GzEncoder::new(out, GzLevel::default());
        encoder.write_all(&fasta)?;
        encoder.finish()?.flush()?;
    } else {
        out.write_all(&fasta)?;
        out.flush()?;
    }
    if let Some(path) = &args.bed {
        let mut bed = create(path)?;
        for f in &features {
            writeln!(
                bed,
                "{}\t{}\t{}\t{}",
                genome.seqs[f.chrom].name, f.span.start, f.span.end, f.kind
            )?;
        }
        bed.flush()?;
    }
    eprintln!(
        "wrote {} sequence(s), {} bp, {} planted features",
        genome.seqs.len(),
        genome.total_len(),
        features.len()
    );
    Ok(())
}

fn compute(args: Compute) -> Fallible {
    let dense = args.npy.is_some() || args.png.is_some() || args.fold.is_some();
    if !dense && args.output.is_none() && args.tsv.is_none() {
        return Err(
            "nothing to write: pass at least one of --output, --tsv, --npy, --png, --fold".into(),
        );
    }
    if let Some(threads) = args.threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build_global()?;
    }
    let started = Instant::now();
    let mut genome = Genome::from_path(&args.fasta)
        .map_err(|e| format!("cannot read {}: {e}", args.fasta.display()))?;
    if !args.region.is_empty() {
        genome = genome.select(&args.region)?;
    }
    let shape = match args.auto {
        Some(points) => Params::auto(genome.total_len(), points),
        None => Params {
            grid: args.grid as usize,
            tiers: Params::parse_tiers(&args.tiers)?,
            ..Params::default()
        },
    };
    let params = Params {
        both_strands: args.both_strands,
        trans: args.trans,
        local: args.local,
        ..shape
    };
    let engine = Engine::new(genome, params)?;
    let (n, both) = (engine.n(), engine.params().both_strands);
    let tiers: Vec<String> = engine
        .params()
        .tiers
        .iter()
        .map(|t| match t.max_separation {
            u64::MAX => format!("beyond: {} bp", t.window),
            separation => format!("≤{separation} bp: {} bp", t.window),
        })
        .collect();
    eprintln!(
        "{} sequence(s), {} bp → {n} grid points every {} bp, {} pairs; windows {}",
        engine.genome().seqs.len(),
        engine.genome().total_len(),
        engine.params().grid,
        engine.pairs(),
        tiers.join(", ")
    );

    let mut arrow = args
        .output
        .as_deref()
        .map(|path| -> Fallible<_> {
            let codec = match args.compression {
                Codec::None => Compression::None,
                Codec::Lz4 => Compression::Lz4,
                Codec::Zstd => Compression::Zstd,
            };
            Ok(PairWriter::new(create(path)?, &engine, codec)?)
        })
        .transpose()?;
    let mut tsv = args
        .tsv
        .as_deref()
        .map(|path| -> Fallible<_> {
            let mut out = create(path)?;
            let strand = if both { "\tdistance_rc" } else { "" };
            writeln!(
                out,
                "chrom1\tstart1\tchrom2\tstart2\twindow\tdistance{strand}"
            )?;
            Ok(out)
        })
        .transpose()?;
    let mut matrix = if dense {
        let bytes = 2 * (n as u128) * (n as u128);
        if bytes > isize::MAX as u128 / 2 {
            return Err(format!(
                "a dense {n}×{n} matrix does not fit in memory; use a coarser --grid"
            )
            .into());
        }
        Some(Matrix::zeros(n))
    } else {
        None
    };

    let progress = if args.quiet {
        ProgressBar::hidden()
    } else {
        ProgressBar::new(engine.pairs())
    };
    progress.set_style(
        ProgressStyle::with_template(
            "{bar:32} {percent:>3}% {human_pos}/{human_len} pairs, {per_sec}, eta {eta}",
        )?
        .progress_chars("█▉▊▋▌▍▎▏ "),
    );
    let names: Vec<&str> = engine
        .genome()
        .seqs
        .iter()
        .map(|s| s.name.as_str())
        .collect();
    let block = (BLOCK_CELLS / n).clamp(1, n);
    for start in (0..n).step_by(block) {
        let rows: Vec<(Vec<u16>, Vec<u16>)> = (start..(start + block).min(n))
            .into_par_iter()
            .map_init(Scratch::default, |scratch, i| {
                let (mut forward, mut reverse) =
                    (vec![0; n - i - 1], vec![0; if both { n - i } else { 0 }]);
                engine.row(i, scratch, &mut forward, &mut reverse);
                (forward, reverse)
            })
            .collect();
        for (i, (forward, reverse)) in (start..).zip(&rows) {
            if arrow.is_some() || tsv.is_some() {
                let mut failure: Fallible = Ok(());
                let mut written = 0;
                for_each_pair_in_row(&engine, i, forward, reverse, |pair| {
                    written += 1;
                    if failure.is_ok() {
                        failure = write_pair(pair, &names, arrow.as_mut(), tsv.as_mut());
                    }
                });
                failure?;
                progress.inc(written - reverse.len().min(1) as u64);
            } else {
                progress.inc(forward.iter().filter(|&&d| d != levx_core::MISSING).count() as u64);
            }
            if let Some(matrix) = &mut matrix {
                matrix.scatter(i, forward, reverse);
            }
        }
    }
    progress.finish_and_clear();
    let computed = started.elapsed();

    if let Some(writer) = arrow {
        writer.finish()?.flush()?;
    }
    if let Some(mut out) = tsv {
        out.flush()?;
    }
    if let Some(matrix) = &matrix {
        let view = matrix.view();
        if let Some(path) = &args.npy {
            write_npy(create(path)?, n, &matrix.data)?;
        }
        if args.png.is_some() || args.fold.is_some() {
            let background = Background::new(&engine, view);
            if let Some(path) = &args.png {
                let bytes = display_bytes(&engine, view, &background, !args.raw);
                write_png(create(path)?, n, &bytes, &args.colormap, args.png_size)?;
            }
            if let Some(path) = &args.fold {
                let coords = fold::fold(&engine, view, &background, args.landmarks);
                let mut out = create(path)?;
                writeln!(out, "chrom\tstart\tx\ty\tz")?;
                for (i, xyz) in coords.chunks_exact(3).enumerate() {
                    let (chrom, start) = engine.locate(i);
                    writeln!(
                        out,
                        "{}\t{start}\t{:.5}\t{:.5}\t{:.5}",
                        names[chrom], xyz[0], xyz[1], xyz[2]
                    )?;
                }
                out.flush()?;
            }
        }
    }
    let strands = if both { 2.0 } else { 1.0 };
    eprintln!(
        "done in {:.1?} ({:.2} M comparisons/s on {} threads)",
        started.elapsed(),
        strands * engine.pairs() as f64 / computed.as_secs_f64() / 1e6,
        rayon::current_num_threads()
    );
    Ok(())
}

fn write_pair(
    pair: Pair,
    names: &[&str],
    arrow: Option<&mut PairWriter<BufWriter<File>>>,
    tsv: Option<&mut BufWriter<File>>,
) -> Fallible {
    if let Some(writer) = arrow {
        writer.push(pair)?;
    }
    if let Some(out) = tsv {
        let Pair {
            chrom1,
            start1,
            chrom2,
            start2,
            window,
            distance,
            distance_rc,
        } = pair;
        write!(
            out,
            "{}\t{start1}\t{}\t{start2}\t{window}\t{distance}",
            names[chrom1], names[chrom2]
        )?;
        match distance_rc {
            Some(distance_rc) => writeln!(out, "\t{distance_rc}")?,
            None => writeln!(out)?,
        }
    }
    Ok(())
}

/// Renders display bytes as an RGB image, stretching colours from the median
/// (background) up to identity and max-pooling matrices larger than `limit` pixels.
fn write_png<W: Write>(out: W, n: usize, bytes: &[u8], map: &str, limit: usize) -> Fallible {
    let lut = colormap::lut(map).ok_or("unknown colour map")?;
    let mut histogram = [0u64; 256];
    for &b in bytes {
        histogram[b as usize] += 1;
    }
    let half = histogram[1..].iter().sum::<u64>() / 2;
    let mut seen = 0;
    let floor = (1..255)
        .find(|&b| {
            seen += histogram[b];
            seen > half
        })
        .unwrap_or(1) as f32;
    let pool = n.div_ceil(limit.max(1));
    let side = n.div_ceil(pool);
    let mut pooled = vec![0u8; side * side];
    for (row, line) in bytes.chunks_exact(n).enumerate() {
        let target = &mut pooled[row / pool * side..][..side];
        for (cell, group) in target.iter_mut().zip(line.chunks(pool)) {
            *cell = group.iter().fold(*cell, |best, &b| best.max(b));
        }
    }
    let rgb: Vec<u8> = pooled
        .par_iter()
        .flat_map_iter(|&b| match b {
            0 => MISSING_RGB,
            b => lut[(255.0 * (b as f32 - floor) / (255.0 - floor)).clamp(0.0, 255.0) as usize],
        })
        .collect();
    encode_png(out, side, side, &rgb)
}

fn encode_png<W: Write>(out: W, width: usize, height: usize, rgb: &[u8]) -> Fallible {
    let mut encoder = png::Encoder::new(out, width as u32, height as u32);
    encoder.set_color(png::ColorType::Rgb);
    encoder.set_depth(png::BitDepth::Eight);
    let mut writer = encoder.write_header()?;
    writer.write_image_data(rgb)?;
    writer.finish()?;
    Ok(())
}
