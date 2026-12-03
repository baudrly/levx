# levx

Edit-distance maps of chromosomes against themselves.

levx samples a genome on a regular grid and compares every locus with every
other by Levenshtein distance, using short windows for nearby pairs and long
ones for distant pairs. Repeats, segmental duplications, inversions and
satellite arrays show up as marks off the diagonal. It comes as a
command-line tool and as a web app that runs entirely in the browser.

![The web app showing a synthetic two-chromosome genome](docs/img/map.png)

| Relief of the same map | The genome folded so that repeats touch |
| --- | --- |
| ![3-D relief](docs/img/relief.png) | ![3-D fold](docs/img/fold.png) |

## Web app

Open <https://baudrly.github.io/levx/> (deployed from `main` by GitHub Actions),
or serve the `web` folder locally:

```sh
python3 -m http.server --directory web 8000   # then open http://localhost:8000
```

Drop in a FASTA file (plain or gzip), paste sequence, fetch a URL, or generate
a synthetic genome. Sequences never leave the browser: the Rust core is
compiled to WebAssembly and runs in up to eight workers.

- **Map**: WebGL matrix with zoom and pan, a readout for the pair under the
  pointer, tracks for GC content and repeat density, and five colour maps.
  With both strands compared, same-strand matches fill the upper-right half
  and reverse-complement matches the lower-left.
- **Relief**: the region shown on the map as a 3-D surface.
- **Fold**: the sequence as a 3-D chain in which loci with similar sequence
  are pulled together, in the manner of a Hi-C structure model.
- **Periods**: for every locus, the shifts at which its window occurs again
  downstream, measured to the base pair. Tandem arrays draw a ladder at their
  unit length and its multiples; each array is listed with its exact unit
  length and copy number.
- **Repeat blocks**: connected patches of similar loci, largest first; select
  one to zoom to it.
- **Identity by separation**: mean identity against genomic distance.
- **Downloads**: PNG of the current view, all pairs as Arrow IPC, the matrix
  as NumPy, fold coordinates as TSV.

## Command line

```sh
cargo install --path crates/levx-cli      # installs the `levx` binary
levx compute genome.fa.gz -o pairs.arrow
```

`levx compute` builds the pair matrix and writes at least one of:

| Option | Output |
| --- | --- |
| `-o, --output FILE` | all pairs as an Arrow IPC (Feather v2) table; `--compression lz4\|zstd` shrinks it |
| `--tsv FILE` | the same table as text |
| `--npy FILE` | dense `uint16` matrix (65535 marks pairs that were not compared) |
| `--png FILE` | image of the similarity matrix (`--colormap`, `--raw`, `--png-size`) |
| `--fold FILE` | 3-D fold coordinates as TSV |

and is shaped by:

| Option | Meaning | Default |
| --- | --- | --- |
| `-g, --grid BP` | distance between grid points | `1k` |
| `-t, --tiers SPEC` | `separation:window` pairs; the last covers everything beyond it | `100k:10,1M:100,inf:1k` |
| `-a, --auto POINTS` | pick grid and tiers for about this many grid points | |
| `-l, --local` | search each window in the other locus's whole grid cell | off |
| `-b, --both-strands` | also compare against the reverse complement | off |
| `--trans` | also compare loci on different sequences | off |
| `-r, --region REGION` | restrict to `name` or `name:start-end`; repeatable | |
| `-j, --threads N` | worker threads | all cores |

With the defaults, pairs up to 100 kb apart are compared over 10 bp, pairs up
to 1 Mb apart over 100 bp, and the rest over 1 kb, as in the first version of
levx. Lengths accept `k`, `M` and `G` suffixes.

```sh
# A whole small genome at about 3000 points, both strands, all chromosome pairs
levx compute genome.fa --auto 3000 --local --both-strands --trans \
    -o pairs.arrow --png map.png --fold fold.tsv

# One region at fine resolution with a single 200 bp window
levx compute genome.fa -r chr2:1.2M-1.8M -g 200 -t inf:200 --npy region.npy

# A synthetic genome with planted repeats, and where they were planted
levx synth -o demo.fa.gz --length 2M --chromosomes 3 --bed planted.bed
```

![PNG written by the command line](docs/img/cli.png)

### Periods: megasatellites and other long-range recurrence

The pair matrix only knows shifts in whole grid cells, so a tandem array with
a 2.6 kb unit and a segment copied 40 kb away look much alike in it.
`levx periods` asks a sharper question of every grid locus: at exactly which
downstream shifts does its window occur again?

```sh
levx periods genome.fa -o repeats.tsv --png periods.png --spectrum spectrum.tsv
```

```
chrom  start   end     period  copies  identity  loci  kind
chr1   148000  176141  141     199.6   0.963     56    tandem
chr1   183500  204646  2646    8.0     0.916     37    tandem
chr1   64500   107000  39434   2.0     0.830     8     pair
```

Those are three rows for the synthetic demo genome, sampled every 500 bp: the planted
megasatellite (8 units of 2 647 bp) and satellite (141 bp units) are recovered
with their unit length to the base pair, although both are invisible or
ambiguous at that grid spacing. A `tandem` row is an array whose copies are
adjacent; a `pair` row is a segment that occurs again `period` bp downstream.

![Recurrence map in the web app](docs/img/periods.png)

In the map (`--png`, or the Periods view of the web app) each column is a
locus and the vertical axis is the shift on a log scale. An array draws a
ladder of rungs at its unit length and multiples, across its extent; a
duplicated segment draws a single rung at the distance to its copy; dispersed
families draw scattered dots. `--spectrum` gives the fraction of loci that
recur at each shift, which is where a genome-wide preference for certain
periods shows up as peaks.

| Option | Meaning | Default |
| --- | --- | --- |
| `-g, --grid BP` | distance between scanned loci | `500` |
| `-w, --window BP` | length of the window searched for | `250` |
| `-m, --max-shift BP` | longest shift examined | `200k` |
| `-i, --min-identity F` | smallest identity of a recurrence | `0.7` |

Cost grows with loci × window × longest shift: the demo (1 200 loci, 500 bp
window, shifts to 200 kb) takes 2.3 s on two cores. Limits to keep in mind:
only the forward strand is scanned; units shorter than about a twentieth of
the window (microsatellites) show in the map as solid columns but get no
period; and an array interrupted by more than 5 kb of foreign sequence is
reported in pieces.

### Pair table

| Column | Type | |
| --- | --- | --- |
| `chrom1`, `chrom2` | dictionary of strings | sequence names |
| `start1`, `start2` | `uint32` | 0-based window starts |
| `window` | `uint16` | window length in bp |
| `distance` | `uint16` | edit distance on the same strand |
| `distance_rc` | `uint16` | distance to the reverse complement (with `--both-strands`) |

Every pair appears once, with `(chrom1, start1)` before `(chrom2, start2)`.
With `--both-strands`, each locus is also paired with itself: `distance_rc`
then measures how palindromic it is. Grid spacing, tiers and mode are stored
in the schema metadata.

```python
import polars as pl
pairs = pl.read_ipc("pairs.arrow")
```

## Method

**Windows by separation.** A locus pair `(i, j)` is compared over the window
of the first tier whose separation limit it does not exceed. Windows start at
the grid points.

**Global and local distances.** By default the distance is the Levenshtein
distance between the two windows. This depends on phase: two copies of a
repeat only score as similar if they sit at nearly the same offset from their
grid points. With `--local`, the window of the first locus is instead searched
in the whole grid cell of the second, and the distance is that to its
best-matching substring, so a repeat is found wherever it falls in the cell.
The web app uses local distances by default.

**Kernel.** Distances are computed with the Myers/Hyyrö bit-vector algorithm,
in a multi-word form for windows longer than 64 bp. The match masks of a locus
are built once and reused for every comparison in its row and for every tier,
and eight comparisons run in interleaved lanes that the compiler vectorises
(AVX2 is selected at run time on x86-64, SIMD128 in WebAssembly). Rows are
computed in parallel.

Single-threaded cost per comparison on a 2-core cloud VM, against the dynamic
programme of levx 0.1:

| Window | levx 0.1 | levx 1.0 | Speed-up |
| --- | --- | --- | --- |
| 10 bp | 0.66 µs | 0.045 µs | 15× |
| 100 bp | 54 µs | 0.29 µs | 180× |
| 1 kb | 5.0 ms | 17 µs | 300× |

**Similarity above background.** Unrelated windows are not at distance
`window`: random DNA agrees about half the time. For display and for calling
repeats, each distance is rescaled by the median distance of its tier, giving
0 for typical unrelated pairs and 1 for identical windows.

**Repeat blocks.** Pairs at least halfway from background to identity, and
significant for their window length, are grouped into connected blocks on each
strand.

**Fold.** Grid points form a graph with unit edges along the sequence and
short edges between repeats. Shortest-path lengths are embedded in 3-D by
landmark multidimensional scaling, then relaxed as an elastic chain.

**Recurrence scan.** The bit-vector search yields, at every text position,
the distance between a window and its best match ending there. Scanning the
sequence downstream of each locus gives a distance profile over shifts;
valleys under the identity threshold are recurrences. A locus's period is its
first recurrence, or the typical spacing of its recurrences when the unit is
shorter than half a window. Consecutive loci that agree on a period, allowing
for multiples where a copy has diverged, form one repeat, and the median over
its loci gives the period.

**Unknown bases.** `N` and IUPAC ambiguity codes never match anything,
including themselves, so assembly gaps read as dissimilar rather than as
perfect repeats. Soft-masked (lower-case) sequence is treated as upper-case.

## Changes since 0.1

- The binary is `levx`, with `compute` and `synth` subcommands; the old
  `chromosome_distance_calculator <fasta> <out>` is `levx compute <fasta> -o <out>`.
- Grid, tiers, strands and inter-chromosomal comparisons are options instead
  of constants in the source.
- The pair table has genomic coordinates and two sequence columns in place of
  `chromosome`, `idx1`, `idx2`, `type`. `start = idx × grid`, and `window`
  replaces `type`.
- Ambiguity codes are kept as `N` (0.1 dropped them, shifting coordinates),
  and `N` no longer matches `N`.
- The web app and the command line share one core, so they give the same
  numbers; the web branch has been merged into `main`.

## Development

```sh
cargo test --workspace
scripts/build-web.sh      # rebuilds web/pkg; needs a wasm-bindgen CLI matching
                          # Cargo.lock, and uses wasm-opt (binaryen ≥ 120) if present
```

`crates/levx-core` holds the algorithm, `crates/levx-cli` the binary,
`crates/levx-wasm` the browser bindings, and `web` the app. Third-party files
in `web/vendor` are listed in `web/vendor/NOTICE.md`.

## Licence

GNU General Public License v3. See `LICENSE`.
