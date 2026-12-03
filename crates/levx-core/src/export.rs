//! Output formats: NumPy matrices and long-format Arrow IPC tables.

use crate::engine::{Engine, Segment, MISSING};
use std::io::{self, Write};

/// Writes a square `u16` matrix as a NumPy `.npy` (format 1.0) file.
pub fn write_npy<W: Write>(mut out: W, n: usize, data: &[u16]) -> io::Result<()> {
    let mut header = format!("{{'descr': '<u2', 'fortran_order': False, 'shape': ({n}, {n}), }}");
    let padded = (10 + header.len() + 1).next_multiple_of(64) - 10;
    header.push_str(&" ".repeat(padded - header.len() - 1));
    header.push('\n');
    out.write_all(b"\x93NUMPY\x01\x00")?;
    out.write_all(&(header.len() as u16).to_le_bytes())?;
    out.write_all(header.as_bytes())?;
    let mut bytes = Vec::with_capacity(1 << 16);
    for chunk in data.chunks(1 << 15) {
        bytes.clear();
        bytes.extend(chunk.iter().flat_map(|v| v.to_le_bytes()));
        out.write_all(&bytes)?;
    }
    out.flush()
}

/// One computed pair of loci.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Pair {
    pub chrom1: usize,
    pub start1: u32,
    pub chrom2: usize,
    pub start2: u32,
    pub window: u16,
    pub distance: u16,
    /// Distance to the reverse complement, when both strands were compared.
    pub distance_rc: Option<u16>,
}

/// Visits the computed pairs of row `i` as produced by [`Engine::row`]. With both
/// strands, the locus paired with itself comes first.
pub fn for_each_pair_in_row(
    engine: &Engine,
    i: usize,
    forward: &[u16],
    reverse: &[u16],
    mut f: impl FnMut(Pair),
) {
    let grid = engine.params().grid;
    let (chrom1, start1) = engine.locate(i);
    let start1 = start1 as u32;
    if let Some(&palindrome) = reverse.first() {
        let window = engine.class_window(0) as u16;
        f(Pair {
            chrom1,
            start1,
            chrom2: chrom1,
            start2: start1,
            window,
            distance: 0,
            distance_rc: Some(palindrome),
        });
    }
    for Segment {
        window, chrom, js, ..
    } in engine.segments(i)
    {
        let first = engine.ranges()[chrom].start;
        for j in js {
            f(Pair {
                chrom1,
                start1,
                chrom2: chrom,
                start2: ((j - first) * grid) as u32,
                window: window as u16,
                distance: forward[j - i - 1],
                distance_rc: reverse.get(j - i).copied(),
            });
        }
    }
}

/// Same as [`for_each_pair_in_row`], reading row `i` from a dense matrix.
pub fn for_each_pair_in_matrix(
    engine: &Engine,
    matrix: crate::MatrixView,
    i: usize,
    f: impl FnMut(Pair),
) {
    let n = matrix.n;
    let forward = &matrix.data[i * n + i + 1..(i + 1) * n];
    let reverse: Vec<u16> = if engine.params().both_strands {
        (i..n).map(|j| matrix.at(j, i)).collect()
    } else {
        Vec::new()
    };
    debug_assert!(forward.iter().all(|&d| d != MISSING) || !engine.params().trans);
    for_each_pair_in_row(engine, i, forward, &reverse, f);
}

#[cfg(feature = "arrow")]
pub use arrow::{Compression, PairWriter};

#[cfg(feature = "arrow")]
mod arrow {
    use super::Pair;
    use crate::engine::Engine;
    use arrow_array::types::Int32Type;
    use arrow_array::{
        ArrayRef, DictionaryArray, Int32Array, RecordBatch, StringArray, UInt16Array, UInt32Array,
    };
    use arrow_ipc::writer::{FileWriter, IpcWriteOptions};
    use arrow_ipc::CompressionType;
    use arrow_schema::{ArrowError, DataType, Field, Schema, SchemaRef};
    use std::collections::HashMap;
    use std::io::Write;
    use std::mem::take;
    use std::sync::Arc;

    const BATCH_ROWS: usize = 1 << 16;

    #[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
    pub enum Compression {
        #[default]
        None,
        Lz4,
        Zstd,
    }

    /// Streams pairs into an Arrow IPC file with columns `chrom1`, `start1`,
    /// `chrom2`, `start2`, `window`, `distance` and, with both strands, `distance_rc`.
    pub struct PairWriter<W: Write> {
        writer: FileWriter<W>,
        schema: SchemaRef,
        names: ArrayRef,
        chroms: [Vec<i32>; 2],
        starts: [Vec<u32>; 2],
        /// `window`, `distance`, `distance_rc`.
        values: [Vec<u16>; 3],
        both: bool,
    }

    impl<W: Write> PairWriter<W> {
        pub fn new(sink: W, engine: &Engine, compression: Compression) -> Result<Self, ArrowError> {
            let params = engine.params();
            let both = params.both_strands;
            let chrom = |name| Field::new_dictionary(name, DataType::Int32, DataType::Utf8, false);
            let number = |name, ty| Field::new(name, ty, false);
            let mut fields = vec![
                chrom("chrom1"),
                number("start1", DataType::UInt32),
                chrom("chrom2"),
                number("start2", DataType::UInt32),
                number("window", DataType::UInt16),
                number("distance", DataType::UInt16),
            ];
            if both {
                fields.push(number("distance_rc", DataType::UInt16));
            }
            let tiers: Vec<String> = params
                .tiers
                .iter()
                .map(|t| format!("{}:{}", t.max_separation, t.window))
                .collect();
            let metadata = HashMap::from([
                (
                    "levx.version".to_owned(),
                    env!("CARGO_PKG_VERSION").to_owned(),
                ),
                ("levx.grid".to_owned(), params.grid.to_string()),
                ("levx.tiers".to_owned(), tiers.join(",")),
                (
                    "levx.mode".to_owned(),
                    if params.local { "local" } else { "global" }.to_owned(),
                ),
            ]);
            let schema = Arc::new(Schema::new_with_metadata(fields, metadata));
            let codec = match compression {
                Compression::None => None,
                Compression::Lz4 => Some(CompressionType::LZ4_FRAME),
                Compression::Zstd => Some(CompressionType::ZSTD),
            };
            let options = IpcWriteOptions::default().try_with_compression(codec)?;
            Ok(Self {
                writer: FileWriter::try_new_with_options(sink, &schema, options)?,
                schema,
                names: Arc::new(StringArray::from_iter_values(
                    engine.genome().seqs.iter().map(|s| &s.name),
                )),
                chroms: Default::default(),
                starts: Default::default(),
                values: Default::default(),
                both,
            })
        }

        pub fn push(&mut self, pair: Pair) -> Result<(), ArrowError> {
            self.chroms[0].push(pair.chrom1 as i32);
            self.chroms[1].push(pair.chrom2 as i32);
            self.starts[0].push(pair.start1);
            self.starts[1].push(pair.start2);
            self.values[0].push(pair.window);
            self.values[1].push(pair.distance);
            if let Some(distance_rc) = pair.distance_rc {
                self.values[2].push(distance_rc);
            }
            if self.chroms[0].len() >= BATCH_ROWS {
                self.flush()?;
            }
            Ok(())
        }

        fn flush(&mut self) -> Result<(), ArrowError> {
            if self.chroms[0].is_empty() {
                return Ok(());
            }
            let [chrom1, chrom2] =
                self.chroms
                    .each_mut()
                    .map(|keys| -> Result<ArrayRef, ArrowError> {
                        let keys = Int32Array::from(take(keys));
                        Ok(Arc::new(DictionaryArray::<Int32Type>::try_new(
                            keys,
                            self.names.clone(),
                        )?))
                    });
            let [start1, start2] = self
                .starts
                .each_mut()
                .map(|v| -> ArrayRef { Arc::new(UInt32Array::from(take(v))) });
            let [window, distance, distance_rc] = self
                .values
                .each_mut()
                .map(|v| -> ArrayRef { Arc::new(UInt16Array::from(take(v))) });
            let mut columns = vec![chrom1?, start1, chrom2?, start2, window, distance];
            if self.both {
                columns.push(distance_rc);
            }
            self.writer
                .write(&RecordBatch::try_new(self.schema.clone(), columns)?)
        }

        /// Writes the footer and returns the sink.
        pub fn finish(mut self) -> Result<W, ArrowError> {
            self.flush()?;
            self.writer.finish()?;
            self.writer.into_inner()
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::{Matrix, Params, Scratch};
    use crate::synth::synthesize;

    fn engine(both_strands: bool, trans: bool) -> Engine {
        let params = Params {
            both_strands,
            trans,
            ..Params::auto(30_000, 100)
        };
        Engine::new(synthesize(30_000, 2, 2).0, params).unwrap()
    }

    #[test]
    fn npy_header_is_aligned_and_data_little_endian() {
        let mut out = Vec::new();
        write_npy(&mut out, 2, &[1, 2, 3, 0x0405]).unwrap();
        assert_eq!(&out[..6], b"\x93NUMPY");
        let header = u16::from_le_bytes([out[8], out[9]]) as usize;
        assert_eq!((10 + header) % 64, 0);
        assert!(std::str::from_utf8(&out[10..10 + header])
            .unwrap()
            .contains("'shape': (2, 2)"));
        assert_eq!(&out[10 + header..], [1, 0, 2, 0, 3, 0, 5, 4]);
    }

    #[test]
    fn row_and_matrix_visitors_agree_and_count_every_pair() {
        for (both, trans) in [(false, false), (true, false), (true, true)] {
            let engine = engine(both, trans);
            let matrix = Matrix::compute(&engine);
            let n = engine.n();
            let mut scratch = Scratch::default();
            let mut total = 0;
            for i in 0..n {
                let (mut forward, mut reverse) =
                    (vec![0; n - i - 1], vec![0; if both { n - i } else { 0 }]);
                engine.row(i, &mut scratch, &mut forward, &mut reverse);
                let (mut from_row, mut from_matrix) = (Vec::new(), Vec::new());
                for_each_pair_in_row(&engine, i, &forward, &reverse, |p| from_row.push(p));
                for_each_pair_in_matrix(&engine, matrix.view(), i, |p| from_matrix.push(p));
                assert_eq!(from_row, from_matrix);
                assert!(from_row
                    .iter()
                    .all(|p| p.distance != MISSING && p.distance_rc.is_some() == both));
                total += from_row.len() as u64;
            }
            assert_eq!(total, engine.pairs() + if both { n as u64 } else { 0 });
        }
    }

    #[cfg(feature = "arrow")]
    #[test]
    fn arrow_file_roundtrips() {
        use arrow_array::cast::AsArray;
        use arrow_array::types::{Int32Type, UInt16Type, UInt32Type};
        use arrow_ipc::reader::FileReader;

        let engine = engine(true, true);
        let matrix = Matrix::compute(&engine);
        let mut writer = PairWriter::new(Vec::new(), &engine, Compression::None).unwrap();
        let mut expected = Vec::new();
        for i in 0..engine.n() {
            for_each_pair_in_matrix(&engine, matrix.view(), i, |pair| {
                expected.push(pair);
                writer.push(pair).unwrap();
            });
        }
        let bytes = writer.finish().unwrap();
        let reader = FileReader::try_new(std::io::Cursor::new(bytes), None).unwrap();
        assert_eq!(
            reader.schema().metadata()["levx.grid"],
            engine.params().grid.to_string()
        );
        let mut got = Vec::new();
        for batch in reader {
            let batch = batch.unwrap();
            let chrom = |c: usize| batch.column(c).as_dictionary::<Int32Type>().keys().clone();
            let (chrom1, chrom2) = (chrom(0), chrom(2));
            let u32s = |c: usize| batch.column(c).as_primitive::<UInt32Type>().clone();
            let u16s = |c: usize| batch.column(c).as_primitive::<UInt16Type>().clone();
            for r in 0..batch.num_rows() {
                got.push(Pair {
                    chrom1: chrom1.value(r) as usize,
                    start1: u32s(1).value(r),
                    chrom2: chrom2.value(r) as usize,
                    start2: u32s(3).value(r),
                    window: u16s(4).value(r),
                    distance: u16s(5).value(r),
                    distance_rc: Some(u16s(6).value(r)),
                });
            }
        }
        assert_eq!(got, expected);
    }
}
