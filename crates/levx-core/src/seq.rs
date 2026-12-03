//! FASTA parsing into a compact nucleotide code alphabet.

use flate2::bufread::MultiGzDecoder;
use std::fs::File;
use std::io::{self, BufRead, BufReader};
use std::path::Path;

/// Code of an unknown base. `A`, `C`, `G`, `T` are 0–3, so `3 - code` complements.
pub const N: u8 = 4;
const SKIP: u8 = u8::MAX;
const GZIP_MAGIC: [u8; 2] = [0x1f, 0x8b];

/// Byte → code table: IUPAC ambiguity letters become [`N`], non-letters are skipped.
const CODES: [u8; 256] = {
    let mut table = [SKIP; 256];
    let mut b = b'A';
    while b <= b'Z' {
        let code = match b {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' | b'U' => 3,
            _ => N,
        };
        table[b as usize] = code;
        table[b.to_ascii_lowercase() as usize] = code;
        b += 1;
    }
    table
};

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Sequence {
    pub name: String,
    pub codes: Vec<u8>,
}

impl Sequence {
    /// Reverse complement, in the same code alphabet.
    pub fn reverse_complement(&self) -> Vec<u8> {
        self.codes
            .iter()
            .rev()
            .map(|&c| if c < N { 3 - c } else { N })
            .collect()
    }
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Genome {
    pub seqs: Vec<Sequence>,
}

impl Genome {
    /// Parses plain or gzip-compressed FASTA; compression is detected from the magic bytes.
    pub fn from_reader<R: BufRead>(mut reader: R) -> io::Result<Self> {
        if reader.fill_buf()?.starts_with(&GZIP_MAGIC) {
            parse(BufReader::new(MultiGzDecoder::new(reader)))
        } else {
            parse(reader)
        }
    }

    pub fn from_bytes(bytes: &[u8]) -> io::Result<Self> {
        Self::from_reader(bytes)
    }

    pub fn from_path<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        Self::from_reader(BufReader::with_capacity(1 << 20, File::open(path)?))
    }

    pub fn total_len(&self) -> u64 {
        self.seqs.iter().map(|s| s.codes.len() as u64).sum()
    }

    /// Keeps only the requested regions, each `name` or `name:start-end`
    /// (1-based, inclusive, `k`/`m`/`g` suffixes and thousands separators allowed).
    pub fn select(&self, regions: &[String]) -> Result<Self, String> {
        let seqs = regions
            .iter()
            .map(|region| {
                let whole = || self.seqs.iter().find(|s| s.name == *region);
                if let Some(seq) = whole() {
                    return Ok(seq.clone());
                }
                let invalid =
                    || format!("invalid region '{region}' (expected name or name:start-end)");
                let (name, span) = region.rsplit_once(':').ok_or_else(invalid)?;
                let seq = self
                    .seqs
                    .iter()
                    .find(|s| s.name == name)
                    .ok_or_else(|| format!("sequence '{name}' not found"))?;
                let (start, end) = span.split_once('-').ok_or_else(invalid)?;
                let start = parse_bp(start).ok_or_else(invalid)?.max(1) as usize;
                let end = (parse_bp(end).ok_or_else(invalid)? as usize).min(seq.codes.len());
                if start > end {
                    return Err(format!("region '{region}' is empty"));
                }
                Ok(Sequence {
                    name: region.clone(),
                    codes: seq.codes[start - 1..end].to_vec(),
                })
            })
            .collect::<Result<_, _>>()?;
        Ok(Self { seqs })
    }
}

/// Parses a base-pair quantity such as `1500`, `1,500`, `1.5k`, `100kb`, `2M`, `inf`.
pub fn parse_bp(text: &str) -> Option<u64> {
    let text = text.trim().replace([',', '_'], "").to_ascii_lowercase();
    if matches!(text.as_str(), "inf" | "infinity" | "max" | "*") {
        return Some(u64::MAX);
    }
    let text = text
        .strip_suffix("bp")
        .or_else(|| text.strip_suffix('b'))
        .unwrap_or(&text);
    let (number, scale) = match text.as_bytes().last()? {
        b'k' => (&text[..text.len() - 1], 1e3),
        b'm' => (&text[..text.len() - 1], 1e6),
        b'g' => (&text[..text.len() - 1], 1e9),
        _ => (text, 1.0),
    };
    let value = number.parse::<f64>().ok()? * scale;
    (value.is_finite() && value >= 0.0).then_some(value.round() as u64)
}

fn parse<R: BufRead>(mut reader: R) -> io::Result<Genome> {
    let mut seqs: Vec<Sequence> = Vec::new();
    let mut line = Vec::with_capacity(256);
    while reader.read_until(b'\n', &mut line)? != 0 {
        if let Some(header) = line.strip_prefix(b">") {
            let name = String::from_utf8_lossy(header)
                .split_whitespace()
                .next()
                .map_or_else(|| format!("seq{}", seqs.len() + 1), str::to_owned);
            seqs.push(Sequence {
                name,
                codes: Vec::new(),
            });
        } else if line.first().is_some_and(|&b| b != b';') {
            if seqs.is_empty() {
                seqs.push(Sequence {
                    name: "seq1".to_owned(),
                    codes: Vec::new(),
                });
            }
            let codes = &mut seqs.last_mut().expect("a record is open").codes;
            codes.extend(
                line.iter()
                    .map(|&b| CODES[b as usize])
                    .filter(|&c| c != SKIP),
            );
        }
        line.clear();
    }
    seqs.retain(|s| !s.codes.is_empty());
    Ok(Genome { seqs })
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::{write::GzEncoder, Compression};
    use std::io::Write;

    const FASTA: &str = ">chrA description here\nACGT\nacgu\r\n>empty\n>chrB\nNRY-*12\n\nTT\n";

    #[test]
    fn parses_names_codes_and_ambiguity() {
        let genome = Genome::from_bytes(FASTA.as_bytes()).unwrap();
        assert_eq!(genome.seqs.len(), 2);
        assert_eq!(genome.seqs[0].name, "chrA");
        assert_eq!(genome.seqs[0].codes, [0, 1, 2, 3, 0, 1, 2, 3]);
        assert_eq!(genome.seqs[1].codes, [N, N, N, 3, 3]);
        assert_eq!(genome.total_len(), 13);
    }

    #[test]
    fn gzip_is_detected() {
        let mut encoder = GzEncoder::new(Vec::new(), Compression::fast());
        encoder.write_all(FASTA.as_bytes()).unwrap();
        let gz = encoder.finish().unwrap();
        assert_eq!(
            Genome::from_bytes(&gz).unwrap(),
            Genome::from_bytes(FASTA.as_bytes()).unwrap()
        );
    }

    #[test]
    fn headerless_text_is_one_sequence() {
        let genome = Genome::from_bytes(b"ACGT\nAC").unwrap();
        assert_eq!(genome.seqs[0].name, "seq1");
        assert_eq!(genome.seqs[0].codes.len(), 6);
    }

    #[test]
    fn reverse_complement_keeps_unknowns() {
        let seq = Sequence {
            name: String::new(),
            codes: vec![0, 1, N, 3],
        };
        assert_eq!(seq.reverse_complement(), [0, N, 2, 3]);
    }

    #[test]
    fn regions_and_quantities() {
        let genome = Genome::from_bytes(FASTA.as_bytes()).unwrap();
        let picked = genome.select(&["chrA:2-3".into(), "chrB".into()]).unwrap();
        assert_eq!(picked.seqs[0].codes, [1, 2]);
        assert_eq!(picked.seqs[1].codes.len(), 5);
        assert!(genome.select(&["nope".into()]).is_err());
        assert_eq!(parse_bp("1.5k"), Some(1500));
        assert_eq!(parse_bp("100kb"), Some(100_000));
        assert_eq!(parse_bp("2M"), Some(2_000_000));
        assert_eq!(parse_bp("inf"), Some(u64::MAX));
        assert_eq!(parse_bp("x"), None);
    }
}
