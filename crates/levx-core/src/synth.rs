//! Deterministic synthetic genomes with planted repeat structure, for demos and tests.

use crate::seq::{Genome, Sequence, N};
use std::f64::consts::TAU;
use std::ops::Range;

/// xorshift64* generator seeded through splitmix64.
pub struct Rng(u64);

impl Rng {
    pub fn new(seed: u64) -> Self {
        let mut z = seed.wrapping_add(0x9e37_79b9_7f4a_7c15);
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        Self((z ^ (z >> 31)) | 1)
    }

    pub fn bits(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }

    /// Uniform integer in `0..bound`.
    pub fn below(&mut self, bound: u64) -> u64 {
        ((self.bits() >> 32) * bound) >> 32
    }

    /// Uniform float in `[0, 1)`.
    pub fn unit(&mut self) -> f64 {
        (self.bits() >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// Units in the planted megasatellite.
pub const MEGASATELLITE_COPIES: usize = 8;

/// A planted element, in 0-based half-open coordinates.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Feature {
    pub kind: &'static str,
    pub chrom: usize,
    pub span: Range<usize>,
}

struct Builder {
    rng: Rng,
    seqs: Vec<Vec<u8>>,
    features: Vec<Feature>,
}

impl Builder {
    fn span(&self, chrom: usize, from: f64, len: f64) -> Range<usize> {
        let total = self.seqs[chrom].len() as f64;
        let start = (from * total) as usize;
        start..(start + ((len * total) as usize).max(1)).min(self.seqs[chrom].len())
    }

    /// Copy of `source` with substitutions at `rate` and a tenth as many indels.
    fn diverged(&mut self, source: &[u8], rate: f64) -> Vec<u8> {
        let mut copy = Vec::with_capacity(source.len());
        for &base in source {
            let roll = self.rng.unit();
            if roll < rate {
                copy.push(self.rng.below(4) as u8);
            } else if roll < rate * 1.05 {
                copy.extend([base, self.rng.below(4) as u8]);
            } else if roll >= rate * 1.1 {
                copy.push(base);
            }
        }
        copy
    }

    /// Overwrites `span` with `content`, cycling it when shorter than the span.
    fn plant(&mut self, kind: &'static str, chrom: usize, span: Range<usize>, content: &[u8]) {
        let target = &mut self.seqs[chrom][span.clone()];
        for (dst, &src) in target.iter_mut().zip(content.iter().cycle()) {
            *dst = src;
        }
        self.features.push(Feature { kind, chrom, span });
    }

    fn reverse_complement(codes: &[u8]) -> Vec<u8> {
        Sequence {
            name: String::new(),
            codes: codes.to_vec(),
        }
        .reverse_complement()
    }

    /// Tandem array of copies of `monomer`, each diverged at `rate`.
    fn tandem(
        &mut self,
        kind: &'static str,
        chrom: usize,
        span: Range<usize>,
        monomer: &[u8],
        rate: f64,
    ) {
        let mut array = Vec::with_capacity(span.len() + monomer.len());
        while array.len() < span.len() {
            let unit = self.diverged(monomer, rate);
            array.extend(unit);
        }
        self.plant(kind, chrom, span, &array);
    }

    fn dispersed(&mut self, chrom: usize, element: &[u8], copies: usize) {
        for _ in 0..copies {
            let rate = 0.03 + 0.15 * self.rng.unit();
            let mut copy = self.diverged(element, rate);
            if self.rng.below(3) == 0 {
                copy = Self::reverse_complement(&copy);
            }
            let room = self.seqs[chrom].len().saturating_sub(copy.len()).max(1) as u64;
            let start = self.rng.below(room) as usize;
            let end = (start + copy.len()).min(self.seqs[chrom].len());
            self.plant("dispersed", chrom, start..end, &copy);
        }
    }
}

/// Generates `chromosomes` sequences totalling about `total_len` bp: a random
/// background with drifting GC content carrying a satellite array, a megasatellite
/// (eight long tandem units), a microsatellite, direct and inverted segmental duplications, a dispersed
/// repeat family, an assembly gap, and inter-chromosomal copies.
pub fn synthesize(total_len: usize, chromosomes: usize, seed: u64) -> (Genome, Vec<Feature>) {
    let chromosomes = chromosomes.max(1);
    let weights: Vec<f64> = (0..chromosomes).map(|c| 0.7f64.powi(c as i32)).collect();
    let scale = total_len as f64 / weights.iter().sum::<f64>();
    let mut rng = Rng::new(seed);
    let seqs = weights
        .iter()
        .map(|w| {
            let len = ((w * scale) as usize).max(1);
            let (phase, waves) = (rng.unit() * TAU, 1.5 + 2.0 * rng.unit());
            (0..len)
                .map(|i| {
                    let gc = 0.46 + 0.14 * (phase + waves * TAU * i as f64 / len as f64).sin();
                    let pick = rng.below(2) as u8;
                    if rng.unit() < gc {
                        1 + pick
                    } else {
                        3 * pick
                    }
                })
                .collect()
        })
        .collect();
    let mut b = Builder {
        rng,
        seqs,
        features: Vec::new(),
    };

    let unit = (b.seqs[0].len() / 2_500).clamp(24, 171);
    let monomer: Vec<u8> = (0..unit).map(|_| b.rng.below(4) as u8).collect();
    let element_span = b.span(0, 0.05, 1.0 / 160.0);
    let element = b.seqs[0][element_span].to_vec();

    let source = b.span(0, 0.10, 0.06);
    let duplicated = b.seqs[0][source.clone()].to_vec();
    b.features.push(Feature {
        kind: "duplication source",
        chrom: 0,
        span: source,
    });
    let copy = b.diverged(&duplicated, 0.04);
    b.plant("direct duplication", 0, b.span(0, 0.70, 0.06), &copy);

    let source = b.span(0, 0.22, 0.04);
    let inverted = Builder::reverse_complement(&b.seqs[0][source.clone()]);
    b.features.push(Feature {
        kind: "inversion source",
        chrom: 0,
        span: source,
    });
    let copy = b.diverged(&inverted, 0.03);
    b.plant("inverted duplication", 0, b.span(0, 0.84, 0.04), &copy);

    b.plant("gap", 0, b.span(0, 0.33, 0.012), &[N]);
    b.plant("microsatellite", 0, b.span(0, 0.60, 0.015), &[1, 0]);
    b.tandem("satellite", 0, b.span(0, 0.42, 0.08), &monomer, 0.02);
    let array = b.span(0, 0.52, 0.06);
    let unit: Vec<u8> = (0..array.len() / MEGASATELLITE_COPIES)
        .map(|_| b.rng.below(4) as u8)
        .collect();
    b.tandem("megasatellite", 0, array, &unit, 0.05);
    b.dispersed(0, &element, 14);

    for chrom in 1..chromosomes {
        let copy = b.diverged(&duplicated, 0.06);
        let start = b.span(chrom, 0.25, 0.0).start;
        let end = (start + copy.len()).min(b.seqs[chrom].len());
        b.plant("inter-chromosomal duplication", chrom, start..end, &copy);
        b.tandem(
            "satellite",
            chrom,
            b.span(chrom, 0.52, 0.09),
            &monomer,
            0.02,
        );
        b.dispersed(chrom, &element, 8);
    }

    let seqs = b
        .seqs
        .into_iter()
        .enumerate()
        .map(|(c, codes)| Sequence {
            name: format!("chr{}", c + 1),
            codes,
        })
        .collect();
    b.features.sort_by_key(|f| (f.chrom, f.span.start));
    (Genome { seqs }, b.features)
}

/// Serialises a genome as FASTA with 80-column lines.
pub fn to_fasta(genome: &Genome) -> Vec<u8> {
    let mut out = Vec::with_capacity(genome.total_len() as usize * 82 / 80 + 64);
    for seq in &genome.seqs {
        out.push(b'>');
        out.extend_from_slice(seq.name.as_bytes());
        for line in seq.codes.chunks(80) {
            out.push(b'\n');
            out.extend(line.iter().map(|&c| b"ACGTN"[c as usize]));
        }
        out.push(b'\n');
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn deterministic_and_roundtrips_through_fasta() {
        let (genome, features) = synthesize(60_000, 3, 42);
        assert_eq!(genome, synthesize(60_000, 3, 42).0);
        assert_ne!(genome, synthesize(60_000, 3, 43).0);
        assert_eq!(genome.seqs.len(), 3);
        assert!(genome.total_len().abs_diff(60_000) < 10);
        assert_eq!(Genome::from_bytes(&to_fasta(&genome)).unwrap(), genome);
        for kind in [
            "satellite",
            "gap",
            "direct duplication",
            "inverted duplication",
            "dispersed",
        ] {
            assert!(features.iter().any(|f| f.kind == kind), "{kind} is planted");
        }
        assert!(features
            .iter()
            .all(|f| f.span.end <= genome.seqs[f.chrom].codes.len()));
    }

    #[test]
    fn rng_ranges() {
        let mut rng = Rng::new(1);
        assert!((0..1000).all(|_| rng.below(7) < 7 && (0.0..1.0).contains(&rng.unit())));
    }
}
