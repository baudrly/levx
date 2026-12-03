//! Multi-resolution pairwise Levenshtein distances along chromosomes.
//!
//! A genome is sampled on a regular grid; every pair of grid points is compared
//! with a window whose length depends on how far apart the two loci are.
//! Distances are computed with a multi-word, multi-lane Myers bit-vector kernel.

pub mod colormap;
pub mod engine;
pub mod export;
pub mod fold;
pub mod myers;
pub mod period;
pub mod seq;
pub mod stats;
pub mod synth;

pub use engine::{Engine, Matrix, MatrixView, Params, Scratch, Segment, Tier, MISSING};
pub use seq::{Genome, Sequence};
