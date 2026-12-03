//! Three-dimensional "fold" of the genome: a chain of grid points in which loci
//! with similar sequence are pulled together.
//!
//! Loci form a graph with unit-length backbone edges between neighbours and short
//! edges between repeats. Shortest-path lengths on that graph are embedded with
//! landmark multidimensional scaling, taking spatial distance to grow as the
//! square root of path length, as it does along an ideal polymer chain. The
//! result seeds a short elastic relaxation that restores even spacing along the
//! chain and rounds the loops closed by repeats.

use crate::engine::{Engine, MatrixView, Segment, MISSING};
use crate::stats::Background;
use std::cmp::Reverse;
use std::collections::BinaryHeap;

/// Length of the virtual edge joining consecutive sequences, in backbone steps.
const CHROMOSOME_LINK: f32 = 12.0;
/// Repeat contacts kept per grid point, strongest first.
const CONTACTS_PER_POINT: usize = 6;
const POWER_ITERATIONS: usize = 200;
/// Rest length of a repeat contact, in backbone steps.
const CONTACT_LENGTH: f32 = 0.5;
const RELAXATION_SWEEPS: usize = 400;
/// Chain springs as `(span in backbone steps, stiffness)`: the first keeps
/// neighbours evenly spaced, the longer ones resist bending.
const CHAIN_SPRINGS: [(usize, f32); 4] = [(1, 1.0), (2, 0.5), (4, 0.25), (16, 0.12)];
const DIMENSIONS: usize = 3;

struct Graph {
    offsets: Vec<u32>,
    edges: Vec<(u32, f32)>,
}

impl Graph {
    fn new(n: usize, links: &[(u32, u32, f32)]) -> Self {
        let mut offsets = vec![0u32; n + 1];
        for &(a, b, _) in links {
            offsets[a as usize + 1] += 1;
            offsets[b as usize + 1] += 1;
        }
        for i in 0..n {
            offsets[i + 1] += offsets[i];
        }
        let mut cursor = offsets.clone();
        let mut edges = vec![(0, 0.0); 2 * links.len()];
        for &(a, b, length) in links {
            for (from, to) in [(a, b), (b, a)] {
                edges[cursor[from as usize] as usize] = (to, length);
                cursor[from as usize] += 1;
            }
        }
        Self { offsets, edges }
    }

    /// Dijkstra shortest-path lengths from `source` to every node.
    fn distances(&self, source: usize, out: &mut [f32]) {
        out.fill(f32::INFINITY);
        out[source] = 0.0;
        let mut queue = BinaryHeap::from([Reverse((0u32, source as u32))]);
        while let Some(Reverse((bits, node))) = queue.pop() {
            let reached = f32::from_bits(bits);
            if reached > out[node as usize] {
                continue;
            }
            let span =
                self.offsets[node as usize] as usize..self.offsets[node as usize + 1] as usize;
            for &(next, length) in &self.edges[span] {
                let candidate = reached + length;
                if candidate < out[next as usize] {
                    out[next as usize] = candidate;
                    queue.push(Reverse((candidate.to_bits(), next)));
                }
            }
        }
    }
}

/// The strongest repeat contacts as `(similarity, i, j)`.
fn contacts(engine: &Engine, matrix: MatrixView, background: &Background) -> Vec<(f32, u32, u32)> {
    let n = matrix.n;
    let budget = CONTACTS_PER_POINT * n;
    let both = engine.params().both_strands;
    let mut contacts: Vec<(f32, u32, u32)> = Vec::new();
    let keep_strongest = |contacts: &mut Vec<(f32, u32, u32)>| {
        if contacts.len() > budget {
            contacts.select_nth_unstable_by(budget, |a, b| b.0.total_cmp(&a.0));
            contacts.truncate(budget);
        }
    };
    for i in 0..n {
        for Segment { class, js, .. } in engine.segments(i) {
            for j in js {
                let best = matrix
                    .at(i, j)
                    .min(if both { matrix.at(j, i) } else { MISSING });
                if j - i > 1 && background.repeat(class, best).is_some() {
                    contacts.push((background.corrected(class, best), i as u32, j as u32));
                }
            }
        }
        if contacts.len() > 4 * budget {
            keep_strongest(&mut contacts);
        }
    }
    keep_strongest(&mut contacts);

    contacts
}

/// Graph links: unit backbone edges, long edges joining consecutive sequences,
/// and contacts that shorten with similarity.
fn links(engine: &Engine, n: usize, contacts: &[(f32, u32, u32)]) -> Vec<(u32, u32, f32)> {
    let mut links: Vec<(u32, u32, f32)> = (1..n as u32).map(|i| (i - 1, i, 1.0)).collect();
    for range in &engine.ranges()[1..] {
        if (1..n).contains(&range.start) {
            links[range.start - 1].2 = CHROMOSOME_LINK;
        }
    }
    links.extend(
        contacts
            .iter()
            .map(|&(similarity, i, j)| (i, j, 0.25 + 2.0 * (1.0 - similarity))),
    );
    links
}

/// Relaxes `coords` (xyz triples) as an elastic chain: every spring is pulled
/// towards its rest length in turn, for a fixed number of sweeps.
fn relax(engine: &Engine, contacts: &[(f32, u32, u32)], coords: &mut [f32]) {
    let mut springs: Vec<(usize, usize, f32, f32)> = Vec::new();
    for range in engine.ranges() {
        for (span, stiffness) in CHAIN_SPRINGS {
            springs.extend(
                (range.start + span..range.end).map(|j| (j - span, j, span as f32, stiffness)),
            );
        }
    }
    let backbone = springs.iter().filter(|s| s.2 == 1.0);
    let length = |&(a, b, ..): &(usize, usize, f32, f32)| {
        (0..DIMENSIONS)
            .map(|d| (coords[3 * a + d] - coords[3 * b + d]).powi(2))
            .sum::<f32>()
            .sqrt()
    };
    let mean = backbone.clone().map(length).sum::<f32>() / backbone.count().max(1) as f32;
    if mean > 0.0 {
        coords.iter_mut().for_each(|x| *x /= mean);
    }
    springs.extend(
        contacts
            .iter()
            .map(|&(_, i, j)| (i as usize, j as usize, CONTACT_LENGTH, 1.0)),
    );
    for _ in 0..RELAXATION_SWEEPS {
        for &(a, b, rest, stiffness) in &springs {
            let delta: [f32; DIMENSIONS] =
                std::array::from_fn(|d| coords[3 * b + d] - coords[3 * a + d]);
            let length = delta.iter().map(|x| x * x).sum::<f32>().sqrt().max(1e-6);
            let shift = 0.5 * stiffness * (length - rest) / length;
            for (d, x) in delta.iter().enumerate() {
                coords[3 * a + d] += shift * x;
                coords[3 * b + d] -= shift * x;
            }
        }
    }
}

/// Top eigenpairs of the symmetric matrix `b` (row-major, `l × l`) by
/// orthogonal iteration. Returns `(eigenvalues, eigenvectors)`.
fn top_eigenpairs(b: &[f64], l: usize) -> ([f64; DIMENSIONS], [Vec<f64>; DIMENSIONS]) {
    let mut vectors: [Vec<f64>; DIMENSIONS] = std::array::from_fn(|d| {
        (0..l)
            .map(|i| ((i * (d + 1)) as f64 * 0.37 + d as f64).sin() + 0.01 * (i % (d + 2)) as f64)
            .collect()
    });
    let mut values = [0.0; DIMENSIONS];
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
    let mut product = vec![0.0; l];
    for _ in 0..POWER_ITERATIONS {
        for d in 0..DIMENSIONS {
            for (out, row) in product.iter_mut().zip(b.chunks_exact(l)) {
                *out = dot(row, &vectors[d]);
            }
            let (done, rest) = vectors.split_at_mut(d);
            for previous in done.iter() {
                let overlap = dot(&product, previous);
                product
                    .iter_mut()
                    .zip(previous)
                    .for_each(|(p, v)| *p -= overlap * v);
            }
            values[d] = dot(&product, &product).sqrt();
            let scale = if values[d] > 0.0 {
                1.0 / values[d]
            } else {
                0.0
            };
            rest[0]
                .iter_mut()
                .zip(&product)
                .for_each(|(v, p)| *v = p * scale);
        }
    }
    (values, vectors)
}

/// Embeds every grid point in 3-D. Returns flat `[x, y, z]` triples, centred and
/// scaled to unit root-mean-square radius. `landmarks` trades accuracy for time.
pub fn fold(
    engine: &Engine,
    matrix: MatrixView,
    background: &Background,
    landmarks: usize,
) -> Vec<f32> {
    let n = matrix.n;
    let contacts = contacts(engine, matrix, background);
    let graph = Graph::new(n, &links(engine, n, &contacts));
    let l = landmarks.clamp(DIMENSIONS + 1, n);
    // Squared target distance (the path length) from each landmark to every point.
    let mut squared = vec![0f32; l * n];
    for (k, row) in squared.chunks_exact_mut(n).enumerate() {
        graph.distances(k * n / l, row);
    }
    // Double-centre the landmark × landmark block.
    let at = |a: usize, b: usize| squared[a * n + b * n / l] as f64;
    let means: Vec<f64> = (0..l)
        .map(|a| (0..l).map(|b| at(a, b)).sum::<f64>() / l as f64)
        .collect();
    let grand = means.iter().sum::<f64>() / l as f64;
    let centred: Vec<f64> = (0..l * l)
        .map(|k| -0.5 * (at(k / l, k % l) - means[k / l] - means[k % l] + grand))
        .collect();
    let (values, vectors) = top_eigenpairs(&centred, l);

    // Triangulate every point from its distances to the landmarks.
    let mut coords = vec![0f32; DIMENSIONS * n];
    for (d, (value, vector)) in values.iter().zip(&vectors).enumerate() {
        let scale = if *value > 0.0 {
            -0.5 / value.sqrt()
        } else {
            0.0
        };
        for (p, point) in coords.chunks_exact_mut(DIMENSIONS).enumerate() {
            let projection: f64 = (0..l)
                .map(|a| vector[a] * (squared[a * n + p] as f64 - means[a]))
                .sum();
            point[d] = (scale * projection) as f32;
        }
    }
    relax(engine, &contacts, &mut coords);
    let mut centre = [0f64; DIMENSIONS];
    for point in coords.chunks_exact(DIMENSIONS) {
        centre
            .iter_mut()
            .zip(point)
            .for_each(|(c, &x)| *c += x as f64 / n as f64);
    }
    let mut radius = 0f64;
    for point in coords.chunks_exact_mut(DIMENSIONS) {
        point
            .iter_mut()
            .zip(&centre)
            .for_each(|(x, c)| *x -= *c as f32);
        radius += point.iter().map(|&x| (x as f64).powi(2)).sum::<f64>() / n as f64;
    }
    let scale = if radius > 0.0 {
        (1.0 / radius.sqrt()) as f32
    } else {
        1.0
    };
    coords.iter_mut().for_each(|x| *x *= scale);
    coords
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::{Matrix, Params};
    use crate::synth::synthesize;

    #[test]
    fn eigenpairs_of_a_known_matrix() {
        // diag(5, 3, 2, 1) rotated in the first two coordinates.
        let (c, s) = (0.6, 0.8);
        let mut b = vec![0.0; 16];
        b[0] = 5.0 * c * c + 3.0 * s * s;
        b[1] = (5.0 - 3.0) * c * s;
        b[4] = b[1];
        b[5] = 5.0 * s * s + 3.0 * c * c;
        b[10] = 2.0;
        b[15] = 1.0;
        let (values, vectors) = top_eigenpairs(&b, 4);
        for (got, want) in values.iter().zip([5.0, 3.0, 2.0]) {
            assert!((got - want).abs() < 1e-9, "{values:?}");
        }
        assert!((vectors[0][0].abs() - c).abs() < 1e-6 && (vectors[0][1].abs() - s).abs() < 1e-6);
    }

    #[test]
    fn duplicated_loci_fold_together() {
        let (genome, _) = synthesize(150_000, 1, 4);
        let engine = Engine::new(
            genome,
            Params {
                local: true,
                ..Params::auto(150_000, 500)
            },
        )
        .unwrap();
        let matrix = Matrix::compute(&engine);
        let view = matrix.view();
        let background = Background::new(&engine, view);
        let coords = fold(&engine, view, &background, 120);
        let n = view.n;
        assert_eq!(coords.len(), 3 * n);
        assert!(coords.iter().all(|x| x.is_finite()));
        let point = |fraction: f64| {
            let i = (fraction * n as f64) as usize;
            [coords[3 * i], coords[3 * i + 1], coords[3 * i + 2]]
        };
        let gap = |a: [f32; 3], b: [f32; 3]| {
            a.iter()
                .zip(b)
                .map(|(x, y)| (x - y).powi(2))
                .sum::<f32>()
                .sqrt()
        };
        // The duplication at 13 % / 73 % touches; an unrelated pair equally far apart does not.
        let touching = gap(point(0.13), point(0.73));
        let apart = gap(point(0.01), point(0.61));
        assert!(
            touching < 0.35 * apart,
            "touching {touching} vs apart {apart}"
        );
        let rms = (coords.iter().map(|x| x * x).sum::<f32>() / n as f32).sqrt();
        assert!((rms - 1.0).abs() < 1e-3);
    }
}
