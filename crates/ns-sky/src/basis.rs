//! The few spectra that carry the diffuse light.
//!
//! Light adds linearly, so a pixel holds the sum of flux * weight on K node
//! spectra taken from the stellar colour locus. A source is split between the two
//! nodes that bracket its BP-RP, such that its G flux and its BP/RP ratio are kept.
//! Weights are never negative, hence neither is any intensity.
//!
//! The offset of a source from the locus is dropped on purpose. G is almost a
//! combination of BP and RP, so 0.02 mag of offset bends a spectrum by 10 %; for
//! faint sources that offset is neighbours' light in the BP and RP windows,
//! which our map already counts at the neighbours.

use crate::{photometry::Band, sed::*, sedgrid::*};

/// BP-RP of the nodes.
pub const NODES: [f64; 12] = [-0.5, -0.2, 0.0, 0.3, 0.6, 0.9, 1.2, 1.5, 1.9, 2.4, 3.1, 4.5];
pub const K: usize = NODES.len();

pub struct Basis {
    /// K rows of N_NU, each with <row>_G = 1
    pub rows: Vec<f64>,
    /// (BP, RP) means of the rows
    bands: [[f64; 2]; K],
}

impl Basis {
    pub fn new(grid: &SedGrid, w: &BandWeights) -> Self {
        let mut rows = vec![];
        for c in NODES {
            let (sed, fit) = grid.assign(c, grid.locus.at(c));
            assert_eq!(fit, Fit::Exact, "no spectrum on the locus at BP-RP = {c}");
            let s = &grid.shapes[(sed as usize - FIRST_GRID_SED) * N_NU..][..N_NU];
            let s: Vec<f64> = s.iter().map(|v| *v as f64).collect();
            let g = w.mean(Band::G, &s);
            rows.extend(s.iter().map(|v| v / g));
        }
        let bands: [[f64; 2]; K] = std::array::from_fn(|k| [Band::Bp, Band::Rp].map(|b| w.mean(b, &rows[k * N_NU..(k + 1) * N_NU])));
        assert!(bands.windows(2).all(|p| p[1][0] / p[1][1] < p[0][0] / p[0][1]), "nodes are not ordered in colour: {bands:?}");
        Self { rows, bands }
    }

    /// Weights of a shape with band means (BP, RP) relative to G. Bluer or
    /// redder than all nodes: the end node alone.
    pub fn split(&self, bp: f64, rp: f64) -> [f64; K] {
        assert!(bp > 0.0 && rp > 0.0, "band means {bp} {rp}");
        let q = bp / rp;
        let ratio = |k: usize| self.bands[k][0] / self.bands[k][1];
        let mut c = [0.0; K];
        if q >= ratio(0) {
            c[0] = 1.0;
        } else if q <= ratio(K - 1) {
            c[K - 1] = 1.0;
        } else {
            let k = (0..K - 1).find(|k| q > ratio(k + 1)).expect("ratios bracket q");
            let e = |k: usize| self.bands[k][0] - q * self.bands[k][1];
            c[k + 1] = e(k) / (e(k) - e(k + 1));
            c[k] = 1.0 - c[k + 1];
        }
        c
    }

    pub fn expand(&self, c: &[f64; K]) -> Vec<f64> {
        (0..N_NU).map(|i| (0..K).map(|k| c[k] * self.rows[k * N_NU + i]).sum()).collect()
    }
}
