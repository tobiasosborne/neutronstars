//! The emergent field of one frequency on a tensor grid of (|cos theta_kB|, mu).
//!
//! Opacities and mode vectors of a ray depend on its angle to B, the path on mu, and the scattering source on
//! the azimuth psi about B through 1, cos psi and cos 2 psi only (see `LineSys::load`).
//! The transfer equation is linear, so for any ray, whatever the field inclination,
//!   I_j = I0_j(c, mu) + cos psi I1_j(c, mu) + cos 2psi I2_j(c, mu)   exactly (rt.azimuthal-parts).
//! The three parts exist for every pair (c, mu), also for pairs that no ray realises: a full tensor grid with
//! the narrow beam along B always at c = 1.
//!
//! For a finite column the parts are those over a black base at the base temperature. With reflectivities
//! R_kl (l incident, k reflected), the deficit D_l = B/2 - I_l(down) along the specular partner of the ray and
//! the transmission t_jk of the column (`Depth`),
//!   I_j = I_j(black) - sum_k t_jk sum_l R_kl D_l,
//! because emissivity and reflectivity of the base add up to one.
use crate::lines::{Chunk, LineSet};
use crate::quad::P;
use crate::simd::{L, Num, V};
use crate::transfer::*;
use std::f64::consts::PI;

/// Extinction of the whole column along B-angle c for a vertical path; a ray of cosine mu sees 1/mu times it.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Depth {
    /// [X, O] above and below the vacuum resonance (all above when there is none in the column)
    pub above: [f64; 2],
    pub below: [f64; 2],
    /// -mu ln P_jump; 0 without a resonance
    pub jump: f64,
}
impl Depth {
    /// t[j][j']: part of the mode-j' intensity entering at the base that leaves the top in mode j.
    #[inline]
    pub fn transmission(&self, mu: f64) -> [[f64; 2]; 2] {
        let p = if self.jump == 0.0 { 1.0 } else { (-self.jump / mu).exp() };
        let m = [[p, 1.0 - p], [1.0 - p, p]];
        let mut t = [[0.0; 2]; 2];
        for j in 0..2 {
            for k in 0..2 {
                t[j][k] = m[j][k] * (-(self.above[j] + self.below[k]) / mu).exp();
            }
        }
        t
    }
}

#[derive(Clone, Debug, Default)]
pub struct Parts {
    /// [ic * nmu + im][part][mode]: intensity leaving the top, over a black base if the column is finite
    pub up: Vec<[[f64; 2]; 3]>,
    /// the same for B/2 minus the intensity arriving at the base (finite columns only)
    pub deficit: Vec<[[f64; 2]; 3]>,
    /// [ic], finite columns only
    pub depth: Vec<Depth>,
    /// B_nu/2 at the base temperature
    pub base: f64,
}

impl<S: Num> NuSystem<S> {
    /// Azimuthal parts of the solution for all c = |cos theta_kB| in `cs` and mu in `mus`.
    pub fn parts(&self, col: &Column, cs: &[f64], mus: &[f64]) -> Parts {
        assert!(cs.iter().all(|c| (0.0..=1.0).contains(c)), "parts: |cos theta_kB| outside [0, 1]: {cs:?}");
        assert!(mus.iter().all(|m| *m > 0.0 && *m <= 1.0), "parts: mu outside (0, 1]: {mus:?}");
        unsafe { self.parts_impl(col, cs, mus) }
    }
    #[target_feature(enable = "avx2,fma")]
    fn parts_impl(&self, col: &Column, cs: &[f64], mus: &[f64]) -> Parts {
        let n = &self.n;
        let nq = n.nq;
        let resp = n.responses(col);
        let x1 = [self.x1.clone(), vec![], vec![]];
        let cx = self.coupled(&self.x);
        let split: [Vec<[f64; 6]>; 3] = [
            cx.iter().map(|c| [c[0], c[1], c[2], 0.0, 0.0, 0.0]).collect(),
            cx.iter().map(|c| [0.0, 0.0, 0.0, 0.0, c[4], c[5]]).collect(),
            cx.iter().map(|c| [0.0, 0.0, 0.0, c[3], 0.0, 0.0]).collect(),
        ];
        let np = if self.main.lines.ncomp == 6 { 3 } else { 1 };
        let finite = !self.diffusive;
        let bb = n.bh[nq - 1];
        let mut out = Parts { up: vec![[[0.0; 2]; 3]; cs.len() * mus.len()], base: bb, ..Parts::default() };
        if finite {
            out.deficit = out.up.clone();
        }
        let one = V::set(1.0);
        let chunks: Vec<Chunk> = mus.iter().map(|&m| Chunk { col: 0, mu: V::set(m), w: V::default(), y1: one, y2: one }).collect();
        let mut b = vec![V::default(); 2 * nq];
        for (g, cc) in cs.chunks(L).enumerate() {
            let c: [f64; L] = std::array::from_fn(|i| cc[i.min(cc.len() - 1)]);
            // one group of columns at a time stays in the second-level cache
            let set = LineSet { cols: vec![V(c)], chunks: chunks.clone(), ncomp: self.main.lines.ncomp };
            let sys = LineSys::new(n, &resp, col, set, Some(&x1)).0;
            for im in 0..mus.len() {
                for p in 0..np {
                    let ib = [0, 1].map(|j| match (p, finite) {
                        (0, false) => self.diffusion(sys.chi[j * nq + nq - 1], V::set(mus[im])),
                        (0, true) => V::set(bb),
                        _ => V::default(),
                    });
                    sys.load(n, im, &split[p], p == 0, &mut b);
                    sys.solve(n, im, &mut b, ib, None);
                    for i in 0..cc.len() {
                        let k = (g * L + i) * mus.len() + im;
                        let y = [2.0 * b[0].0[i], 2.0 * b[nq].0[i]];
                        out.up[k][p] = match &n.res_above {
                            Some(r) => r.mix(c[i], mus[im], n.opts.conversion, y),
                            None => y,
                        };
                        if finite {
                            // B/2 - (2 u - I_up); I_up = B/2 in the first part and 0 in the others
                            let s = if p == 0 { 2.0 * bb } else { 0.0 };
                            out.deficit[k][p] = [s - 2.0 * b[nq - 1].0[i], s - 2.0 * b[2 * nq - 1].0[i]];
                        }
                    }
                }
            }
            if finite {
                out.depth.extend((0..cc.len()).map(|i| {
                    let mut d = Depth::default();
                    let cut = n.split.map_or(nq, |k| k * P + 1);
                    for j in 0..2 {
                        for q in 0..nq {
                            let t = sys.chi[j * nq + q].0[i] * n.mass[q];
                            if q < cut && n.res_above.is_none() { d.above[j] += t } else { d.below[j] += t }
                        }
                    }
                    if let Some(r) = n.res_above.or(n.resonance().filter(|_| n.split.is_some())) {
                        d.jump = 0.5 * PI * r.gamma_mu(c[i], n.opts.conversion);
                    }
                    d
                }));
            }
        }
        out
    }
}
