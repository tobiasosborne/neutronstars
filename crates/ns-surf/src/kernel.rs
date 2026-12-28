//! The star as a linear operator: any local model, any temperature map.
//!
//! Write the local radiance as I(E, T, B, dir) = J(E, T, B, dir) B_E(T). The
//! visible surface is deposited once on a grid of magnetic colatitude c_j =
//! |cos theta_B|,
//!
//!   F_l(E) = sum_j sum_t W_t(T_j) G[l][t][j][E] B(E(1+z), T_j),  T_j = T_pole tau(c_j),
//!
//! so that T_pole and the whole temperature map stay free after the expensive
//! radiative transfer is done. F_l are the even Legendre moments in cos(zeta).
//! Even moments suffice for a magnetised surface too: reflection in the plane
//! of k and n gives J(-B; phi) = J(B; -phi), and a dipole star contains phi and
//! -phi with equal weight.

use crate::consts::*;
use crate::engine::*;
use crate::quad::gauss_on;
use crate::star::*;
use crate::tmap::MapKind;
use rayon::prelude::*;

/// Colatitude nodes, c = s^2 with s uniform: dense at the equator, where a
/// conduction map changes fastest.
pub const NC: usize = 40;

fn c_nodes() -> [f64; NC] {
    std::array::from_fn(|i| i as f64 / (NC - 1) as f64)
}

/// J at temperature `t` for all local frequencies `nu`:
/// `(nu, t, b, theta_bn, mu, phi_k, out)`.
pub trait SpectralModel: Sync {
    fn ratio(&self, nu: &[f64], t: f64, b: f64, theta_bn: f64, mu: f64, phi_k: f64, out: &mut [f64]);
    /// Temperatures at which J is tabulated; one entry if J does not depend on T.
    fn temperatures(&self) -> Vec<f64>;
    fn label(&self) -> String;
}

pub struct BlackbodySurface;
impl SpectralModel for BlackbodySurface {
    fn ratio(&self, _: &[f64], _: f64, _: f64, _: f64, _: f64, _: f64, out: &mut [f64]) {
        out.fill(1.0);
    }
    fn temperatures(&self) -> Vec<f64> {
        vec![1e6]
    }
    fn label(&self) -> String {
        "blackbody".into()
    }
}

#[derive(Clone)]
pub struct StarKernel {
    x: Vec<f64>,
    pre: Vec<f64>,
    ln_t: Vec<f64>,
    /// [l][t][j][e]
    pub g: Vec<f32>,
}

impl StarKernel {
    pub fn new(geom: &Geometry, b_pole: f64, nu_obs: &[f64], model: &dyn SpectralModel, n_mu: usize, n_phi: usize) -> StarKernel {
        let opz = geom.body.one_plus_z;
        let ne = nu_obs.len();
        let temps = model.temperatures();
        let nt = temps.len();
        assert!(nt == 1 || nt >= 4, "StarKernel: {nt} temperatures, need 1 or at least 4");
        assert!(temps.windows(2).all(|w| w[1] > w[0]), "StarKernel: temperatures must increase");
        let nu_loc: Vec<f64> = nu_obs.iter().map(|n| n * opz).collect();
        let s = c_nodes();
        let mut jobs = Vec::new();
        for (cz, wz) in gauss_on(L_EVEN, 0.0, 1.0) {
            for n in geom.disc(cz, n_mu, n_phi) {
                jobs.push((legendre_even(cz), wz, n));
            }
        }
        let size = L_EVEN * nt * NC * ne;
        let g = jobs
            .par_chunks(48)
            .map(|chunk| {
                let mut g = vec![0.0f64; size];
                let mut row = vec![0.0; ne];
                for (p, wz, n) in chunk {
                    let (i, w) = lagrange4(&s, n.cos_tb.abs().min(1.0).sqrt());
                    for (it, t) in temps.iter().enumerate() {
                        model.ratio(&nu_loc, *t, b_pole * n.b_rel, n.theta_bn, n.mu, n.phi_k, &mut row);
                        for l in 0..L_EVEN {
                            let f = wz * (4 * l + 1) as f64 * p[l] * n.w;
                            for q in 0..4 {
                                let o = &mut g[((l * nt + it) * NC + i + q) * ne..][..ne];
                                for (o, r) in o.iter_mut().zip(&row) {
                                    *o += f * w[q] * r;
                                }
                            }
                        }
                    }
                }
                g
            })
            .reduce_with(|mut a, b| {
                a.iter_mut().zip(&b).for_each(|(x, y)| *x += y);
                a
            })
            .unwrap();
        assert!(g.iter().all(|v| v.is_finite()), "StarKernel: non-finite radiance from {}", model.label());
        StarKernel {
            x: nu_obs.iter().map(|nu| H_PLANCK * nu * opz / K_B).collect(),
            pre: nu_obs.iter().map(|nu| 2.0 * H_PLANCK * nu.powi(3) / (C_LIGHT * C_LIGHT)).collect(),
            ln_t: temps.iter().map(|t| t.ln()).collect(),
            g: g.into_iter().map(|v| v as f32).collect(),
        }
    }
    pub fn n_nu(&self) -> usize {
        self.x.len()
    }

    /// self = sum_i w_i k_i, for interpolation in (1+z, ln B_pole). The local
    /// energies E(1+z) are linear in 1+z, so they interpolate exactly.
    pub fn combine(&mut self, parts: &[(f64, &StarKernel)]) {
        let ne = self.x.len();
        self.g.fill(0.0);
        self.x.fill(0.0);
        for (w, k) in parts {
            assert!(k.g.len() == self.g.len() && k.ln_t == self.ln_t && k.x.len() == ne, "combine: shapes differ");
            for (a, b) in self.x.iter_mut().zip(&k.x) {
                *a += w * b;
            }
        }
        // blocks that fit the first-level cache
        for a in (0..self.g.len()).step_by(4096) {
            let b = (a + 4096).min(self.g.len());
            let o = &mut self.g[a..b];
            for (w, k) in parts {
                axpy(*w as f32, &k.g[a..b], o);
            }
        }
    }

    /// Legendre moments of the flux at Earth, units (R_inf/d)^2.
    pub fn moments(&self, t_pole: f64, map: MapKind, a_dip: f64, out: &mut [f64]) {
        let (ne, nt) = (self.x.len(), self.ln_t.len());
        assert!(out.len() == L_EVEN * ne && t_pole > 0.0, "StarKernel::moments: {} outputs, T = {t_pole}", out.len());
        out.fill(0.0);
        let s = c_nodes();
        let mut planck = vec![0.0; ne];
        let mut row = vec![0.0f64; ne];
        for (j, s) in s.iter().enumerate() {
            let t = t_pole * map.t_rel(s * s, a_dip);
            planck_block(&self.x, &self.pre, 1.0 / t, &mut planck);
            let (i, w) = if nt == 1 {
                (0, [1.0, 0.0, 0.0, 0.0])
            } else {
                let lt = t.ln();
                assert!(
                    lt >= self.ln_t[0] - 1e-9 && lt <= self.ln_t[nt - 1] + 1e-9,
                    "StarKernel: T = {t:.4e} K outside the tabulated {:.3e}..{:.3e}",
                    self.ln_t[0].exp(),
                    self.ln_t[nt - 1].exp()
                );
                lagrange4(&self.ln_t, lt)
            };
            for l in 0..L_EVEN {
                row.fill(0.0);
                for q in 0..if nt == 1 { 1 } else { 4 } {
                    let g = &self.g[((l * nt + i + q) * NC + j) * ne..][..ne];
                    for (r, g) in row.iter_mut().zip(g) {
                        *r += w[q] * *g as f64;
                    }
                }
                let o = &mut out[l * ne..][..ne];
                for ((o, r), p) in o.iter_mut().zip(&row).zip(&planck) {
                    *o += r * p;
                }
            }
        }
    }
}

#[inline]
fn axpy(w: f32, x: &[f32], y: &mut [f32]) {
    for (y, x) in y.iter_mut().zip(x) {
        *y += w * x;
    }
}

/// Kernels on a grid of (1+z, ln B_pole), interpolated by cubics.
pub struct KernelGrid {
    pub opz: Vec<f64>,
    pub ln_b: Vec<f64>,
    k: Vec<StarKernel>,
    pub label: String,
}

impl KernelGrid {
    pub fn new(opz: &[f64], b_pole: &[f64], nu_obs: &[f64], model: &dyn SpectralModel, n_mu: usize, n_phi: usize) -> KernelGrid {
        assert!(opz.len() >= 4 && (b_pole.len() == 1 || b_pole.len() >= 4), "KernelGrid: {} x {}", opz.len(), b_pole.len());
        let mut k = Vec::new();
        for z in opz {
            let geom = Geometry::new(Body::from_apparent(1.5e6, *z));
            for b in b_pole {
                k.push(StarKernel::new(&geom, *b, nu_obs, model, n_mu, n_phi));
            }
        }
        KernelGrid { opz: opz.to_vec(), ln_b: b_pole.iter().map(|b| b.ln()).collect(), k, label: model.label() }
    }
    pub fn scratch(&self) -> StarKernel {
        self.k[0].clone()
    }
    pub fn at(&self, opz: f64, b_pole: f64, out: &mut StarKernel) {
        let (nz, nb) = (self.opz.len(), self.ln_b.len());
        assert!(opz >= self.opz[0] && opz <= self.opz[nz - 1], "KernelGrid: 1+z = {opz} outside {:?}", self.opz);
        let (iz, wz) = lagrange4(&self.opz, opz);
        let (ib, wb) = if nb == 1 {
            (0, [1.0, 0.0, 0.0, 0.0])
        } else {
            let l = b_pole.ln();
            assert!(l >= self.ln_b[0] - 1e-9 && l <= self.ln_b[nb - 1] + 1e-9, "KernelGrid: B_pole = {b_pole:e} outside the grid");
            lagrange4(&self.ln_b, l)
        };
        let mut parts = Vec::with_capacity(16);
        for (a, wz) in wz.iter().enumerate() {
            for (c, wb) in wb.iter().enumerate().take(nb.min(4)) {
                parts.push((wz * wb, &self.k[(iz + a) * nb + ib + c]));
            }
        }
        out.combine(&parts);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::condensed::Ions;
    use crate::surfaces::Condensed;

    fn nu_grid() -> Vec<f64> {
        (0..24).map(|i| kev_to_hz(0.002 * 500f64.powf(i as f64 / 23.0))).collect()
    }

    fn check(model: &dyn SpectralModel, tol: f64) {
        let g = Geometry::new(Body::new(1.4 * GM_SUN / G_NEWTON, 1.3e6));
        let nu = nu_grid();
        let loc: Vec<f64> = nu.iter().map(|n| n * g.body.one_plus_z).collect();
        let k = StarKernel::new(&g, 1e13, &nu, model, 14, 20);
        for map in [MapKind::Uniform, MapKind::FluxTube { depth: 0.003, chi: 0.003 }] {
            let mut m = vec![0.0; L_EVEN * nu.len()];
            k.moments(8e5, map, g.a_dip, &mut m);
            let (mut worst, mut at) = (0.0f64, (0.0, 0.0));
            for cz in [0.0, 0.4, 0.95] {
                let p = legendre_even(cz);
                let mut want = vec![0.0; nu.len()];
                let mut j = vec![0.0; nu.len()];
                for n in g.disc(cz, 40, 60) {
                    let t = 8e5 * map.t_rel(n.cos_tb, g.a_dip);
                    model.ratio(&loc, t, 1e13 * n.b_rel, n.theta_bn, n.mu, n.phi_k, &mut j);
                    for i in 0..nu.len() {
                        want[i] += n.w * j[i] * planck_nu(loc[i], t) / g.body.one_plus_z.powi(3);
                    }
                }
                for i in 0..nu.len() {
                    let got: f64 = (0..L_EVEN).map(|l| p[l] * m[l * nu.len() + i]).sum();
                    if (got / want[i] - 1.0).abs() > worst {
                        (worst, at) = ((got / want[i] - 1.0).abs(), (cz, hz_to_kev(nu[i])));
                    }
                }
            }
            println!("{} {map:?}: kernel vs direct, worst {worst:.2e} at cos zeta {}, {:.4} keV; tol {tol:.0e}", model.label(), at.0, at.1);
            assert!(worst < tol);
        }
    }

    #[test]
    fn kernel_equals_direct_quadrature_blackbody() {
        check(&BlackbodySurface, 4e-3);
    }

    #[test]
    fn kernel_equals_direct_quadrature_condensed() {
        check(&Condensed::iron(Ions::Free, 1.0), 1e-2);
        check(&Condensed::iron(Ions::Fixed, 1.0), 1e-2);
    }

    #[test]
    fn interpolation_in_redshift_and_field() {
        let nu = nu_grid();
        let m = Condensed::iron(Ions::Free, 1.0);
        let zs = [1.1, 1.2, 1.3, 1.4];
        let bs: Vec<f64> = (0..13).map(|i| 3e12 * 10f64.powf(i as f64 / 12.0)).collect();
        let grid = KernelGrid::new(&zs, &bs, &nu, &m, 6, 8);
        let (z, b) = (1.21, 7.5e12);
        let geom = Geometry::new(Body::from_apparent(1.5e6, z));
        let want = StarKernel::new(&geom, b, &nu, &m, 6, 8);
        let mut got = grid.scratch();
        grid.at(z, b, &mut got);
        let map = MapKind::FluxTube { depth: 0.003, chi: 0.003 };
        let (mut a, mut c) = (vec![0.0; L_EVEN * nu.len()], vec![0.0; L_EVEN * nu.len()]);
        want.moments(8e5, map, geom.a_dip, &mut a);
        got.moments(8e5, map, geom.a_dip, &mut c);
        let worst = (0..nu.len()).map(|i| ((c[i] / a[i] - 1.0).abs(), hz_to_kev(nu[i]))).fold((0.0, 0.0), |x, y| if y.0 > x.0 { y } else { x });
        println!("kernel interpolated in (1+z, B): worst relative error {:.2e} at {:.4} keV, tol 1e-2", worst.0, worst.1);
        assert!(worst.0 < 1e-2);
    }
}
