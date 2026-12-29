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
//! -phi with equal weight. `disc` returns one half of the disc, so a
//! `SpectralModel` must return the mean of J over the two signs of phi_k.

use crate::consts::*;
use crate::engine::*;
use crate::quad::gauss_on;
use crate::star::*;
use crate::tmap::MapKind;
use rayon::prelude::*;

/// Colatitude nodes, c = s^P_C with s uniform: denser at the equator, where a
/// conduction map changes fastest, and still fine enough for a polar cap.
pub const NC: usize = 28;

pub const P_C: f64 = 1.2;

fn c_nodes() -> [f64; NC] {
    std::array::from_fn(|i| i as f64 / (NC - 1) as f64)
}

/// J, averaged over the signs of `phi_k`, for all local frequencies `nu`:
/// `(nu, t, b, theta_bn, mu, phi_k, out)`.
pub trait SpectralModel: Sync {
    fn ratio(&self, nu: &[f64], t: f64, b: f64, theta_bn: f64, mu: f64, phi_k: f64, out: &mut [f64]);
    /// Temperatures at which J is tabulated; one entry if J does not depend on T.
    fn temperatures(&self) -> Vec<f64>;
    fn label(&self) -> String;
    /// Members of a family that share most of their work (columns of a layer).
    fn variants(&self) -> usize {
        1
    }
    fn variant_label(&self, _: usize) -> String {
        self.label()
    }
    /// The Planck function that J multiplies is taken at `hardening` times the
    /// local temperature of the map (1 unless T means T_eff of an atmosphere).
    fn hardening(&self, _: usize) -> f64 {
        1.0
    }
    /// `out[variant][temperature][frequency]`, flattened.
    #[allow(clippy::too_many_arguments)]
    fn ratios(&self, nu: &[f64], temps: &[f64], b: f64, theta_bn: f64, mu: f64, phi_k: f64, out: &mut [f64]) {
        for (t, row) in temps.iter().zip(out.chunks_exact_mut(nu.len())) {
            self.ratio(nu, *t, b, theta_bn, mu, phi_k, row);
        }
    }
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
        assert_eq!(model.variants(), 1, "StarKernel::new: use `family`");
        StarKernel::family(geom, b_pole, nu_obs, model, n_mu, n_phi).pop().unwrap()
    }
    /// One kernel per variant of the model.
    pub fn family(geom: &Geometry, b_pole: f64, nu_obs: &[f64], model: &dyn SpectralModel, n_mu: usize, n_phi: usize) -> Vec<StarKernel> {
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
        let nv = model.variants();
        let one = L_EVEN * nt * NC * ne;
        let size = nv * one;
        let g = jobs
            .par_chunks(jobs.len().div_ceil(if nv > 1 { 12 } else { 40 }))
            .map(|chunk| {
                let mut g = vec![0.0f64; size];
                let mut rows = vec![0.0; nv * nt * ne];
                for (p, wz, n) in chunk {
                    let (i, w) = lagrange4(&s, n.cos_tb.abs().min(1.0).powf(1.0 / P_C));
                    model.ratios(&nu_loc, &temps, b_pole * n.b_rel, n.theta_bn, n.mu, n.phi_k, &mut rows);
                    for (r, row) in rows.chunks_exact(ne).enumerate() {
                        let (iv, it) = (r / nt, r % nt);
                        for l in 0..L_EVEN {
                            let f = wz * (4 * l + 1) as f64 * p[l] * n.w;
                            for q in 0..4 {
                                let o = &mut g[iv * one + ((l * nt + it) * NC + i + q) * ne..][..ne];
                                for (o, r) in o.iter_mut().zip(row) {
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
        let x: Vec<f64> = nu_obs.iter().map(|nu| H_PLANCK * nu * opz / K_B).collect();
        let pre: Vec<f64> = nu_obs.iter().map(|nu| 2.0 * H_PLANCK * nu.powi(3) / (C_LIGHT * C_LIGHT)).collect();
        let ln_t: Vec<f64> = temps.iter().map(|t| t.ln()).collect();
        g.chunks_exact(one)
            .enumerate()
            .map(|(i, g)| StarKernel { x: x.iter().map(|x| x / model.hardening(i)).collect(), pre: pre.clone(), ln_t: ln_t.clone(), g: g.iter().map(|v| *v as f32).collect() })
            .collect()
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
            let t = t_pole * map.t_rel(s.powf(P_C), a_dip);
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
        assert_eq!(model.variants(), 1, "KernelGrid::new: use `family`");
        KernelGrid::family(opz, b_pole, nu_obs, model, n_mu, n_phi).pop().unwrap()
    }
    pub fn family(opz: &[f64], b_pole: &[f64], nu_obs: &[f64], model: &dyn SpectralModel, n_mu: usize, n_phi: usize) -> Vec<KernelGrid> {
        assert!(opz.len() >= 4 && (b_pole.len() == 1 || b_pole.len() >= 4), "KernelGrid: {} x {}", opz.len(), b_pole.len());
        let ln_b: Vec<f64> = b_pole.iter().map(|b| b.ln()).collect();
        let mut out: Vec<KernelGrid> = (0..model.variants()).map(|i| KernelGrid { opz: opz.to_vec(), ln_b: ln_b.clone(), k: Vec::new(), label: model.variant_label(i) }).collect();
        for z in opz {
            let geom = Geometry::new(Body::from_apparent(1.5e6, *z));
            for b in b_pole {
                for (g, k) in out.iter_mut().zip(StarKernel::family(&geom, *b, nu_obs, model, n_mu, n_phi)) {
                    g.k.push(k);
                }
            }
        }
        out
    }
    /// Take the frequency columns `nodes` from another grid: a surface that is
    /// one model in the optical and another in X-rays.
    pub fn replace_nodes(&mut self, from: &KernelGrid, nodes: std::ops::Range<usize>) {
        let nb = self.ln_b.len();
        assert!(from.opz == self.opz && (from.ln_b.len() == 1 || from.ln_b == self.ln_b), "replace_nodes: grids differ");
        for (i, k) in self.k.iter_mut().enumerate() {
            let o = &from.k[if from.ln_b.len() == 1 { i / nb } else { i }];
            assert!(k.g.len() == o.g.len(), "replace_nodes: shapes differ");
            let ne = k.x.len();
            for (a, b) in k.g.chunks_exact_mut(ne).zip(o.g.chunks_exact(ne)) {
                a[nodes.clone()].copy_from_slice(&b[nodes.clone()]);
            }
        }
    }
    /// Binary cache of a grid, little-endian. Not a data product: it can always
    /// be recomputed.
    pub fn save(&self, path: &std::path::Path) {
        let mut b = Vec::new();
        let head = |b: &mut Vec<u8>, n: usize| b.extend_from_slice(&(n as u64).to_le_bytes());
        let put = |b: &mut Vec<u8>, v: &[f64]| {
            head(b, v.len());
            v.iter().for_each(|x| b.extend_from_slice(&x.to_le_bytes()));
        };
        put(&mut b, &self.label.bytes().map(|c| c as f64).collect::<Vec<_>>());
        put(&mut b, &self.opz);
        put(&mut b, &self.ln_b);
        for k in &self.k {
            put(&mut b, &k.x);
            put(&mut b, &k.pre);
            put(&mut b, &k.ln_t);
            head(&mut b, k.g.len());
            k.g.iter().for_each(|x| b.extend_from_slice(&x.to_le_bytes()));
        }
        let tmp = path.with_extension("tmp");
        std::fs::write(&tmp, &b).and_then(|_| std::fs::rename(&tmp, path)).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    }
    pub fn load(path: &std::path::Path) -> Option<KernelGrid> {
        let b = std::fs::read(path).ok()?;
        let p = std::cell::Cell::new(0usize);
        let bytes = |n: usize| {
            let a = p.get();
            p.set(a + n);
            &b[a..a + n]
        };
        let len = || u64::from_le_bytes(bytes(8).try_into().unwrap()) as usize;
        let take = || -> Vec<f64> { let n = len(); bytes(8 * n).chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect() };
        let take32 = || -> Vec<f32> { let n = len(); bytes(4 * n).chunks_exact(4).map(|c| f32::from_le_bytes(c.try_into().unwrap())).collect() };
        let label = take().into_iter().map(|c| c as u8 as char).collect();
        let (opz, ln_b) = (take(), take());
        let k = (0..opz.len() * ln_b.len()).map(|_| StarKernel { x: take(), pre: take(), ln_t: take(), g: take32() }).collect();
        Some(KernelGrid { opz, ln_b, k, label })
    }
    /// Tabulated temperatures, K; `None` if J does not depend on T.
    pub fn temperatures(&self) -> Option<(f64, f64)> {
        let t = &self.k[0].ln_t;
        (t.len() > 1).then(|| (t[0].exp(), t[t.len() - 1].exp()))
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
        let k = StarKernel::new(&g, 1e13, &nu, model, 16, 24);
        for map in [MapKind::Uniform, MapKind::FluxTube { depth: 0.003, chi: 0.003 }, MapKind::Caps { edge: 0.85, cold: 0.5 }] {
            let mut m = vec![0.0; L_EVEN * nu.len()];
            k.moments(8e5, map, g.a_dip, &mut m);
            let (mut worst, mut at) = (0.0f64, (0.0, 0.0));
            for cz in [0.0, 0.4, 0.95] {
                let p = legendre_even(cz);
                let mut want = vec![0.0; nu.len()];
                let mut j = vec![0.0; nu.len()];
                for n in g.disc(cz, 24, 36) {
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
            // Caps only: a sharp edge is not a degree-8 polynomial in cos zeta.
            // With a converged disc quadrature 1.4e-2 remains on a condensed
            // surface (2.5e-2 with 16 x 24 nodes); the conduction maps converge to 1e-3. The calibration
            // error of the data is 5e-2.
            let tol = if matches!(map, MapKind::Caps { .. }) { 3e-2 } else { tol };
            println!("{} {map:?}: kernel vs direct, worst {worst:.2e} at cos zeta {}, {:.4} keV; tol {tol:.0e}", model.label(), at.0, at.1);
            assert!(worst < tol);
        }
    }

    #[test]
    fn kernel_equals_direct_quadrature_blackbody() {
        check(&BlackbodySurface, 4e-3);
    }

    #[test]
    fn kernel_equals_direct_quadrature_free_ions() {
        check(&Condensed::iron(Ions::Free, 1.0), 1e-2);
    }

    #[test]
    fn kernel_equals_direct_quadrature_fixed_ions() {
        check(&Condensed::iron(Ions::Fixed, 1.0), 1e-2);
    }

    #[test]
    fn disk_cache_round_trip() {
        let nu = nu_grid();
        let g = KernelGrid::new(&[1.1, 1.2, 1.3, 1.4], &[1e13], &nu, &BlackbodySurface, 4, 4);
        let path = std::env::temp_dir().join(format!("ns_surf_cache_{}", std::process::id()));
        g.save(&path);
        let h = KernelGrid::load(&path).expect("cache just written");
        std::fs::remove_file(&path).unwrap();
        assert!(h.label == g.label && h.opz == g.opz && h.ln_b == g.ln_b && h.k.iter().zip(&g.k).all(|(a, b)| a.g == b.g && a.x == b.x && a.pre == b.pre && a.ln_t == b.ln_t));
    }

    /// Independent of `disc_nodes`: the whole disc, plain vector algebra, no
    /// mirror symmetry assumed, both signs of the field.
    fn full_disc(model: &Condensed, g: &Geometry, cz: f64, nu: &[f64], b_pole: f64, t: f64, n: usize) -> Vec<f64> {
        let dot3 = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        let cross = |a: [f64; 3], b: [f64; 3]| [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
        let opz = g.body.one_plus_z;
        let m = [(1.0 - cz * cz).sqrt(), 0.0, cz];
        let loc: Vec<f64> = nu.iter().map(|v| v * opz).collect();
        let mut f = vec![0.0; nu.len()];
        let mut out = vec![0.0; nu.len()];
        for i in 0..n {
            let mu = (i as f64 + 0.5) / n as f64;
            let (sp, cp) = g.lens.psi(mu).sin_cos();
            for j in 0..2 * n {
                let a = std::f64::consts::PI * (j as f64 + 0.5) / n as f64;
                let nn = [sp * a.cos(), sp * a.sin(), cp];
                // photon direction: cos(alpha) n + sin(alpha) (z - cp n)/sp
                let sa = (1.0 - mu * mu).sqrt();
                let k: [f64; 3] = std::array::from_fn(|q| mu * nn[q] + sa * ([0.0, 0.0, 1.0][q] - cp * nn[q]) / sp);
                // dipole: B_r = B_p (m.n), B_tangential = a B_p ((m.n) n - m)
                let mn = dot3(m, nn);
                let bv: [f64; 3] = std::array::from_fn(|q| b_pole * (mn * nn[q] + g.a_dip * (mn * nn[q] - m[q])));
                let b = dot3(bv, bv).sqrt();
                let bh = bv.map(|x| x / b);
                let cb = dot3(bh, nn).clamp(-1.0, 1.0);
                // azimuth of k from the tangential field, right-handed about n
                let bt: [f64; 3] = std::array::from_fn(|q| bh[q] - cb * nn[q]);
                let phi = dot3(nn, cross(bt, k)).atan2(dot3(bt, k));
                model.raw(&loc, b, cb.acos(), mu, phi, &mut out);
                for (f, o) in f.iter_mut().zip(&out) {
                    *f += o * mu * (std::f64::consts::PI / n as f64) / n as f64;
                }
            }
        }
        f.iter().zip(&loc).map(|(f, v)| f * planck_nu(*v, t) / opz.powi(3)).collect()
    }

    #[test]
    fn kernel_equals_an_independent_full_disc() {
        let g = Geometry::new(Body::new(1.4 * GM_SUN / G_NEWTON, 1.3e6));
        let model = Condensed::iron(Ions::Free, 1.0);
        let es = [0.003, 0.15, 0.3, 0.45];
        let nu: Vec<f64> = es.iter().map(|e| kev_to_hz(*e)).collect();
        let k = StarKernel::new(&g, 1e13, &nu, &model, 16, 24);
        let mut m = vec![0.0; L_EVEN * nu.len()];
        k.moments(8e5, MapKind::Uniform, g.a_dip, &mut m);
        let mut worst = 0.0f64;
        let czs = [0.95, 0.5, -0.5, 0.1];
        let full: Vec<Vec<f64>> = czs.par_iter().map(|cz| full_disc(&model, &g, *cz, &nu, 1e13, 8e5, 36)).collect();
        for (cz, full) in czs.into_iter().zip(&full) {
            let p = legendre_even(cz);
            for (i, e) in es.iter().enumerate() {
                let want = full[i];
                let got: f64 = (0..L_EVEN).map(|l| p[l] * m[l * nu.len() + i]).sum();
                println!("cos zeta {cz}, {e} keV: full disc {want:.5e} kernel {got:.5e} ratio-1 {:+.2e} tol 1e-2", got / want - 1.0);
                worst = worst.max((got / want - 1.0).abs());
            }
        }
        assert!(worst < 1e-2);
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
