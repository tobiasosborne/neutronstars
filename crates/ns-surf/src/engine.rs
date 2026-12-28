//! Disc-integrated, phase-resolved spectra at Earth.
//!
//! Slow path: `earth_flux`, a direct quadrature for any local model.
//! Fast path: `ThermalStar`. Every surface whose radiance is
//! J(E, direction, B) B_E(T) with T = T_pole tau(theta_B) has
//!
//!   F(E; T_pole, zeta) = sum_k A_k(E, zeta) B(E(1+z), T_pole / u_k),
//!
//! where the visible surface has been deposited once on a grid u = T_pole/T.
//! A changes only when the map, the lens or the emissivity does, and the phase
//! enters through the even Legendre moments of cos(zeta), because a dipole
//! star is symmetric under B -> -B. A new T_pole, N_H, normalisation or
//! viewing geometry costs microseconds.

use crate::consts::*;
use crate::quad::gauss_on;
use crate::star::*;
use crate::tmap::MapKind;

/// Emergent intensity of a surface patch in its rest frame.
pub trait LocalModel: Sync {
    /// I_nu in erg s^-1 cm^-2 Hz^-1 sr^-1; `t_s` K, `b` G, angles rad.
    fn intensity(&self, nu: f64, t_s: f64, b: f64, theta_bn: f64, mu: f64, phi_k: f64) -> f64;
    fn label(&self) -> String;
}

pub struct Blackbody;
impl LocalModel for Blackbody {
    fn intensity(&self, nu: f64, t_s: f64, _: f64, _: f64, _: f64, _: f64) -> f64 {
        planck_nu(nu, t_s)
    }
    fn label(&self) -> String {
        "blackbody".into()
    }
}

/// Magnetic field map and temperature map on one geometry.
#[derive(Clone, Debug)]
pub struct Maps {
    pub geom: Geometry,
    pub b_pole: f64,
    pub t_pole: f64,
    pub map: MapKind,
}

/// Unabsorbed flux F_nu at Earth in units of (R_inf/d)^2, by direct quadrature.
pub fn earth_flux(m: &dyn LocalModel, s: &Maps, cos_zeta: f64, nu_obs: &[f64], n_mu: usize, n_phi: usize) -> Vec<f64> {
    let opz = s.geom.body.one_plus_z;
    let mut out = vec![0.0; nu_obs.len()];
    for n in s.geom.disc(cos_zeta, n_mu, n_phi) {
        let t = s.t_pole * s.map.t_rel(n.cos_tb, s.geom.a_dip);
        for (o, nu) in out.iter_mut().zip(nu_obs) {
            *o += n.w * m.intensity(nu * opz, t, s.b_pole * n.b_rel, n.theta_bn, n.mu, n.phi_k) / (opz * opz * opz);
        }
    }
    out
}

/// Number of even Legendre moments (l = 0, 2, ... 8) kept in cos(zeta).
pub const L_EVEN: usize = 5;

/// P_0, P_2, P_4, P_6, P_8 at c.
pub fn legendre_even(c: f64) -> [f64; L_EVEN] {
    let x = c * c;
    [
        1.0,
        0.5 * (3.0 * x - 1.0),
        0.125 * ((35.0 * x - 30.0) * x + 3.0),
        0.0625 * (((231.0 * x - 315.0) * x + 105.0) * x - 5.0),
        0.0078125 * ((((6435.0 * x - 12012.0) * x + 6930.0) * x - 1260.0) * x + 35.0),
    ]
}

/// Average of P_l(cos zeta) over a rotation, and its first cosine harmonic.
pub fn phase_moments(inclination: f64, obliquity: f64) -> ([f64; L_EVEN], [f64; L_EVEN]) {
    let (mut mean, mut first) = ([0.0; L_EVEN], [0.0; L_EVEN]);
    let n = 16; // exact for the trigonometric polynomials of degree <= 8 + 1
    for k in 0..n {
        let phi = 2.0 * std::f64::consts::PI * k as f64 / n as f64;
        let p = legendre_even(cos_zeta(inclination, obliquity, phi));
        for l in 0..L_EVEN {
            mean[l] += p[l] / n as f64;
            first[l] += 2.0 * p[l] * phi.cos() / n as f64;
        }
    }
    (mean, first)
}

const NU_GRID: usize = 40;

/// Precomputed thermal star: see the module text.
#[derive(Clone)]
pub struct ThermalStar {
    /// local photon energy over k_B, K, for each output frequency
    x: Vec<f64>,
    /// 2 h nu^3/c^2 in the observer frame
    pre: Vec<f64>,
    u: Vec<f64>,
    /// A[l][k][e], or A[l][k][0] when the emissivity is 1
    a: Vec<f64>,
    grey: bool,
}

fn u_grid(u_max: f64) -> Vec<f64> {
    (0..NU_GRID).map(|i| 1.0 + (u_max - 1.0) * (i as f64 / (NU_GRID - 1) as f64).powi(2)).collect()
}

pub fn lagrange4(x: &[f64], v: f64) -> (usize, [f64; 4]) {
    let k = x.partition_point(|a| *a <= v).saturating_sub(1);
    let i = k.saturating_sub(1).min(x.len() - 4);
    let mut w = [1.0; 4];
    for j in 0..4 {
        for m in 0..4 {
            if m != j {
                w[j] *= (v - x[i + m]) / (x[i + j] - x[i + m]);
            }
        }
    }
    (i, w)
}

/// Dimensionless emissivity J(nu_local, b, theta_bn, mu, phi_k).
pub type Emissivity<'a> = dyn Fn(f64, f64, f64, f64, f64) -> f64 + Sync + 'a;

impl ThermalStar {
    /// `emissivity = None` is a blackbody surface.
    pub fn new(geom: &Geometry, map: MapKind, b_pole: f64, nu_obs: &[f64], emissivity: Option<&Emissivity>, n_mu: usize, n_phi: usize) -> ThermalStar {
        let opz = geom.body.one_plus_z;
        let ne = if emissivity.is_some() { nu_obs.len() } else { 1 };
        let u = u_grid(1.0 / map.t_rel(0.0, geom.a_dip) + 1e-9 + if map == MapKind::Uniform { 1.0 } else { 0.0 });
        let mut a = vec![0.0; L_EVEN * NU_GRID * ne];
        // Legendre projection over cos zeta in (0, 1), even integrand
        let nodes_z = gauss_on(L_EVEN, 0.0, 1.0);
        if let Some(em) = emissivity {
            let mut j_row = vec![1.0; ne];
            for (cz, wz) in nodes_z {
                let p = legendre_even(cz);
                for n in geom.disc(cz, n_mu, n_phi) {
                    let (i, w) = lagrange4(&u, 1.0 / map.t_rel(n.cos_tb, geom.a_dip));
                    for (j, nu) in j_row.iter_mut().zip(nu_obs) {
                        *j = em(nu * opz, b_pole * n.b_rel, n.theta_bn, n.mu, n.phi_k);
                    }
                    for l in 0..L_EVEN {
                        let f = wz * (4 * l + 1) as f64 * p[l] * n.w;
                        for q in 0..4 {
                            let row = &mut a[(l * NU_GRID + i + q) * ne..][..ne];
                            for (r, j) in row.iter_mut().zip(&j_row) {
                                *r += f * w[q] * j;
                            }
                        }
                    }
                }
            }
        } else {
            let rule = DiscRule::new(&geom.lens, n_mu, n_phi);
            let mut dep = [0.0; NU_GRID];
            for (cz, wz) in nodes_z {
                dep.fill(0.0);
                rule.colatitudes(cz, |wn, c| {
                    let (i, w) = lagrange4(&u, 1.0 / map.t_rel(c, geom.a_dip));
                    for q in 0..4 {
                        dep[i + q] += wn * w[q];
                    }
                });
                let p = legendre_even(cz);
                for l in 0..L_EVEN {
                    let f = wz * (4 * l + 1) as f64 * p[l];
                    for k in 0..NU_GRID {
                        a[l * NU_GRID + k] += f * dep[k];
                    }
                }
            }
        }
        ThermalStar {
            x: nu_obs.iter().map(|nu| H_PLANCK * nu * opz / K_B).collect(),
            pre: nu_obs.iter().map(|nu| 2.0 * H_PLANCK * nu.powi(3) / (C_LIGHT * C_LIGHT)).collect(),
            u,
            a,
            grey: ne == 1,
        }
    }

    /// Legendre moments F_l(nu) of the flux, units (R_inf/d)^2; `out[l]` rows of
    /// length n_nu, concatenated.
    pub fn moments(&self, t_pole: f64, out: &mut [f64]) {
        let ne = self.x.len();
        assert!(out.len() == L_EVEN * ne && t_pole > 0.0, "ThermalStar::moments: {} outputs, T = {t_pole}", out.len());
        out.fill(0.0);
        let mut planck = [0.0; 64];
        for (chunk, (xs, ps)) in self.x.chunks(64).zip(self.pre.chunks(64)).enumerate() {
            let m = xs.len();
            for k in 0..NU_GRID {
                let s = self.u[k] / t_pole;
                planck_block(xs, ps, s, &mut planck[..m]);
                for l in 0..L_EVEN {
                    let o = &mut out[l * ne + chunk * 64..][..m];
                    if self.grey {
                        let a = self.a[l * NU_GRID + k];
                        for i in 0..m {
                            o[i] += a * planck[i];
                        }
                    } else {
                        let a = &self.a[(l * NU_GRID + k) * ne + chunk * 64..][..m];
                        for i in 0..m {
                            o[i] += a[i] * planck[i];
                        }
                    }
                }
            }
        }
    }
}

/// pre / (exp(x s) - 1) for a block, vectorised.
#[inline]
pub fn planck_block(x: &[f64], pre: &[f64], s: f64, out: &mut [f64]) {
    #[cfg(target_arch = "x86_64")]
    if std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("fma") {
        // SAFETY: the features were just detected.
        unsafe { planck_block_avx2(x, pre, s, out) };
        return;
    }
    planck_block_generic(x, pre, s, out)
}

/// Four lanes of `inv_expm1`, the same arithmetic with fused operations.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
unsafe fn planck_block_avx2(x: &[f64], pre: &[f64], s: f64, out: &mut [f64]) {
    use std::arch::x86_64::*;
    let n = out.len();
    assert!(x.len() >= n && pre.len() >= n);
    let set = |v: f64| _mm256_set1_pd(v);
    let (top, l2e, magic) = (set(700.0), set(std::f64::consts::LOG2_E), set(6755399441055744.0));
    let (hi, lo, one) = (set(LN2_HI), set(LN2_LO), set(1.0));
    let sv = set(s);
    let mut i = 0;
    while i + 4 <= n {
        // SAFETY: i + 4 <= n bounds every load and store.
        unsafe {
            let y = _mm256_mul_pd(_mm256_loadu_pd(x.as_ptr().add(i)), sv);
            let yc = _mm256_min_pd(y, top);
            let km = _mm256_add_pd(_mm256_mul_pd(yc, l2e), magic);
            let k = _mm256_sub_pd(km, magic);
            let r = _mm256_fnmadd_pd(k, lo, _mm256_fnmadd_pd(k, hi, yc));
            let mut p = set(EXPM1[0]);
            for c in &EXPM1[1..] {
                p = _mm256_fmadd_pd(p, r, set(*c));
            }
            let em = _mm256_mul_pd(p, r);
            let bits = _mm256_slli_epi64(_mm256_add_epi64(_mm256_castpd_si256(km), _mm256_set1_epi64x(1023)), 52);
            let two_k = _mm256_castsi256_pd(bits);
            let e = _mm256_fmadd_pd(two_k, em, _mm256_sub_pd(two_k, one));
            let v = _mm256_div_pd(_mm256_loadu_pd(pre.as_ptr().add(i)), e);
            let keep = _mm256_cmp_pd(y, top, _CMP_LT_OQ);
            _mm256_storeu_pd(out.as_mut_ptr().add(i), _mm256_and_pd(v, keep));
        }
        i += 4;
    }
    planck_block_generic(&x[i..], &pre[i..], s, &mut out[i..]);
}

const LN2_HI: f64 = 6.93147180369123816490e-01;
const LN2_LO: f64 = 1.90821492927058770002e-10;
/// Taylor coefficients of (e^r - 1)/r, highest first: 1/13! ... 1/1!.
const EXPM1: [f64; 13] = [
    1.0 / 6227020800.0, 1.0 / 479001600.0, 1.0 / 39916800.0, 1.0 / 3628800.0, 1.0 / 362880.0, 1.0 / 40320.0, 1.0 / 5040.0,
    1.0 / 720.0, 1.0 / 120.0, 1.0 / 24.0, 1.0 / 6.0, 0.5, 1.0,
];

#[inline(always)]
fn planck_block_generic(x: &[f64], pre: &[f64], s: f64, out: &mut [f64]) {
    let n = out.len();
    let (x, pre) = (&x[..n], &pre[..n]);
    for i in 0..n {
        out[i] = pre[i] * inv_expm1(x[i] * s);
    }
}

/// 1/(e^y - 1) for y > 0, branch-free, relative error below 1e-13. Zero above
/// y = 700, where the Planck tail is below 1e-304.
#[inline(always)]
pub fn inv_expm1(y: f64) -> f64 {
    let yc = if y < 700.0 { y } else { 700.0 };
    // round to nearest by the magic constant, so that the loop vectorises
    let k = (yc * std::f64::consts::LOG2_E + 6755399441055744.0) - 6755399441055744.0;
    let r = (yc - k * LN2_HI) - k * LN2_LO;
    // expm1(r) for |r| <= ln2/2 by Taylor to r^13
    let mut p = EXPM1[0];
    for c in &EXPM1[1..] {
        p = p * r + c;
    }
    let em = p * r;
    let two_k = f64::from_bits((((k + 6755399441055744.0).to_bits() & 0xffff_ffff).wrapping_add(1023)) << 52);
    let e = two_k * em + (two_k - 1.0);
    let v = 1.0 / e;
    if y < 700.0 { v } else { 0.0 }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn inv_expm1_accuracy() {
        let mut worst: f64 = 0.0;
        for i in 0..200000 {
            let y = 1e-5 * (690.0f64 / 1e-5).powf(i as f64 / 199999.0);
            worst = worst.max((inv_expm1(y) * y.exp_m1() - 1.0).abs());
        }
        println!("1/(e^y-1): worst relative error {worst:.1e} tol 1e-13");
        assert!(worst < 1e-13);
    }

    #[test]
    fn vector_kernel_equals_the_scalar_one() {
        let x: Vec<f64> = (0..63).map(|i| 1e-4 * 1.35f64.powi(i)).collect();
        let pre = vec![2.5; 63];
        let mut out = vec![0.0; 63];
        planck_block(&x, &pre, 1.7, &mut out);
        for i in 0..63 {
            let want = 2.5 * inv_expm1(1.7 * x[i]);
            assert!((out[i] - want).abs() <= 1e-14 * want, "{i}: {} vs {want}", out[i]);
        }
    }

    fn body() -> Geometry {
        Geometry::new(Body::new(1.4 * GM_SUN / G_NEWTON, 1.3e6))
    }

    #[test]
    fn fast_path_equals_direct_quadrature() {
        let g = body();
        let nu: Vec<f64> = (0..60).map(|i| kev_to_hz(0.001 * 1000f64.powf(i as f64 / 59.0))).collect();
        for map in [MapKind::Uniform, MapKind::Slab { chi: 0.01 }, MapKind::FluxTube { depth: 0.003, chi: 0.003 }] {
            let s = Maps { geom: g.clone(), b_pole: 1e13, t_pole: 9e5, map };
            let star = ThermalStar::new(&g, map, 1e13, &nu, None, 16, 24);
            let mut m = vec![0.0; L_EVEN * nu.len()];
            star.moments(9e5, &mut m);
            let (mut worst, mut at) = (0.0f64, (0.0, 0.0));
            for cz in [0.0, 0.33, 0.8, 1.0, -0.5] {
                let p = legendre_even(cz);
                let want = earth_flux(&Blackbody, &s, cz, &nu, 60, 90);
                for (i, w) in want.iter().enumerate() {
                    let got: f64 = (0..L_EVEN).map(|l| p[l] * m[l * nu.len() + i]).sum();
                    if (got / w - 1.0).abs() > worst {
                        (worst, at) = ((got / w - 1.0).abs(), (cz, hz_to_kev(nu[i])));
                    }
                }
            }
            println!("{map:?}: fast vs direct, worst relative difference {worst:.2e} at cos zeta {}, {:.3} keV; tol 3e-3", at.0, at.1);
            assert!(worst < 3e-3);
        }
    }
}
