//! Labelled stand-ins until the real lanes land. Every label says `MOCK`.

use crate::diffuse::DiffuseSky;
use crate::math::*;
use crate::optics::*;
use crate::spectra::SpectralLibrary;
use crate::stars::PointCatalogue;
use ns_core::spectral::planck_nu;
use std::f64::consts::PI;

/// Flat space: straight worldline, straight rays, no redshift.
pub struct FlatOptics {
    pub star_radius_cm: f64,
    pub r_peri_cm: f64,
    pub beta: f64,
    /// Unit vector from the star to the periastron point, and the orbit normal.
    pub peri: V3,
    pub normal: V3,
    pub tau_end_s: f64,
}

impl Optics for FlatOptics {
    fn source(&self) -> Provenance {
        Provenance::new("MOCK flat space: straight worldline and rays, r_g = 0", &["gr.doppler-factor-sr", "gr.camera-aberration"])
    }
    fn star_radius_cm(&self) -> f64 {
        self.star_radius_cm
    }
    fn r_g_cm(&self) -> f64 {
        0.0
    }
    fn tau_range_s(&self) -> (f64, f64) {
        (-self.tau_end_s, self.tau_end_s)
    }
    fn event(&self, tau_s: f64) -> CameraEvent {
        assert!(tau_s.abs() <= self.tau_end_s * (1.0 + 1e-12), "tau = {tau_s} s outside +-{}", self.tau_end_s);
        assert_unit("peri", self.peri);
        assert_unit("normal", self.normal);
        let fwd = cross(self.normal, self.peri);
        let gamma = 1.0 / (1.0 - self.beta * self.beta).sqrt();
        let x = gamma * self.beta * ns_core::cgs::C * tau_s;
        let r = x.hypot(self.r_peri_cm);
        CameraEvent {
            tau_s,
            t_s: gamma * tau_s,
            r_cm: r,
            phi_rad: x.atan2(self.r_peri_cm),
            r_hat: comb(self.peri, self.r_peri_cm / r, fwd, x / r),
            orbit_normal: self.normal,
            beta: scale(fwd, self.beta),
            lapse: 1.0,
            gyro: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        }
    }
    fn lens(&self, r: f64) -> Box<dyn RadialLens + '_> {
        assert!(r > self.star_radius_cm, "camera at r = {r:e} cm is inside the star");
        Box::new(FlatLens { x: self.star_radius_cm / r })
    }
}

/// Straight rays past a sphere; `x` = R/r.
pub struct FlatLens {
    pub x: f64,
}

impl RadialLens for FlatLens {
    fn theta_limb(&self) -> f64 {
        self.x.asin()
    }
    fn sky_angle(&self, theta: f64) -> f64 {
        theta
    }
    fn swept_angle(&self, theta: f64) -> f64 {
        // sin(emission angle) = sin(theta)/x, psi = alpha - theta.
        (theta.sin() / self.x).min(1.0).asin() - theta
    }
}

/// A smooth deflection with the weak-field shape, for tests of the lensing
/// machinery only: delta = (r_g/r) cot(theta/2).
pub struct ToyLens {
    pub theta_limb: f64,
    pub rg_over_r: f64,
}

impl RadialLens for ToyLens {
    fn theta_limb(&self) -> f64 {
        self.theta_limb
    }
    fn sky_angle(&self, theta: f64) -> f64 {
        theta - self.rg_over_r / (0.5 * theta).tan()
    }
    fn swept_angle(&self, theta: f64) -> f64 {
        1.7 * theta / self.theta_limb
    }
}

/// Counter-based uniform deviates in [0, 1) (SplitMix64).
pub fn uniform(seed: u64, i: u64) -> f64 {
    let mut z = seed.wrapping_add((i + 1).wrapping_mul(0x9e37_79b9_7f4a_7c15));
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
}

/// Black-body templates, S_t(nu) = B_nu(T_t)/B_nu_ref(T_t).
pub fn blackbody_library(n_t: usize, (t_lo, t_hi): (f64, f64), (nu_lo, nu_hi): (f64, f64), n_nu: usize, nu_ref: f64) -> SpectralLibrary {
    SpectralLibrary::tabulate(nu_lo, nu_hi, n_nu, n_t, |s, nu| {
        let t = t_lo * (t_hi / t_lo).powf(s as f64 / (n_t - 1).max(1) as f64);
        planck_nu(nu, t) / planck_nu(nu_ref, t)
    })
}

/// 256 black bodies between 2500 and 40000 K, the spectra of the mock stars.
pub fn star_library(nu_range: (f64, f64)) -> SpectralLibrary {
    blackbody_library(256, (2500.0, 40000.0), nu_range, 64, 5.45e14)
}
/// A pool for `catalogue` that favours the first of `n` spectra.
pub fn cool_pool(n: usize) -> Vec<u16> {
    (0..4 * n).map(|i| (n as f64 * (i as f64 / (4 * n) as f64).powi(2)) as u16).collect()
}

/// Synthetic catalogue: `n` stars, half isotropic and half in a band about the
/// plane perpendicular to `pole`, peak fluxes from cumulative counts
/// N(>F) ~ F^-0.9. Each star takes a random entry of `pool`, an index in `lib`.
pub fn catalogue(n: usize, seed: u64, pole: V3, lib: SpectralLibrary, pool: &[u16]) -> PointCatalogue {
    use rayon::prelude::*;
    let unit_flux: Vec<f32> = lib.spectra.chunks_exact(lib.n_nu).map(|s| 1.0 / s.iter().copied().fold(0.0, f32::max)).collect();
    // A library may hold an empty entry; stars that draw it stay dark.
    let unit_flux: Vec<f32> = unit_flux.into_iter().map(|v| if v.is_finite() { v } else { 0.0 }).collect();
    let (b1, b2) = perp_basis(pole);
    let rows: Vec<(V3, f32, u16)> = (0..n as u64)
        .into_par_iter()
        .map(|i| {
            let u = |k: u64| uniform(seed, i * 8 + k);
            let z = if u(0) < 0.5 { 2.0 * u(1) - 1.0 } else { 0.15 * ((u(1).max(1e-9)) / (1.0 - u(1)).max(1e-9)).ln() }.clamp(-1.0, 1.0);
            let (s, c) = (2.0 * PI * u(2)).sin_cos();
            let rho = (1.0 - z * z).max(0.0).sqrt();
            let d = unit(add(comb(b1, rho * c, b2, rho * s), scale(pole, z)));
            // Brightest about 3e-20 (magnitude 0), then F ~ rank^(-1/0.9).
            let f = 3e-20 * ((i + 1) as f64).powf(-1.0 / 0.9) * 3.0;
            let t = pool[(pool.len() as f64 * u(3)) as usize];
            (d, f as f32 * unit_flux[t as usize], t)
        })
        .collect();
    let d: Vec<V3> = rows.iter().map(|r| r.0).collect();
    let a: Vec<f32> = rows.iter().map(|r| r.1).collect();
    let s: Vec<u16> = rows.iter().map(|r| r.2).collect();
    PointCatalogue::build(&d, &a, &s, lib, Provenance::new(&format!("MOCK synthetic catalogue: {n} stars, seed {seed}"), &[]))
}

/// A smooth band of light about a great circle.
pub struct BandSky {
    pub lib: SpectralLibrary,
    pub pole: V3,
    /// I_nu at 5.45e14 Hz on the band.
    pub level: f64,
}

impl BandSky {
    pub fn new(pole: V3, nu_range: (f64, f64)) -> Self {
        BandSky { lib: blackbody_library(2, (4000.0, 9000.0), nu_range, 64, 5.45e14), pole, level: 3e-18 }
    }
}

impl DiffuseSky for BandSky {
    fn source(&self) -> Provenance {
        Provenance::new("MOCK diffuse band: two black bodies about a great circle", &[])
    }
    fn components(&self) -> &SpectralLibrary {
        &self.lib
    }
    fn weights(&self, dir: V3, _w: f64, out: &mut [f32]) {
        let z = dot(dir, self.pole);
        out[0] = (self.level / (1.0 + (z / 0.12).powi(2))) as f32;
        out[1] = (0.2 * self.level / (1.0 + (z / 0.4).powi(2))) as f32;
    }
}
