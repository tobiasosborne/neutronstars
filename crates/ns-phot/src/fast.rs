//! The compiled fast path.
//!
//! A band signal is linear in the spectrum,
//!
//! `N_b[F; A_V] = int F_nu(c/lambda) (c/lambda) T_b(lambda) 10^(-0.4 A_V k(lambda)) dlambda`,
//!
//! so all quadrature can be done once. Two expansions make the result a matrix:
//!
//! 1. The spectrum. `h = F_nu/nu^2` is replaced by an interpolant `sum_j h(nu_j) l_j(nu)`.
//!    With [`FastPhot::smooth`] the `l_j` are the Lagrange polynomials in `nu` on Chebyshev
//!    points: a thermal tail has `h = x/(e^x - 1)`, analytic up to `|nu| = 2 pi kT/h`, so the
//!    error falls geometrically. With [`FastPhot::on_grid`] they are hat functions in `ln nu`.
//! 2. The extinction. With `t = 2 A_V/A_max - 1` and `z = 0.2 ln(10) A_max k`,
//!    `10^(-0.4 A_V k) = e^{-z} e^{-z t} = e^{-z} [I_0(z) + 2 sum_m (-1)^m I_m(z) T_m(t)]`,
//!    and `I_m(z)` falls like `(z/2)^m/m!`.
//!
//! What remains per call is `bands x (M+1)` dot products of length `n` and one logarithm
//! per band. **Certificate.** Both expansions act inside an integral with a positive
//! weight. If they have pointwise relative errors `e_h` and `e_A`, the band signal has relative
//! error at most `e_h + e_A (1 + e_h)`, for any band, any `A_V` and any mixture of spectra.

use crate::error::{domain, Result};
use crate::extinction::Extinction;
use crate::passband::{MagSystem, Passband, Vega};
use crate::quad::Pair;
use crate::Bounded;
use ns_core::cgs;

const C_A: f64 = cgs::C * 1e8;
/// Most bands one [`FastPhot`] may hold.
pub const MAX_BANDS: usize = 16;
/// Upper end of the certified extinction range, mag.
pub const A_V_MAX: f64 = 0.5;
/// Chebyshev terms kept in `A_V`.
const TERMS: usize = 10;
/// Nodes of the smooth variant.
pub const SMOOTH_NODES: usize = 16;

/// Relative error contributions of the fast path against the exact functional.
#[derive(Clone, Copy, Debug)]
pub struct Certificate {
    /// Interpolation of the spectrum.
    pub spectrum: f64,
    /// Truncation of the extinction series.
    pub extinction: f64,
    /// Quadrature of the weights.
    pub quadrature: f64,
    /// Rounding of the matrix-vector product.
    pub rounding: f64,
}

impl Certificate {
    /// Bound on the relative error of a band flux.
    pub fn total(&self) -> f64 {
        (1.0 + self.spectrum) * (1.0 + self.extinction) - 1.0 + self.quadrature + self.rounding
    }
}

/// Band integrals of one spectrum for every extinction: linear in the spectrum, so
/// moments of a basis of spectra can be scaled, added and interpolated by the caller.
#[derive(Clone, Copy, Debug)]
pub struct Moments {
    m: [[f64; TERMS]; MAX_BANDS],
    bands: usize,
}

impl Moments {
    pub fn zero(bands: usize) -> Moments {
        assert!((1..=MAX_BANDS).contains(&bands), "{bands} bands");
        Moments { m: [[0.0; TERMS]; MAX_BANDS], bands }
    }

    /// `self += scale * other`.
    pub fn add_scaled(&mut self, scale: f64, other: &Moments) {
        assert_eq!(self.bands, other.bands, "moments of different band sets");
        for (a, b) in self.m[..self.bands].iter_mut().zip(&other.m[..self.bands]) {
            for (a, b) in a.iter_mut().zip(b) {
                *a += scale * b;
            }
        }
    }
}

/// Band functionals compiled for a fixed set of frequencies.
#[derive(Clone, Debug)]
pub struct FastPhot {
    names: Vec<&'static str>,
    nodes: Vec<f64>,
    /// `[band][term][node]`, each row padded to a multiple of 4.
    weights: Vec<f64>,
    stride: usize,
    /// `zero_point + 2.5 log10(norm)` per band.
    offset: Vec<f64>,
    log_norm: Vec<f64>,
    z_max: f64,
    quadrature: f64,
    smooth: bool,
    wide: bool,
}

/// Modified Bessel functions `I_0..I_{n-1}` at `0 <= z <= 8` by the ascending series.
fn bessel_i(z: f64, out: &mut [f64]) {
    assert!((0.0..=8.0).contains(&z), "I_m series argument {z}");
    let q = 0.25 * z * z;
    let mut lead = 1.0;
    for (m, o) in out.iter_mut().enumerate() {
        if m > 0 {
            lead *= 0.5 * z / m as f64;
        }
        let (mut term, mut sum, mut k) = (lead, lead, 0.0);
        while term > 1e-18 * sum {
            k += 1.0;
            term *= q / (k * (k + m as f64));
            sum += term;
        }
        *o = sum;
    }
}

/// `sum_{m >= TERMS} 2 I_m(z) e^z`: the truncated part of the series over its smallest value.
fn extinction_tail(z: f64) -> f64 {
    let mut i = [0.0; TERMS + 30];
    bessel_i(z, &mut i);
    2.0 * i[TERMS..].iter().sum::<f64>() * z.exp()
}

#[inline(always)]
fn dot_body(a: &[f64], b: &[f64]) -> f64 {
    let mut s = [0.0; 8];
    let (ca, cb) = (a.chunks_exact(8), b.chunks_exact(8));
    let tail: f64 = ca.remainder().iter().zip(cb.remainder()).map(|(x, y)| x * y).sum();
    for (x, y) in ca.zip(cb) {
        for k in 0..8 {
            s[k] = x[k].mul_add(y[k], s[k]);
        }
    }
    s.iter().sum::<f64>() + tail
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
fn moments_wide(w: &[f64], f: &[f64], stride: usize, out: &mut [[f64; TERMS]]) {
    for (b, row) in out.iter_mut().enumerate() {
        for (m, o) in row.iter_mut().enumerate() {
            let at = (b * TERMS + m) * stride;
            *o = dot_body(&w[at..at + f.len()], f);
        }
    }
}

fn moments_plain(w: &[f64], f: &[f64], stride: usize, out: &mut [[f64; TERMS]]) {
    for (b, row) in out.iter_mut().enumerate() {
        for (m, o) in row.iter_mut().enumerate() {
            let at = (b * TERMS + m) * stride;
            *o = w[at..at + f.len()].iter().zip(f).map(|(x, y)| x * y).sum();
        }
    }
}

fn has_wide() -> bool {
    #[cfg(target_arch = "x86_64")]
    {
        std::arch::is_x86_feature_detected!("avx2") && std::arch::is_x86_feature_detected!("fma")
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        false
    }
}

impl FastPhot {
    /// Frequency range (Hz) that a set of bands needs.
    pub fn range(bands: &[Passband]) -> (f64, f64) {
        let lo = bands.iter().map(|b| b.support().0).fold(f64::MAX, f64::min);
        let hi = bands.iter().map(|b| b.support().1).fold(f64::MIN, f64::max);
        (C_A / hi, C_A / lo)
    }

    /// Compile for spectra that are analytic across the bands; see [`FastPhot::certify_planck`].
    pub fn smooth(bands: &[Passband], ext: &Extinction, system: MagSystem, vega: &Vega) -> Result<FastPhot> {
        let (a, b) = FastPhot::range(bands);
        let n = SMOOTH_NODES;
        let z: Vec<f64> =
            (0..n).map(|j| -(std::f64::consts::PI * (j as f64 + 0.5) / n as f64).cos()).collect();
        // Barycentric weights of the Chebyshev points of the first kind.
        let bary: Vec<f64> = (0..n)
            .map(|j| {
                let s = (std::f64::consts::PI * (j as f64 + 0.5) / n as f64).sin();
                if j % 2 == 0 { s } else { -s }
            })
            .collect();
        let nodes: Vec<f64> = z.iter().map(|z| 0.5 * (a + b) + 0.5 * (b - a) * z).collect();
        let basis = |nu: f64, put: &mut dyn FnMut(usize, f64)| {
            let x = (2.0 * nu - a - b) / (b - a);
            if let Some(j) = z.iter().position(|zj| (x - zj).abs() < 1e-15) {
                return put(j, 1.0);
            }
            let den: f64 = z.iter().zip(&bary).map(|(z, w)| w / (x - z)).sum();
            for j in 0..n {
                put(j, bary[j] / (x - z[j]) / den);
            }
        };
        FastPhot::compile(bands, ext, system, vega, nodes, &[], &basis, true)
    }

    /// Compile for spectra given at the ascending frequencies `nu` (Hz). Between them the
    /// spectrum is linear in `F_nu/nu^2` against `ln nu`, and for that interpolant the result
    /// is exact to rounding and quadrature.
    pub fn on_grid(bands: &[Passband], ext: &Extinction, system: MagSystem, vega: &Vega, nu: &[f64]) -> Result<FastPhot> {
        let (a, b) = FastPhot::range(bands);
        if nu.len() < 2 {
            return domain(format!("a frequency grid needs 2 points, got {}", nu.len()));
        }
        if let Some(i) = nu.windows(2).position(|w| !(w[0] > 0.0 && w[0] < w[1] && w[1].is_finite())) {
            return domain(format!("frequency grid not ascending at {i}: {:e}, {:e}", nu[i], nu[i + 1]));
        }
        let last = nu[nu.len() - 1];
        if nu[0] > a || last < b {
            return domain(format!("grid covers {:e} to {last:e} Hz, the bands need {a:e} to {b:e} Hz", nu[0]));
        }
        let kinks: Vec<f64> = nu.iter().rev().map(|n| C_A / n).collect();
        let grid = nu.to_vec();
        let basis = |x: f64, put: &mut dyn FnMut(usize, f64)| {
            let i = grid.partition_point(|&g| g <= x).clamp(1, grid.len() - 1);
            let t = (x / grid[i - 1]).ln() / (grid[i] / grid[i - 1]).ln();
            put(i - 1, 1.0 - t);
            put(i, t);
        };
        FastPhot::compile(bands, ext, system, vega, grid.clone(), &kinks, &basis, false)
    }

    #[allow(clippy::too_many_arguments)]
    fn compile(
        bands: &[Passband],
        ext: &Extinction,
        system: MagSystem,
        vega: &Vega,
        nodes: Vec<f64>,
        kinks: &[f64],
        basis: &dyn Fn(f64, &mut dyn FnMut(usize, f64)),
        smooth: bool,
    ) -> Result<FastPhot> {
        if bands.is_empty() || bands.len() > MAX_BANDS {
            return domain(format!("1 to {MAX_BANDS} bands, got {}", bands.len()));
        }
        let stride = nodes.len().next_multiple_of(4);
        let mut out = FastPhot {
            names: bands.iter().map(|b| b.id().name()).collect(),
            weights: vec![0.0; bands.len() * TERMS * stride],
            stride,
            offset: Vec::new(),
            log_norm: Vec::new(),
            z_max: 0.0,
            quadrature: 0.0,
            smooth,
            wide: has_wide(),
            nodes,
        };
        let pair = Pair::default();
        for (ib, band) in bands.iter().enumerate() {
            let (lo, hi) = band.support();
            let knots = crate::passband::merge_knots(&[band.knots(), kinks], lo, hi);
            for w in knots.windows(2) {
                for (l, wl) in pair.nodes(w[0], w[1]) {
                    let t = band.throughput(l);
                    if t == 0.0 {
                        continue;
                    }
                    let nu = C_A / l;
                    let z = 0.2 * std::f64::consts::LN_10 * A_V_MAX * ext.a_lambda_over_a_v(l)?;
                    out.z_max = out.z_max.max(z);
                    let mut i = [0.0; TERMS];
                    bessel_i(z, &mut i);
                    let common = wl * t * nu * nu * nu * (-z).exp();
                    basis(nu, &mut |j, lj| {
                        let base = common * lj / (out.nodes[j] * out.nodes[j]);
                        for (m, im) in i.iter().enumerate() {
                            let c = match m {
                                0 => 1.0,
                                m if m % 2 == 1 => -2.0,
                                _ => 2.0,
                            };
                            out.weights[(ib * TERMS + m) * stride + j] += base * c * im;
                        }
                    });
                }
            }
            let norm = band.norm();
            let zero = band.zero_point(system, vega);
            out.log_norm.push(2.5 * norm.value.log10());
            out.offset.push(zero.value + 2.5 * norm.value.log10());
            // Quadrature bound taken from the slow path on a Rayleigh-Jeans spectrum.
            let r = band.mean_f_lambda(&|nu| nu * nu, ext, 0.5 * A_V_MAX)?;
            out.quadrature = out.quadrature.max(r.error / r.value + norm.error / norm.value + zero.error);
        }
        Ok(out)
    }

    pub fn bands(&self) -> usize {
        self.names.len()
    }

    pub fn names(&self) -> &[&'static str] {
        &self.names
    }

    /// Frequencies (Hz) at which the caller evaluates the spectrum.
    pub fn nodes_hz(&self) -> &[f64] {
        &self.nodes
    }

    /// Band integrals of a spectrum sampled at [`FastPhot::nodes_hz`].
    #[inline]
    pub fn moments(&self, f_nu: &[f64]) -> Result<Moments> {
        if f_nu.len() != self.nodes.len() {
            return domain(format!("{} fluxes for {} nodes", f_nu.len(), self.nodes.len()));
        }
        if !f_nu.iter().fold(true, |ok, f| ok & (*f >= 0.0) & (*f < f64::INFINITY)) {
            let i = f_nu.iter().position(|f| !(f.is_finite() && *f >= 0.0)).unwrap();
            return domain(format!("flux F_nu = {:e} at node {i}, nu = {:e} Hz", f_nu[i], self.nodes[i]));
        }
        let n = self.bands();
        let mut out = Moments::zero(n);
        #[cfg(target_arch = "x86_64")]
        if self.wide {
            // SAFETY: `wide` is set only when the CPU reports AVX2 and FMA.
            unsafe { moments_wide(&self.weights, f_nu, self.stride, &mut out.m[..n]) };
            return Ok(out);
        }
        moments_plain(&self.weights, f_nu, self.stride, &mut out.m[..n]);
        Ok(out)
    }

    #[inline]
    fn signal(m: &Moments, a_v: f64, out: &mut [f64; MAX_BANDS]) -> Result<()> {
        if !(0.0..=A_V_MAX).contains(&a_v) {
            return domain(format!("A_V = {a_v} outside the certified range [0, {A_V_MAX}]"));
        }
        let t = 2.0 * a_v / A_V_MAX - 1.0;
        let mut cheb = [1.0; TERMS];
        cheb[1] = t;
        for k in 2..TERMS {
            cheb[k] = 2.0 * t * cheb[k - 1] - cheb[k - 2];
        }
        for (o, row) in out.iter_mut().zip(&m.m[..m.bands]) {
            *o = row.iter().zip(&cheb).map(|(a, b)| a * b).sum();
        }
        Ok(())
    }

    /// Magnitudes from precomputed moments.
    #[inline]
    pub fn mags_from_moments(&self, m: &Moments, a_v: f64, mags: &mut [f64]) -> Result<()> {
        let n = self.bands();
        if m.bands != n || mags.len() < n {
            return domain(format!("{} moment rows and room for {} magnitudes, need {n}", m.bands, mags.len()));
        }
        let mut s = [0.0; MAX_BANDS];
        FastPhot::signal(m, a_v, &mut s)?;
        for b in 0..n {
            if !(s[b] > 0.0 && s[b].is_finite()) {
                return domain(format!("{}: band signal {:e} has no magnitude", self.names[b], s[b]));
            }
            mags[b] = self.offset[b] - 2.5 / std::f64::consts::LN_10 * s[b].ln();
        }
        Ok(())
    }

    /// One magnitude per band, no allocation.
    #[inline]
    pub fn mags_into(&self, f_nu: &[f64], a_v: f64, mags: &mut [f64]) -> Result<()> {
        let m = self.moments(f_nu)?;
        self.mags_from_moments(&m, a_v, mags)
    }

    /// Band means of `F_lambda`, erg s^-1 cm^-2 A^-1.
    pub fn f_lambda(&self, f_nu: &[f64], a_v: f64) -> Result<Vec<f64>> {
        let m = self.moments(f_nu)?;
        let mut s = [0.0; MAX_BANDS];
        FastPhot::signal(&m, a_v, &mut s)?;
        Ok((0..self.bands()).map(|b| s[b] * 10f64.powf(-0.4 * self.log_norm[b])).collect())
    }

    /// Largest ratio of the sum of absolute terms to the result, for a flat `F_nu/nu^2`.
    fn condition(&self) -> f64 {
        let mut worst: f64 = 1.0;
        for a_v in [0.0, 0.5 * A_V_MAX, A_V_MAX] {
            let t = 2.0 * a_v / A_V_MAX - 1.0;
            for b in 0..self.bands() {
                let (mut sum, mut abs) = (0.0, 0.0);
                for m in 0..TERMS {
                    let tm = (m as f64 * t.acos()).cos();
                    for (j, nu) in self.nodes.iter().enumerate() {
                        let v = tm * self.weights[(b * TERMS + m) * self.stride + j] * nu * nu;
                        sum += v;
                        abs += v.abs();
                    }
                }
                worst = worst.max(abs / sum);
            }
        }
        worst
    }

    fn certificate(&self, spectrum: f64) -> Certificate {
        Certificate {
            spectrum,
            extinction: extinction_tail(self.z_max),
            quadrature: self.quadrature,
            rounding: (self.nodes.len() + TERMS + 8) as f64 * f64::EPSILON * self.condition(),
        }
    }

    /// Bound for every positive mixture of Planck spectra with temperatures (observer frame)
    /// of at least `t_min` K, any `0 <= A_V <= 0.5`.
    ///
    /// `h(nu) = x/(e^x - 1)`, `x = h nu/kT`, has its nearest poles at `x = +-2 pi i`. On an ellipse
    /// with foci at the ends of the range and semi-axis sum `rho` inside them, Chebyshev
    /// interpolation of degree `n - 1` errs by at most `4 M rho^{1-n}/(rho - 1)`, `M = max |h|` on
    /// the ellipse: the aliasing formula turns interpolation coefficients into sums of Taylor
    /// coefficients of `h((u + 1/u)/2)`, each at most `2 M rho^-k` by Cauchy. Hotter spectra have
    /// farther poles, so `t_min` is the worst case. The bound is divided by the
    /// smallest `h` in the range.
    pub fn certify_planck(&self, t_min: f64) -> Result<Certificate> {
        if !self.smooth {
            return domain("on_grid integrates its own interpolant; it has no Planck certificate");
        }
        if !(t_min > 0.0 && t_min.is_finite()) {
            return domain(format!("t_min = {t_min} K"));
        }
        let n = self.nodes.len() as i32;
        let c = (std::f64::consts::PI / (2.0 * n as f64)).cos();
        let (first, last) = (self.nodes[0], self.nodes[self.nodes.len() - 1]);
        let (mid, half) = (0.5 * (first + last), 0.5 * (last - first) / c);
        let s = cgs::H / (cgs::K_B * t_min);
        let h_min = {
            let x = s * (mid + half);
            x / x.exp_m1()
        };
        let mut best = f64::INFINITY;
        for i in 1..400 {
            let rho = 1.0 + 0.05 * 1.03f64.powi(i);
            let (ea, eb) = (0.5 * (rho + 1.0 / rho), 0.5 * (rho - 1.0 / rho));
            if s * half * eb >= 0.99 * 2.0 * std::f64::consts::PI {
                break;
            }
            let mut max: f64 = 0.0;
            for k in 0..=720 {
                let th = std::f64::consts::PI * k as f64 / 720.0;
                let (re, im) = (s * (mid + half * ea * th.cos()), s * half * eb * th.sin());
                let (er, ei) = (re.exp() * im.cos() - 1.0, re.exp() * im.sin());
                let d = er.hypot(ei);
                if d > 1e-12 {
                    max = max.max(re.hypot(im) / d);
                }
            }
            // 5 percent covers the sampling of a maximum of a function with this few features.
            best = best.min(4.0 * 1.05 * max * rho.powi(1 - n) / (rho - 1.0));
        }
        Ok(self.certificate(best / h_min))
    }

    /// Bound for the piecewise spectrum defined by [`FastPhot::on_grid`].
    pub fn certify_grid(&self) -> Result<Certificate> {
        if self.smooth {
            return domain("smooth() needs certify_planck or error_bound_smooth");
        }
        Ok(self.certificate(0.0))
    }

    /// Error estimate for one arbitrary smooth spectrum: the last four Chebyshev
    /// coefficients of `F_nu/nu^2`, which for a geometrically converging series exceed the
    /// remainder, over its smallest nodal value. An estimate, not a proof: a line narrower
    /// than the node spacing is invisible to it. Use `on_grid` for those.
    pub fn error_bound_smooth(&self, f_nu: &[f64]) -> Result<Bounded> {
        if !self.smooth || f_nu.len() != self.nodes.len() {
            return domain(format!("{} fluxes for {} nodes", f_nu.len(), self.nodes.len()));
        }
        let n = self.nodes.len();
        let h: Vec<f64> = f_nu.iter().zip(&self.nodes).map(|(f, nu)| f / (nu * nu)).collect();
        let mut tail = 0.0;
        for k in n - 4..n {
            let c: f64 = h
                .iter()
                .enumerate()
                .map(|(j, h)| h * (std::f64::consts::PI * k as f64 * (j as f64 + 0.5) / n as f64).cos())
                .sum();
            tail += (2.0 / n as f64 * c).abs();
        }
        let min = h.iter().copied().fold(f64::MAX, f64::min);
        let spectrum = if min > 0.0 { tail / min } else { f64::INFINITY };
        Ok(Bounded { value: self.certificate(spectrum).total(), error: 0.0 })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 2 e^z sum_{m >= 10} I_m(z), from scipy.special.iv.
    #[test]
    fn extinction_tail_matches_scipy() {
        for (z, want) in [(0.3, 4.358240502480234e-15), (1.0, 1.567496432683019e-09), (2.5, 8.102709566564225e-05)] {
            let got = extinction_tail(z);
            println!("tail({z}) = {got:e}, expected {want:e}");
            assert!((got / want - 1.0).abs() < 1e-12);
        }
    }

    /// Both kernels, on integers, where they must agree exactly; 11 nodes leave a remainder of 3.
    #[test]
    fn moment_kernels_agree_with_the_definition() {
        let (n, stride, bands) = (11, 12, 2);
        let w: Vec<f64> = (0..bands * TERMS * stride).map(|i| ((i * 37) % 101) as f64 - 50.0).collect();
        let f: Vec<f64> = (0..n).map(|i| ((i * 7) % 13) as f64).collect();
        let mut want = vec![[0.0; TERMS]; bands];
        for b in 0..bands {
            for m in 0..TERMS {
                for i in 0..n {
                    want[b][m] += w[(b * TERMS + m) * stride + i] * f[i];
                }
            }
        }
        let mut got = vec![[0.0; TERMS]; bands];
        moments_plain(&w, &f, stride, &mut got);
        assert_eq!(got, want);
        #[cfg(target_arch = "x86_64")]
        if has_wide() {
            let mut got = vec![[0.0; TERMS]; bands];
            // SAFETY: the features were just detected.
            unsafe { moments_wide(&w, &f, stride, &mut got) };
            assert_eq!(got, want);
        }
    }

    #[test]
    fn bessel_series_reproduces_the_exponential() {
        let mut worst: f64 = 0.0;
        for z in [0.0, 0.1, 0.9, 2.5] {
            let mut i = [0.0; 40];
            bessel_i(z, &mut i);
            for t in [-1.0_f64, -0.3, 0.0, 0.7, 1.0] {
                let mut s = i[0];
                for (m, im) in i.iter().enumerate().skip(1) {
                    s += 2.0 * (-1f64).powi(m as i32) * im * (m as f64 * t.acos()).cos();
                }
                worst = worst.max((s / (-z * t).exp() - 1.0).abs());
            }
        }
        // At t = 1 the alternating sum cancels from e^z to e^-z: e^5 = 148 at z = 2.5, times eps.
        let tol = 148.0 * f64::EPSILON;
        println!("sum I_m T_m against e^-zt: worst relative error {worst:.1e}, tolerance {tol:.1e}");
        assert!(worst < tol);
    }
}
