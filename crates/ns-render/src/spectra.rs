//! Spectra on a common logarithmic frequency grid, and their Doppler-shifted
//! values at the frame's frequencies.

use crate::simd::{F8, axpy, blend, groups, lane, put};
use rayon::prelude::*;

/// Spectra sampled at ln(nu) = ln_nu0 + k dln_nu, k < n_nu, rest frame of the
/// star.
#[derive(Clone, Debug)]
pub struct SpectralLibrary {
    pub ln_nu0: f64,
    pub dln_nu: f64,
    pub n_nu: usize,
    /// `n_nu` values per spectrum.
    pub spectra: Vec<f32>,
    pub interp: Interp,
}

/// Between samples in ln(nu).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Interp {
    /// Piecewise linear: never negative, and what `ns-sky` defines its shapes by.
    Linear,
    /// 4-point Lagrange, for smooth tabulated functions.
    Cubic,
}

/// Interpolation stencil: first index and four weights.
#[derive(Clone, Copy)]
pub struct Stencil {
    pub i: usize,
    pub w: [f32; 4],
}

impl SpectralLibrary {
    #[track_caller]
    pub fn new(nu_lo: f64, nu_hi: f64, n_nu: usize, spectra: Vec<f32>, interp: Interp) -> Self {
        if let Some(p) = spectra.iter().position(|v| *v < 0.0) {
            panic!("spectrum {} sample {} is {}", p / n_nu, p % n_nu, spectra[p]);
        }
        Self::signed(nu_lo, nu_hi, n_nu, spectra, interp)
    }
    /// A basis whose members may be negative; only their sums are radiances.
    #[track_caller]
    pub fn signed(nu_lo: f64, nu_hi: f64, n_nu: usize, spectra: Vec<f32>, interp: Interp) -> Self {
        assert!(nu_lo > 0.0 && nu_hi > nu_lo && n_nu >= 4, "bad spectral grid [{nu_lo:e}, {nu_hi:e}] x {n_nu}");
        assert!(spectra.len() % n_nu == 0, "{} values is not a multiple of {n_nu}", spectra.len());
        if let Some(p) = spectra.iter().position(|v| !v.is_finite()) {
            panic!("spectrum {} sample {} is {}", p / n_nu, p % n_nu, spectra[p]);
        }
        SpectralLibrary { ln_nu0: nu_lo.ln(), dln_nu: (nu_hi / nu_lo).ln() / (n_nu - 1) as f64, n_nu, spectra, interp }
    }
    /// Tabulate functions of nu [Hz] on a grid of `n_nu` samples.
    pub fn tabulate(nu_lo: f64, nu_hi: f64, n_nu: usize, n: usize, f: impl Fn(usize, f64) -> f64) -> Self {
        let d = (nu_hi / nu_lo).ln() / (n_nu - 1) as f64;
        let mut v = Vec::with_capacity(n * n_nu);
        for s in 0..n {
            for k in 0..n_nu {
                v.push(f(s, nu_lo * (d * k as f64).exp()) as f32);
            }
        }
        Self::signed(nu_lo, nu_hi, n_nu, v, Interp::Cubic)
    }
    pub fn len(&self) -> usize {
        self.spectra.len() / self.n_nu
    }
    pub fn is_empty(&self) -> bool {
        self.spectra.is_empty()
    }
    pub fn nu(&self, k: usize) -> f64 {
        (self.ln_nu0 + self.dln_nu * k as f64).exp()
    }
    /// Raises when `nu` is outside the grid: no extrapolation.
    #[track_caller]
    pub fn stencil(&self, nu: f64) -> Stencil {
        let u = (nu.ln() - self.ln_nu0) / self.dln_nu;
        let last = (self.n_nu - 1) as f64;
        assert!(u >= -1e-9 && u <= last + 1e-9, "nu = {nu:e} Hz is outside the spectral grid [{:e}, {:e}] Hz", self.nu(0), self.nu(self.n_nu - 1));
        let i = (u.floor() as isize - 1).clamp(0, self.n_nu as isize - 4) as usize;
        let t = u - i as f64;
        if self.interp == Interp::Linear {
            let k = (t.floor().max(0.0) as usize).min(2);
            let f = (t - k as f64).clamp(0.0, 1.0) as f32;
            let mut w = [0.0; 4];
            (w[k], w[k + 1]) = (1.0 - f, f);
            return Stencil { i, w };
        }
        let (a, b, c, d) = (t, t - 1.0, t - 2.0, t - 3.0);
        let (w0, w2, w3) = ((-b * c * d / 6.0) as f32, (-a * b * d / 2.0) as f32, (a * b * c / 6.0) as f32);
        // The rounded weights still add up to one.
        Stencil { i, w: [w0, 1.0 - (w0 + w2 + w3), w2, w3] }
    }
    #[inline(always)]
    pub fn apply(spec: &[f32], s: &Stencil) -> f32 {
        spec[s.i] * s.w[0] + spec[s.i + 1] * s.w[1] + spec[s.i + 2] * s.w[2] + spec[s.i + 3] * s.w[3]
    }
    pub fn eval(&self, spec: usize, nu: f64) -> f64 {
        Self::apply(&self.spectra[spec * self.n_nu..][..self.n_nu], &self.stencil(nu)) as f64
    }
}

/// Step of the Doppler grid in ln(D) for cubic spectra.
const STEP: f64 = 0.012;

/// S_spec(nu_b/D_tot) at the frame's frequencies, D_tot = D_b/lapse.
///
/// Piecewise linear spectra are carried exactly. With `s` the shift -ln(D_b) in
/// samples of the library's logarithmic grid, band `b` sits at u_b = i_b + f_b
/// + s. Row `k` of a spectrum holds the samples i_b + k of all bands, so every
/// star reads its value between samples from three neighbouring rows, whatever
/// its shift. Smooth cubic spectra, of which there are few, are tabulated over
/// D_b.
pub struct ShiftTable<const NB: usize> {
    /// Fraction f_b, and the factor from ln(D_b) to samples.
    frac: [f32; NB],
    per_ln_d: f32,
    /// Shift of row 0.
    k0: i32,
    linear: bool,
    d0: f32,
    inv_dd: f32,
    /// Rows per spectrum.
    n_row: usize,
    pub n_spec: usize,
    /// [spec][row][band]
    v: Vec<[f32; NB]>,
}

impl<const NB: usize> ShiftTable<NB> {
    /// `d_lo`, `d_hi`: range of D_b over the image.
    #[track_caller]
    pub fn new(lib: &SpectralLibrary, nu: &[f64; NB], lapse: f64, (d_lo, d_hi): (f64, f64)) -> Self {
        assert!(d_lo > 0.0 && d_hi > d_lo, "bad range of Doppler factors [{d_lo}, {d_hi}]");
        for n in nu {
            // Raises when a shifted frequency leaves the grid.
            (lib.stencil(n * lapse / d_lo), lib.stencil(n * lapse / d_hi));
        }
        let u = nu.map(|n| ((n * lapse).ln() - lib.ln_nu0) / lib.dln_nu);
        let k0 = (-d_hi.ln() / lib.dln_nu).floor() as i32;
        let linear = lib.interp == Interp::Linear;
        let mut t = ShiftTable {
            frac: u.map(|u| (u - u.floor()) as f32),
            per_ln_d: (1.0 / lib.dln_nu) as f32,
            k0,
            linear,
            d0: d_lo as f32,
            inv_dd: 0.0,
            n_row: 0,
            n_spec: lib.len(),
            v: vec![],
        };
        if linear {
            // One row beyond each end takes up the rounding of f32.
            t.k0 -= 1;
            t.n_row = ((-d_lo.ln() / lib.dln_nu).floor() as i32 - t.k0) as usize + 4;
            let i0 = u.map(|u| u.floor() as i32 + t.k0);
            let (n_row, last) = (t.n_row, lib.n_nu as i32 - 1);
            // Rows past the end of the grid carry no weight.
            let idx: Vec<[usize; NB]> = (0..n_row as i32).map(|k| i0.map(|i| (i + k).clamp(0, last) as usize)).collect();
            t.v = vec![[0f32; NB]; n_row * lib.len()];
            t.v.par_chunks_mut(n_row * 256).zip(lib.spectra.par_chunks(lib.n_nu * 256)).for_each(|(out, sp)| {
                for (out, sp) in out.chunks_exact_mut(n_row).zip(sp.chunks_exact(lib.n_nu)) {
                    for (o, i) in out.iter_mut().zip(&idx) {
                        *o = i.map(|i| sp[i]);
                    }
                }
            });
            return t;
        }
        t.n_row = ((d_hi / d_lo).ln() / STEP).ceil() as usize + 4;
        let dd = (d_hi - d_lo) / (t.n_row - 1) as f64;
        t.inv_dd = (1.0 / dd) as f32;
        let st: Vec<[Stencil; NB]> = (0..t.n_row).map(|i| nu.map(|n| lib.stencil(n * lapse / (d_lo + dd * i as f64)))).collect();
        t.v = lib.spectra.chunks_exact(lib.n_nu).flat_map(|sp| st.iter().map(|st| std::array::from_fn(|b| SpectralLibrary::apply(sp, &st[b])))).collect();
        t
    }
    /// The caller guarantees that `d_b`, with logarithm `ln_d`, lies in the
    /// range given to `new`.
    #[inline(always)]
    pub fn at(&self, spec: usize, d_b: f32, ln_d: f32) -> [f32; NB] {
        if self.linear {
            let s = -ln_d * self.per_ln_d;
            let fl = s.floor();
            let k = (fl as i32 - self.k0) as usize;
            debug_assert!(k + 2 < self.n_row, "ln(D_b) = {ln_d} is outside the table");
            let r = &self.v[spec * self.n_row + k..][..3];
            let (t, one) = (F8::splat(s - fl), F8::splat(1.0));
            let mut o = [0f32; NB];
            for c in 0..groups::<NB>() {
                // u in [0, 2): between rows 0 and 1, or between 1 and 2.
                let u = lane(&self.frac, c).add(t);
                let (r0, r1, r2) = (lane(&r[0], c), lane(&r[1], c), lane(&r[2], c));
                let low = u.lt(one);
                let (a, b, f) = (low.select(r0, r1), low.select(r1, r2), low.select(u, u.sub(one)));
                put(&mut o, c, b.mul_add(f, a.mul(one.sub(f))));
            }
            return o;
        }
        let u = (d_b - self.d0) * self.inv_dd;
        debug_assert!(u > -0.01 && u < self.n_row as f32 - 0.99, "D_b = {d_b} is outside the table");
        let i = ((u as i32) - 1).clamp(0, self.n_row as i32 - 4);
        let t = u - i as f32;
        let (a, b, c, d) = (t, t - 1.0, t - 2.0, t - 3.0);
        let (w0, w2, w3) = (b * c * d * (-1.0 / 6.0), a * b * d * -0.5, a * b * c * (1.0 / 6.0));
        let w1 = 1.0 - (w0 + w2 + w3);
        let r = &self.v[spec * self.n_row + i as usize..][..4];
        blend([&r[0], &r[1], &r[2], &r[3]], [w0, w1, w2, w3])
    }

    /// sum_c weight[c] S_c at one shift: a mixture of all spectra.
    #[inline(always)]
    pub fn mix(&self, weight: &[f32], d_b: f32, ln_d: f32) -> [f32; NB] {
        assert_eq!(weight.len(), self.n_spec);
        let mut o = [0f32; NB];
        if !self.linear {
            for (c, w) in weight.iter().enumerate() {
                axpy(&mut o, &self.at(c, d_b, ln_d), *w);
            }
            return o;
        }
        let s = -ln_d * self.per_ln_d;
        let fl = s.floor();
        let k = (fl as i32 - self.k0) as usize;
        assert!(k + 2 < self.n_row, "ln(D_b) = {ln_d} is outside the table");
        // Mix the three rows, then interpolate as in `at`.
        let mut r = [[0f32; NB]; 3];
        for c in 0..groups::<NB>() {
            let mut m = [F8::splat(0.0); 3];
            for (sp, w) in self.v.chunks_exact(self.n_row).zip(weight) {
                let w = F8::splat(*w);
                for (m, row) in m.iter_mut().zip(&sp[k..k + 3]) {
                    *m = lane(row, c).mul_add(w, *m);
                }
            }
            for (r, m) in r.iter_mut().zip(m) {
                put(r, c, m);
            }
        }
        let (t, one) = (F8::splat(s - fl), F8::splat(1.0));
        for c in 0..groups::<NB>() {
            let u = lane(&self.frac, c).add(t);
            let low = u.lt(one);
            let (r0, r1, r2) = (lane(&r[0], c), lane(&r[1], c), lane(&r[2], c));
            let (a, b, f) = (low.select(r0, r1), low.select(r1, r2), low.select(u, u.sub(one)));
            put(&mut o, c, b.mul_add(f, a.mul(one.sub(f))));
        }
        o
    }
}
