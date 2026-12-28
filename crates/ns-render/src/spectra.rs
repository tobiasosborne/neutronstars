//! Spectra on a common logarithmic frequency grid, and their Doppler-shifted
//! values at the frame's frequencies.

use rayon::prelude::*;

/// Spectra sampled at ln(nu) = ln_nu0 + k dln_nu, k < n_nu, rest frame of the
/// star. Between samples: 4-point Lagrange interpolation.
#[derive(Clone, Debug)]
pub struct SpectralLibrary {
    pub ln_nu0: f64,
    pub dln_nu: f64,
    pub n_nu: usize,
    /// `n_nu` values per spectrum.
    pub spectra: Vec<f32>,
}

/// Interpolation stencil: first index and four weights.
#[derive(Clone, Copy)]
pub struct Stencil {
    pub i: usize,
    pub w: [f32; 4],
}

impl SpectralLibrary {
    #[track_caller]
    pub fn new(nu_lo: f64, nu_hi: f64, n_nu: usize, spectra: Vec<f32>) -> Self {
        assert!(nu_lo > 0.0 && nu_hi > nu_lo && n_nu >= 4, "bad spectral grid [{nu_lo:e}, {nu_hi:e}] x {n_nu}");
        assert!(spectra.len() % n_nu == 0, "{} values is not a multiple of {n_nu}", spectra.len());
        if let Some(p) = spectra.iter().position(|v| !v.is_finite() || *v < 0.0) {
            panic!("spectrum {} sample {} is {}", p / n_nu, p % n_nu, spectra[p]);
        }
        SpectralLibrary { ln_nu0: nu_lo.ln(), dln_nu: (nu_hi / nu_lo).ln() / (n_nu - 1) as f64, n_nu, spectra }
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
        Self::new(nu_lo, nu_hi, n_nu, v)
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

/// Doppler nodes per frame.
pub const N_D: usize = 32;

/// S_spec(nu_b/D_tot) for every spectrum on a uniform grid of the camera boost
/// factor D_b (D_tot = D_b/lapse), with 4-point interpolation in D_b. Layout
/// [spec][i_d][band]: one lookup reads 4 consecutive rows.
pub struct ShiftTable<const NB: usize> {
    d0: f32,
    inv_dd: f32,
    pub n_spec: usize,
    v: Vec<[f32; NB]>,
}

impl<const NB: usize> ShiftTable<NB> {
    pub fn new(lib: &SpectralLibrary, nu: &[f64; NB], lapse: f64, (d_lo, d_hi): (f64, f64)) -> Self {
        let dd = (d_hi - d_lo) / (N_D - 1) as f64;
        let st: Vec<[Stencil; NB]> = (0..N_D)
            .map(|i| {
                let d_tot = (d_lo + dd * i as f64) / lapse;
                std::array::from_fn(|b| lib.stencil(nu[b] / d_tot))
            })
            .collect();
        let mut v = vec![[0f32; NB]; N_D * lib.len()];
        v.par_chunks_mut(N_D * 64).zip(lib.spectra.par_chunks(lib.n_nu * 64)).for_each(|(out, sp)| {
            for (out, sp) in out.chunks_exact_mut(N_D).zip(sp.chunks_exact(lib.n_nu)) {
                for (o, st) in out.iter_mut().zip(&st) {
                    for b in 0..NB {
                        o[b] = SpectralLibrary::apply(sp, &st[b]);
                    }
                }
            }
        });
        ShiftTable { d0: d_lo as f32, inv_dd: (1.0 / dd) as f32, n_spec: lib.len(), v }
    }
    /// The caller guarantees that `d_b` lies in the tabulated range.
    #[inline(always)]
    pub fn at(&self, spec: usize, d_b: f32) -> [f32; NB] {
        let u = (d_b - self.d0) * self.inv_dd;
        debug_assert!(u > -0.01 && u < N_D as f32 - 0.99, "D_b = {d_b} is outside the table");
        let i = ((u as i32) - 1).clamp(0, N_D as i32 - 4);
        let t = u - i as f32;
        let (a, b, c, d) = (t, t - 1.0, t - 2.0, t - 3.0);
        let (w0, w2, w3) = (b * c * d * (-1.0 / 6.0), a * b * d * -0.5, a * b * c * (1.0 / 6.0));
        let w1 = 1.0 - (w0 + w2 + w3);
        let r = &self.v[spec * N_D + i as usize..][..4];
        let mut o = [0f32; NB];
        for k in 0..NB {
            o[k] = r[0][k].mul_add(w0, r[1][k].mul_add(w1, r[2][k].mul_add(w2, r[3][k] * w3)));
        }
        o
    }
}
