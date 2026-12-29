//! Radiation and bound electrons: the response of every atomic state at one photon
//! frequency, and its thermal average.
//!
//! Truth: `opacity.h-moving-coupled-channels`, `opacity.bound-response`,
//! `eos.saha-moving-atoms`.
//!
//! The population of a state depends on `(rho, T)`, its response on frequency. The
//! populations are expanded once, for all frequencies, in products of Chebyshev
//! polynomials on panels of the `(ln rho, 1/T)` plane, where a Boltzmann factor is a
//! plain exponential. Contracting them with the responses at one frequency leaves
//! [`NB`] coefficients per panel and quantity: a thermal average over a thousand
//! moving states then costs one short scalar product.
//!
//! Absorption is simpler still. A photon does not ask whether thermodynamics counts an
//! electron as bound: every state absorbs with its bare Boltzmann factor, a function of
//! temperature alone, times the activity of the pairs.

use crate::atoms::{Atoms, KT_LOW, MARGIN, Pole, par};
use crate::constants::*;
use crate::dual::{D2, Real};
use crate::linalg::{C64, c64};
use crate::saha::{Balance, Saha};
use crate::special::Cheb;

/// Quantities that need the thermodynamic populations: dispersion and scattering.
const NQ: usize = 6;
/// Cross sections in cm^2 lie near the end of the single-precision range.
const SCALE: f64 = 1e24;
/// `NQ` rounded up to whole vectors.
const NL: usize = 8;
/// Stored coefficients: `NB` rounded up to whole vectors.
const NP: usize = 56;

/// `sum d2/(w - x)` averaged over a cell in which `w` moves by `+-dw h`.
///
/// Poles with a width stand for the continuum and for the resonances in it. Below the
/// lowest of them their imaginary parts must cancel; what the solver leaves there is
/// noise and is dropped.
pub(crate) fn cell_average(p: &[Pole], h: f64, x: f64) -> C64 {
    let (mut re, mut im, mut im_c, mut edge) = (0.0, 0.0, 0.0, f64::INFINITY);
    for p in p {
        // A width of exactly zero must stay below the real axis: +0 is the wrong branch.
        let (a, b, d) = (p.w.re - x, p.w.im.min(-1e-12), p.dw * h);
        let n = a * a + b * b;
        let (fr, fi) = if d * d < 1e-3 * n {
            // artanh(z)/z / (w - x) with z = d/(w - x)
            let (ir, ii) = (a / n, -b / n);
            let (sr, si) = (d * d * (ir * ir - ii * ii), 2.0 * d * d * ir * ii);
            let (mut r, mut i) = (1.0 / 9.0, 0.0);
            for c in [1.0 / 7.0, 0.2, 1.0 / 3.0, 1.0] {
                (r, i) = (r * sr - i * si + c, r * si + i * sr);
            }
            (r * ir - i * ii, r * ii + i * ir)
        } else {
            // Both arguments lie in the lower half plane, so the logarithms join up.
            let (u, v) = (a + d, a - d);
            (0.25 / d * ((u * u + b * b) / (v * v + b * b)).ln(), 0.5 / d * (b.atan2(u) - b.atan2(v)))
        };
        re += p.d2.re * fr - p.d2.im * fi;
        let y = p.d2.re * fi + p.d2.im * fr;
        if p.w.im == 0.0 {
            im += y;
        } else {
            im_c += y;
            // The rotated continuum starts at its threshold; a resonance has wings.
            edge = edge.min(a - 3.0 * (-p.w.im).min(0.03) - d.abs());
        }
    }
    c64(re, if edge > 0.0 { im } else { im + im_c })
}

/// Response of one atom, per polarisation -1, 0, +1.
#[derive(Clone, Debug, Default)]
pub struct Sections {
    /// Absorption without stimulated emission, cm^2.
    pub abs: Vec<[f64; 4]>,
    /// `4 pi P` in cm^3, then the scattering cross section in cm^2.
    pub rest: Vec<[f64; NL]>,
}

/// Response of every state at photon energy `hbar omega = w` Hartree, in the order of
/// the cells and levels of `a`.
pub fn sections(a: &Atoms, w: f64) -> Sections {
    let a2 = A0 * A0;
    let mut out = Sections::default();
    // Electron excitation to the next Landau level, left out of the coupled channels:
    // alpha = -1 at the electron cyclotron energy, strength a_m^2.
    let landau = |x: f64| 1.0 / (a.gamma * (a.gamma - x));
    for c in &a.cells {
        let h = 0.5 * (c.k[1] - c.k[0]);
        for l in &c.levels {
            let up: [C64; 3] = std::array::from_fn(|q| cell_average(&l.poles[q], h, w));
            // The counter-rotating half belongs to the opposite polarisation.
            let down: [C64; 3] = std::array::from_fn(|q| cell_average(&l.poles[2 - q], h, -w));
            let (mut s, mut o) = ([0.0; 4], [0.0; NL]);
            for q in 0..3 {
                let extra = match q {
                    0 => landau(w),
                    2 => landau(-w),
                    _ => 0.0,
                };
                let p = up[q] + down[q] + c64(extra, 0.0);
                let wing = if q == 1 { 0.0 } else { l.wing[q / 2].at(w) };
                s[q] = 4.0 * std::f64::consts::PI * ALPHA_F * w * (up[q].im - wing) * a2;
                o[q] = 4.0 * std::f64::consts::PI * p.re * a2 * A0;
                o[3 + q] = sigma_t() * w.powi(4) * p.norm2();
            }
            out.abs.push(s);
            out.rest.push(o);
        }
    }
    out
}

/// Chebyshev degrees kept: `i + j < DEG`.
const DEG: usize = 10;
/// Coefficients per panel of the absorption, a polynomial in `1/T`.
const NA: usize = 12;
/// Coefficients per panel.
pub const NB: usize = DEG * (DEG + 1) / 2;
/// Panel edges in `log10 rho`. States dissolve faster where it is dense.
const LG_RHO: [f64; 17] = [-8.0, -6.0, -5.0, -4.25, -3.5, -2.75, -2.0, -1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0];
/// Widest panel in `1/kT`, 1/Hartree.
const D_BETA: f64 = 0.15;
/// Lowest temperature, K.
pub const T_LOW: f64 = KT_LOW;
pub const RHO_LOW: f64 = 1e-8;

fn beta(t: f64) -> f64 {
    2.0 * RY / (KB * t)
}

/// Populations of all states as polynomials, and the ionisation balance behind them.
#[derive(Clone, Debug)]
pub struct Partial {
    pub atoms: Atoms,
    pub saha: Saha,
    b_lo: f64,
    db: f64,
    nt: usize,
    /// Share of each state among all atoms: `[panel][basis][state]`, flat.
    c: Vec<f64>,
    /// Bare Boltzmann weights, monomials on the panels: `[panel][power][state]`, flat.
    a: Vec<f64>,
    /// States off the nodes, for the certificate.
    probes: Vec<Probe>,
}
#[derive(Clone, Debug)]
pub struct Probe {
    pub rho: f64,
    pub t: f64,
    pub share: Vec<f64>,
    pub boltzmann: Vec<f64>,
}
/// Where a state `(rho, T)` lies in the panels.
#[derive(Clone, Copy, Debug)]
pub struct Place {
    panel: usize,
    /// Value, d/dln rho, d/dln T of each basis function.
    phi: [[f32; NP]; 3],
    /// Temperature panel and position in it.
    pt: usize,
    xt: D2,
    /// Atoms per cm^3 and per gram.
    pub n_h: D2,
    pub per_g: D2,
    /// [`Balance::activity`] per gram.
    pub pairs_per_g: D2,
}
/// Coefficients of the thermal averages at one frequency. Dispersion and scattering in
/// single precision: the rounding, 6e-8 of the largest value in a panel, is part of the
/// certificate.
#[derive(Clone, Debug)]
pub struct Averages {
    c: Vec<[[f32; NP]; NQ]>,
    a: Vec<[[f64; 3]; NA]>,
    /// Largest negative absorption that was set to zero, by probe and polarisation, cm^2.
    pub removed: Vec<[f64; 3]>,
    /// Exact averages at the probes.
    pub exact: Vec<Mean<f64>>,
}

/// Thermal averages per polarisation -1, 0, +1.
#[derive(Clone, Copy, Debug)]
pub struct Mean<R> {
    /// Absorption without stimulated emission summed with [`Saha::boltzmann`], cm^2:
    /// times the activity it is an absorption coefficient.
    pub abs: [R; 3],
    /// `4 pi P` in cm^3 and scattering in cm^2 per atom.
    pub chi: [R; 3],
    pub sca: [R; 3],
}

impl Partial {
    pub fn new(atoms: Atoms, b: f64) -> Result<Partial, String> {
        let saha = Saha::new(&atoms, b);
        if saha.t_max < 1.2 * T_LOW {
            return Err(format!("Partial: at B = {b} G the {} tabulated proton levels suffice only below {:.2e} K", atoms.levels, saha.t_max));
        }
        let (b_lo, b_hi) = (beta(saha.t_max), beta(T_LOW));
        let nt = ((b_hi - b_lo) / D_BETA).ceil() as usize;
        let db = (b_hi - b_lo) / nt as f64;
        let (n, nr) = (saha.len(), LG_RHO.len() - 1);
        let nodes = Cheb::nodes(-1.0, 1.0, DEG);
        // Values to coefficients in one variable.
        let to: Vec<Vec<f64>> = (0..DEG)
            .map(|j| {
                let mut e = vec![0.0; DEG];
                e[j] = 1.0;
                Cheb::from_nodes(-1.0, 1.0, &e).c
            })
            .collect();
        let c = par(nr * nt, |p| {
            let (r0, r1, b0) = (LG_RHO[p / nt], LG_RHO[p / nt + 1], b_lo + (p % nt) as f64 * db);
            let mut c = vec![0.0; NB * n];
            for (jr, xr) in nodes.iter().enumerate() {
                let rho = 10f64.powf(0.5 * (r0 + r1) + 0.5 * (r1 - r0) * xr);
                for (jt, xt) in nodes.iter().enumerate() {
                    let share = saha.shares(rho, beta(b0 + 0.5 * db * (1.0 + xt)));
                    for (k, (i, j)) in degrees().enumerate() {
                        let f = to[jt][i] * to[jr][j];
                        c[k * n..(k + 1) * n].iter_mut().zip(&share).for_each(|(c, s)| *c += f * s);
                    }
                }
            }
            c
        })
        .concat();
        // The same in one variable for the bare weights, down to monomials.
        let nodes = Cheb::nodes(-1.0, 1.0, NA);
        let to: Vec<Vec<f64>> = (0..NA)
            .map(|j| {
                let mut e = vec![0.0; NA];
                e[j] = 1.0;
                Cheb::from_nodes(-1.0, 1.0, &e).to_monomial()
            })
            .collect();
        let mut a = vec![0.0; nt * NA * n];
        for (p, a) in a.chunks_exact_mut(NA * n).enumerate() {
            for (j, x) in nodes.iter().enumerate() {
                let w = saha.boltzmann(beta(b_lo + (p as f64 + 0.5 * (1.0 + x)) * db));
                for k in 0..NA {
                    a[k * n..(k + 1) * n].iter_mut().zip(&w).for_each(|(a, w)| *a += to[j][k] * w);
                }
            }
        }
        let mut probes = vec![];
        for (i, r) in LG_RHO.windows(2).enumerate() {
            for k in 0..2 {
                // Spread over the temperature panels by a golden-ratio sequence.
                let x = (0.618_034 * (2 * i + k) as f64 + 0.03).fract();
                let (rho, t) = (10f64.powf(r[0] + (r[1] - r[0]) * [0.96, 0.31][k]), beta(b_lo + x * (b_hi - b_lo)));
                probes.push(Probe { rho, t, share: saha.shares(rho, t), boltzmann: saha.boltzmann(t) });
            }
        }
        Ok(Partial { atoms, saha, b_lo, db, nt, c, a, probes })
    }
    pub fn t_max(&self) -> f64 {
        self.saha.t_max
    }
    /// Highest photon energy, Hartree.
    pub fn w_max(&self) -> f64 {
        self.atoms.e_cut - MARGIN
    }
    pub fn probes(&self) -> &[Probe] {
        &self.probes
    }
    /// Locate `(rho, T)`, given the equilibrium there.
    pub fn place(&self, rho: f64, t: f64, b: &Balance) -> Result<Place, String> {
        let y = (beta(t) - self.b_lo) / self.db;
        let l = rho.log10();
        if !(-1e-9..=self.nt as f64 + 1e-9).contains(&y) || !(LG_RHO[0]..=LG_RHO[LG_RHO.len() - 1]).contains(&l) {
            return Err(format!("rho = {rho} g/cm^3, T = {t} K outside [1e-8, 1e3] x [{T_LOW:.2e}, {:.3e}]", self.t_max()));
        }
        let pt = (y.max(0.0) as usize).min(self.nt - 1);
        let pr = LG_RHO[1..LG_RHO.len() - 1].iter().filter(|&&e| e <= l).count();
        let (r0, r1) = (LG_RHO[pr], LG_RHO[pr + 1]);
        let xt = D2 { v: 2.0 * (y - pt as f64) - 1.0, r: 0.0, t: -2.0 * beta(t) / self.db };
        let xr = D2 { v: 2.0 * (l - r0) / (r1 - r0) - 1.0, r: 2.0 / ((r1 - r0) * std::f64::consts::LN_10), t: 0.0 };
        let (ft, fr) = (chebs(xt), chebs(xr));
        let mut phi = [[0.0; NP]; 3];
        for (k, (i, j)) in degrees().enumerate() {
            let f = ft[i] * fr[j];
            (phi[0][k], phi[1][k], phi[2][k]) = (f.v as f32, f.r as f32, f.t as f32);
        }
        let per_g = |n: D2| D2 { v: n.v / rho, r: (n.r - n.v) / rho, t: n.t / rho };
        Ok(Place { panel: pr * self.nt + pt, phi, pt, xt, n_h: b.n_h, per_g: per_g(b.n_h), pairs_per_g: per_g(b.activity) })
    }
    /// Thermal averages at photon energy `w` Hartree.
    pub fn averages(&self, w: f64) -> Averages {
        assert!(w > 0.0 && w <= self.w_max(), "Partial::averages: photon energy {w} Ha outside (0, {}]", self.w_max());
        let mut sec = sections(&self.atoms, w);
        let n = sec.abs.len();
        let before: Vec<[f64; 4]> = self.probes.iter().map(|p| contract(&sec.abs, &p.boltzmann)).collect();
        // Absorption cannot be negative. The solver leaves negative values where
        // complex-scaled poles cancel, far below threshold; their size is reported.
        sec.abs.iter_mut().flatten().for_each(|x| *x = x.max(0.0));
        let exact: Vec<Mean<f64>> = self
            .probes
            .iter()
            .map(|p| {
                let (a, o) = (contract(&sec.abs, &p.boltzmann), contract(&sec.rest, &p.share));
                Mean { abs: [a[0], a[1], a[2]], chi: [o[0], o[1], o[2]], sca: [o[3], o[4], o[5]] }
            })
            .collect();
        let removed = exact.iter().zip(&before).map(|(a, b)| std::array::from_fn(|q| a.abs[q] - b[q])).collect();
        let a = self
            .a
            .chunks_exact(NA * n)
            .map(|p| {
                std::array::from_fn(|k| {
                    let y = contract(&sec.abs, &p[k * n..(k + 1) * n]);
                    [y[0], y[1], y[2]]
                })
            })
            .collect();
        let c = self
            .c
            .chunks_exact(NB * n)
            .map(|p| {
                let mut o = [[0.0; NP]; NQ];
                for k in 0..NB {
                    let y = contract(&sec.rest, &p[k * n..(k + 1) * n]);
                    for q in 0..NQ {
                        o[q][k] = (y[q] * SCALE) as f32;
                    }
                }
                o
            })
            .collect();
        Averages { c, a, removed, exact }
    }
}

/// `sum_i x_i s_i` for every quantity.
fn contract<const N: usize>(x: &[[f64; N]], s: &[f64]) -> [f64; N] {
    assert_eq!(x.len(), s.len());
    let mut o = [[0.0; N]; 4];
    for (x, s) in x.chunks(4).zip(s.chunks(4)) {
        for (o, (x, s)) in o.iter_mut().zip(x.iter().zip(s)) {
            for q in 0..N {
                o[q] += x[q] * s;
            }
        }
    }
    std::array::from_fn(|q| o[0][q] + o[1][q] + o[2][q] + o[3][q])
}

/// Pairs `(i, j)` with `i + j < DEG`: degree in `1/T`, degree in `ln rho`.
fn degrees() -> impl Iterator<Item = (usize, usize)> {
    (0..DEG).flat_map(|i| (0..DEG - i).map(move |j| (i, j)))
}
fn chebs(x: D2) -> [D2; DEG] {
    let one = D2 { v: 1.0, r: 0.0, t: 0.0 };
    let mut o = [one; DEG];
    o[1] = x;
    for i in 2..DEG {
        let y = x * o[i - 1];
        o[i] = y + y - o[i - 2];
    }
    o
}

impl Averages {
    #[inline(always)]
    pub fn eval<R: Real>(&self, p: &Place) -> Mean<R> {
        let (mut v, mut d) = ([0.0; 3], [0.0; 3]);
        for c in self.a[p.pt].iter().rev() {
            for q in 0..3 {
                d[q] = d[q] * p.xt.v + v[q];
                v[q] = v[q] * p.xt.v + c[q];
            }
        }
        let c = &self.c[p.panel];
        let k = if R::DUAL { 3 } else { 1 };
        let mut o = [[0.0; NQ]; 3];
        #[cfg(target_arch = "x86_64")]
        if std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("fma") {
            // SAFETY: the processor has the features.
            unsafe { products_avx(c, &p.phi, k, &mut o) };
        } else {
            products(c, &p.phi, k, &mut o);
        }
        #[cfg(not(target_arch = "x86_64"))]
        products(c, &p.phi, k, &mut o);
        let dual = |q: usize| R::lift(D2 { v: o[0][q], r: o[1][q], t: o[2][q] });
        Mean {
            abs: std::array::from_fn(|q| R::lift(D2 { v: v[q], r: 0.0, t: d[q] * p.xt.t })),
            chi: std::array::from_fn(dual),
            sca: std::array::from_fn(|q| dual(3 + q)),
        }
    }
}

/// Scalar products of every row of `c` with `f[0..k]`, divided by [`SCALE`].
#[inline(always)]
fn products(c: &[[f32; NP]; NQ], f: &[[f32; NP]; 3], k: usize, out: &mut [[f64; NQ]; 3]) {
    for (f, out) in f.iter().zip(out).take(k) {
        for (c, o) in c.iter().zip(out) {
            let mut s = [0.0f32; 16];
            for (c, f) in c.chunks(16).zip(f.chunks(16)) {
                for (s, (c, f)) in s.iter_mut().zip(c.iter().zip(f)) {
                    *s += c * f;
                }
            }
            *o = s.iter().map(|&s| f64::from(s)).sum::<f64>() / SCALE;
        }
    }
}
/// [`products`] compiled for AVX2 and FMA.
///
/// # Safety
/// The processor must support both.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
unsafe fn products_avx(c: &[[f32; NP]; NQ], f: &[[f32; NP]; 3], k: usize, out: &mut [[f64; NQ]; 3]) {
    use std::arch::x86_64::*;
    const { assert!(NP.is_multiple_of(8)) };
    for (f, out) in f.iter().zip(out).take(k) {
        for (c, o) in c.as_chunks::<3>().0.iter().zip(out.as_chunks_mut::<3>().0) {
            // Three rows at once hide the latency of the additions.
            let mut s = [_mm256_setzero_ps(); 3];
            for i in (0..NP).step_by(8) {
                // SAFETY: i + 8 <= NP.
                unsafe {
                    let x = _mm256_loadu_ps(f.as_ptr().add(i));
                    for r in 0..3 {
                        s[r] = _mm256_fmadd_ps(x, _mm256_loadu_ps(c[r].as_ptr().add(i)), s[r]);
                    }
                }
            }
            for r in 0..3 {
                let d = _mm256_add_pd(_mm256_cvtps_pd(_mm256_castps256_ps128(s[r])), _mm256_cvtps_pd(_mm256_extractf128_ps::<1>(s[r])));
                let h = _mm_add_pd(_mm256_castpd256_pd128(d), _mm256_extractf128_pd::<1>(d));
                o[r] = _mm_cvtsd_f64(_mm_add_sd(h, _mm_unpackhi_pd(h, h))) * (1.0 / SCALE);
            }
        }
    }
}
