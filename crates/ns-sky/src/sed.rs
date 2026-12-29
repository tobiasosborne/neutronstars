//! Spectral shapes on a fixed frequency grid.
//!
//! A shape is F_nu / <F_nu>_G, dimensionless, sampled uniformly in ln(nu) and
//! linear in between. All synthetic photometry is done with the same
//! interpolant (`BandWeights`), so what is matched is what a consumer sees.

use crate::astro::C_M_S;
use crate::photometry::*;

pub const N_NU: usize = 232;
pub const LAMBDA_MIN: f64 = 200.0;
pub const LAMBDA_MAX: f64 = 2000.0;
/// const.planck / const.boltzmann, s K
const H_OVER_K: f64 = 6.626_070_15e-34 / 1.380_649e-23;

/// ln(nu/Hz) of node 0 and the step.
pub fn ln_nu_axis() -> (f64, f64) {
    let (a, b) = ((C_NM_S / LAMBDA_MAX).ln(), (C_NM_S / LAMBDA_MIN).ln());
    (a, (b - a) / (N_NU - 1) as f64)
}
pub fn nu_grid() -> Vec<f64> {
    let (a, h) = ln_nu_axis();
    (0..N_NU).map(|i| (a + h * i as f64).exp()).collect()
}
/// Wavelength of node i, nm.
pub fn lambda_node(i: usize) -> f64 {
    let (a, h) = ln_nu_axis();
    C_NM_S / (a + h * i as f64).exp()
}

/// Interval and fraction of `nu` on the grid; asserts the domain.
#[inline]
pub fn locate(nu: f64) -> (usize, f64) {
    let (a, h) = ln_nu_axis();
    let t = (nu.ln() - a) / h;
    assert!(t >= -1e-9 && t <= (N_NU - 1) as f64 + 1e-9, "nu = {nu:e} Hz outside the 200..2000 nm grid");
    let i = (t.max(0.0) as usize).min(N_NU - 2);
    (i, t - i as f64)
}

/// <F_nu>_X = sum_k w[X][k] F_nu(nu_k): `obs.gaia-synthetic-mean-fluxes` for the
/// piecewise-linear interpolant. With f_lambda = F_nu c/lambda^2 the AB mean is
/// the average of F_nu weighted by S/lambda dlambda.
pub struct BandWeights {
    pub w: [[f64; N_NU]; 3],
}

impl BandWeights {
    pub fn new(pb: &Passbands) -> Self {
        let mut w = [[0.0; N_NU]; 3];
        for (b, wb) in w.iter_mut().enumerate() {
            let mut tot = 0.0;
            for (l, s) in pb.lambda.iter().zip(&pb.s[b]) {
                if *s == 0.0 {
                    continue;
                }
                let q = s / l;
                let (i, f) = locate(C_NM_S / l);
                wb[i] += q * (1.0 - f);
                wb[i + 1] += q * f;
                tot += q;
            }
            wb.iter_mut().for_each(|v| *v /= tot);
        }
        Self { w }
    }
    #[inline]
    pub fn mean(&self, band: Band, f: &[f64]) -> f64 {
        self.w[band as usize].iter().zip(f).map(|(a, b)| a * b).sum()
    }
}

/// Planck B_nu up to a constant (`rt` lane owns the absolute law; only the shape matters here).
pub fn planck_shape(t: f64) -> Vec<f64> {
    nu_grid().iter().map(|nu| nu.powi(3) / (H_OVER_K * nu / t).exp_m1() * 1e-44).collect()
}

/// Resample an F_lambda spectrum (nm, per nm) onto the grid as F_nu, averaging
/// photons over each node's cell (nodes spaced 1 % apart).
pub fn from_f_lambda(x: &[f64], y: &[f64]) -> Vec<f64> {
    assert!(x[0] <= LAMBDA_MIN && x[x.len() - 1] >= LAMBDA_MAX, "spectrum {}..{} nm does not cover the grid", x[0], x[x.len() - 1]);
    from_f_lambda_partial(x, y)
}

/// The same; NaN at nodes whose cell is not covered by the spectrum.
pub fn from_f_lambda_partial(x: &[f64], y: &[f64]) -> Vec<f64> {
    let (_, h) = ln_nu_axis();
    let cum: Vec<f64> = std::iter::once(0.0)
        .chain(x.windows(2).zip(y.windows(2)).scan(0.0, |a, (x, y)| {
            *a += 0.5 * (y[0] + y[1]) * (x[1] - x[0]);
            Some(*a)
        }))
        .collect();
    let (first, last) = (x[0], x[x.len() - 1]);
    let at = |t: f64| {
        let i = x.partition_point(|v| *v <= t).clamp(1, x.len() - 1) - 1;
        let d = t - x[i];
        let dx = x[i + 1] - x[i];
        cum[i] + if dx > 0.0 { d * (y[i] + 0.5 * (y[i + 1] - y[i]) / dx * d) } else { 0.0 }
    };
    (0..N_NU)
        .map(|i| {
            let l = lambda_node(i);
            let (lo, hi) = ((l * (-0.5 * h).exp()).max(LAMBDA_MIN), (l * (0.5 * h).exp()).min(LAMBDA_MAX));
            if lo < first || hi > last {
                return f64::NAN;
            }
            // band energy / dnu
            (at(hi) - at(lo)) / (C_NM_S / lo - C_NM_S / hi)
        })
        .collect()
}

/// The two smooth directions in which a base spectrum may bend to match a
/// star's colours: x and x^2 with x = ln(lambda/620 nm), frozen outside the
/// passbands (330..1050 nm) so that the tails keep the slope of the base.
fn bend(i: usize) -> [f64; 2] {
    let x = (lambda_node(i).clamp(330.0, 1050.0) / 620.0).ln();
    [x, x * x]
}

/// Find F_nu = A base exp(a x + b x^2) with <F>_G = 1, <F>_BP = `bp`, <F>_RP = `rp`.
/// Newton with step halving. Returns the shape and (a, b), or None if the
/// colours are unreachable by a gentle bend: nowhere more than `max_bend` in ln F.
/// (A blend of two stars in the BP/RP windows asks for more; no single
/// spectrum has its three fluxes.)
pub fn solve_shape(w: &BandWeights, base: &[f64], bp: f64, rp: f64, max_bend: f64) -> Option<(Vec<f64>, [f64; 2])> {
    if !(bp > 0.0 && rp > 0.0 && bp.is_finite() && rp.is_finite()) {
        return None;
    }
    let basis: Vec<[f64; 2]> = (0..N_NU).map(bend).collect();
    let (tb, tr) = (bp.ln(), rp.ln());
    // moments m[X][j] = <F * {1, x, x^2}>_X
    let eval = |c: [f64; 2]| -> ([f64; 2], [[f64; 2]; 2]) {
        let mut m = [[0.0; 3]; 3];
        for i in 0..N_NU {
            let f = base[i] * (c[0] * basis[i][0] + c[1] * basis[i][1]).exp();
            for (b, mb) in m.iter_mut().enumerate() {
                let v = w.w[b][i] * f;
                mb[0] += v;
                mb[1] += v * basis[i][0];
                mb[2] += v * basis[i][1];
            }
        }
        let d = |b: usize, j: usize| m[b][j] / m[b][0] - m[0][j] / m[0][0];
        ([(m[1][0] / m[0][0]).ln() - tb, (m[2][0] / m[0][0]).ln() - tr], [[d(1, 1), d(1, 2)], [d(2, 1), d(2, 2)]])
    };
    let mut c = [0.0; 2];
    let (mut r, mut j) = eval(c);
    'newton: for _ in 0..80 {
        let e = r[0].hypot(r[1]);
        if e < 1e-13 {
            break;
        }
        let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
        let s = [-(r[0] * j[1][1] - r[1] * j[0][1]) / det, -(r[1] * j[0][0] - r[0] * j[1][0]) / det];
        let mut k = (2.0 / s[0].hypot(s[1])).min(1.0);
        loop {
            let t = [c[0] + k * s[0], c[1] + k * s[1]];
            let (r2, j2) = eval(t);
            if r2[0].hypot(r2[1]) < e {
                (c, r, j) = (t, r2, j2);
                break;
            }
            k *= 0.5;
            if k < 1e-6 {
                // stalled: accept only if already at rounding level
                r = if e < 1e-10 { [0.0; 2] } else { r };
                break 'newton;
            }
        }
    }
    let bent = basis.iter().map(|x| (c[0] * x[0] + c[1] * x[1]).abs()).fold(0.0, f64::max);
    (r[0].hypot(r[1]) < 1e-10 && bent <= max_bend).then(|| (finish(w, base, &basis, c), c))
}

fn finish(w: &BandWeights, base: &[f64], basis: &[[f64; 2]], c: [f64; 2]) -> Vec<f64> {
    let f: Vec<f64> = base.iter().zip(basis).map(|(b, x)| b * (c[0] * x[0] + c[1] * x[1]).exp()).collect();
    let g = w.mean(Band::G, &f);
    f.iter().map(|v| v / g).collect()
}

const _: () = assert!(C_M_S > 0.0);
