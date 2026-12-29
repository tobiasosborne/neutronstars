//! Per-frame tables of the lens map, built from a [`RadialLens`].
//!
//! The deflection delta(theta) = theta - sky_angle(theta) behaves like
//! (r_g/r) cot(theta/2), so `delta tan(theta/2)` is smooth; it is interpolated
//! by Chebyshev series on panels in x = ln sin(theta/2). The critical impact
//! parameter, where the deflection diverges logarithmically, lies below the
//! limb, by 0.0057 in ln b for a star of 1.6 r_g: the panels start short there
//! and double in length, so that each is no longer than about twice its distance
//! from the singularity. The long ones resolve the change from grazing to
//! backward rays at any distance.
//! The inverse map
//! theta(Phi) is then tabulated as a cubic Hermite spline in
//! p = asinh(Phi/(2 theta_s)), which follows both branches (primary Phi > 0,
//! secondary Phi < 0) through the Einstein ring without a singularity.

use crate::optics::RadialLens;
use rayon::prelude::*;
use std::f64::consts::PI;

/// Terms per panel, length of the panel at the limb, longest panel.
const N_CHEB: usize = 20;
const PANEL_LIMB: f64 = 0.01;
const PANEL: f64 = 1.0;
const N_INV: usize = 3072;

pub struct LensTable {
    pub theta_limb: f64,
    /// Smallest signed sky angle that still reaches the camera.
    pub phi_min: f64,
    /// x at the limb, and the panel ends from there: 0, ..., -x0.
    x0: f64,
    ends: Vec<f64>,
    panels: Vec<[f64; N_CHEB]>,
    theta_s: f64,
    p0: f64,
    dp: f64,
    /// (theta, dtheta/dp) at uniform p.
    inv: Vec<(f64, f64)>,
    /// Largest residual of the forward series against the supplied lens, rad.
    pub residual: f64,
}

impl LensTable {
    pub fn new(lens: &dyn RadialLens) -> LensTable {
        let theta_limb = lens.theta_limb();
        assert!(theta_limb > 0.0 && theta_limb < 0.5 * PI, "theta_limb must be in (0, pi/2), got {theta_limb}");
        let x0 = (0.5 * theta_limb).sin().ln();
        let mut ends = vec![0.0];
        let mut len = PANEL_LIMB;
        while *ends.last().unwrap() < -x0 {
            let (a, rest) = (*ends.last().unwrap(), -x0 - ends.last().unwrap());
            // No sliver at the end.
            ends.push(if rest < 1.5 * len { -x0 } else { a + len });
            len = (2.0 * len).min(PANEL);
        }
        let g = |x: f64| {
            let th = (2.0 * x.min(0.0).exp().asin()).min(PI);
            let d = th - lens.sky_angle(th);
            assert!(d.is_finite(), "sky_angle({th}) is not finite");
            d * (0.5 * th).tan()
        };
        // Chebyshev nodes stay strictly inside the panels: at x = 0 tan
        // diverges while delta vanishes.
        let vals: Vec<f64> = (0..(ends.len() - 1) * N_CHEB)
            .into_par_iter()
            .map(|i| {
                let (p, j) = (i / N_CHEB, i % N_CHEB);
                let (a, w) = (x0 + ends[p], ends[p + 1] - ends[p]);
                g(a + 0.5 * w * (1.0 + (PI * (j as f64 + 0.5) / N_CHEB as f64).cos()))
            })
            .collect();
        let panels = vals
            .chunks_exact(N_CHEB)
            .map(|v| {
                std::array::from_fn(|k| {
                    let s: f64 = v.iter().enumerate().map(|(j, v)| v * (PI * k as f64 * (j as f64 + 0.5) / N_CHEB as f64).cos()).sum();
                    s * if k == 0 { 1.0 } else { 2.0 } / N_CHEB as f64
                })
            })
            .collect();
        let mut t = LensTable { theta_limb, phi_min: 0.0, x0, ends, panels, theta_s: 0.0, p0: 0.0, dp: 0.0, inv: vec![], residual: 0.0 };
        let check: Vec<(f64, f64)> = (0..48)
            .into_par_iter()
            .map(|i| {
                let th = (theta_limb * (PI / theta_limb).powf(i as f64 / 47.0)).min(PI);
                (th, (t.sky_angle(th) - lens.sky_angle(th)).abs())
            })
            .collect();
        for (th, e) in check {
            assert!(e < 1e-8 * th, "lens map is not resolved: residual {e:e} rad at theta = {th}, theta_limb = {theta_limb}");
            t.residual = t.residual.max(e);
        }
        t.phi_min = t.sky_angle(theta_limb);
        // Scale of the hyperbola theta = theta_s e^p: the Einstein radius if
        // there is one, never below a fraction of the limb.
        let (mut lo, mut hi) = (theta_limb, PI);
        if t.phi_min < 0.0 {
            for _ in 0..60 {
                let m = 0.5 * (lo + hi);
                if t.sky_angle(m) < 0.0 { lo = m } else { hi = m }
            }
        }
        t.theta_s = lo;
        let p_of = |phi: f64| (phi / (2.0 * t.theta_s)).asinh();
        t.p0 = p_of(t.phi_min);
        t.dp = (p_of(PI) - t.p0) / N_INV as f64;
        let mut inv = Vec::with_capacity(N_INV + 1);
        let mut th = theta_limb;
        for i in 0..=N_INV {
            let p = t.p0 + t.dp * i as f64;
            let phi = 2.0 * t.theta_s * p.sinh();
            // Newton from the previous node; the map is monotone and smooth.
            for it in 0.. {
                let (f, d) = t.sky_angle_d(th);
                let step = (f - phi) / d;
                th -= step;
                if step.abs() < 1e-14 * th.max(1e-3) {
                    break;
                }
                assert!(it < 60, "theta(Phi) did not converge at Phi = {phi}, theta = {th}");
            }
            let (_, d) = t.sky_angle_d(th);
            inv.push((th, 2.0 * t.theta_s * p.cosh() / d * t.dp));
        }
        t.inv = inv;
        t
    }

    /// Signed asymptotic angle and its derivative with respect to theta.
    pub fn sky_angle_d(&self, th: f64) -> (f64, f64) {
        let (s, c) = (0.5 * th).sin_cos();
        let y = s.ln() - self.x0;
        let p = self.ends[1..self.panels.len()].iter().take_while(|e| y >= **e).count();
        let (a, w) = (self.ends[p], self.ends[p + 1] - self.ends[p]);
        let cheb = &self.panels[p];
        let x = 2.0 * (y - a) / w - 1.0;
        // Clenshaw for the series and its derivative.
        let (mut b1, mut b2, mut d1, mut d2) = (0.0, 0.0, 0.0, 0.0);
        for k in (1..N_CHEB).rev() {
            let d0 = 2.0 * x * d1 - d2 + 2.0 * b1;
            let b0 = 2.0 * x * b1 - b2 + cheb[k];
            (d2, d1, b2, b1) = (d1, d0, b1, b0);
        }
        let g = x * b1 - b2 + cheb[0];
        let gx = b1 + x * d1 - d2;
        let cot = c / s;
        // dx/dtheta = cot(theta/2)/2
        let dg = gx * cot / w;
        (th - g * cot, 1.0 - dg * cot + 0.5 * g / (s * s))
    }
    /// Half the scale of the hyperbola theta(Phi): the Einstein radius, or the
    /// limb where the star is too weak to focus.
    pub fn theta_s(&self) -> f64 {
        self.theta_s
    }
    pub fn sky_angle(&self, th: f64) -> f64 {
        self.sky_angle_d(th).0
    }

    /// Image angle theta and dtheta/dPhi for a signed sky angle in [phi_min, pi].
    #[inline]
    pub fn image(&self, phi: f64) -> (f64, f64) {
        debug_assert!(phi >= self.phi_min - 1e-9 && phi <= PI + 1e-9, "sky angle {phi} outside [{}, pi]", self.phi_min);
        let y = phi / (2.0 * self.theta_s);
        let u = (y.asinh() - self.p0) / self.dp;
        let i = (u.max(0.0) as usize).min(N_INV - 1);
        let f = u - i as f64;
        let ((y0, d0), (y1, d1)) = (self.inv[i], self.inv[i + 1]);
        let (c2, c3) = (3.0 * (y1 - y0) - 2.0 * d0 - d1, 2.0 * (y0 - y1) + d0 + d1);
        let th = y0 + f * (d0 + f * (c2 + f * c3));
        let dth = d0 + f * (2.0 * c2 + f * 3.0 * c3);
        (th, dth / (self.dp * 2.0 * self.theta_s * (1.0 + y * y).sqrt()))
    }
}

/// log2 of the segments per octave.
const SEG: u32 = 5;

/// `M` smooth functions of x = 1 - cos(angle), tabulated as cubics on segments
/// that are uniform in the bits of x: 32 per octave. Lookup needs no
/// transcendental function.
pub struct BitTable<const M: usize> {
    base: u64,
    x_lo: f64,
    seg: Vec<[[f64; 4]; M]>,
}

impl<const M: usize> BitTable<M> {
    /// `f` is evaluated on [x_lo, 2]; None marks a segment without a value.
    pub fn new(x_lo: f64, f: impl Fn(f64) -> Option<[f64; M]> + Sync) -> Self {
        assert!(x_lo > 1e-300 && x_lo < 2.0, "x_lo = {x_lo}");
        let base = x_lo.to_bits() >> (52 - SEG);
        let n = (2f64.to_bits() >> (52 - SEG)) - base;
        let seg = (0..n)
            .into_par_iter()
            .map(|i| {
                let lo = f64::from_bits((base + i) << (52 - SEG));
                let hi = f64::from_bits((base + i + 1) << (52 - SEG));
                let mut y = [[f64::NAN; 4]; M];
                for j in 0..4 {
                    if let Some(v) = f((lo + (hi - lo) * j as f64 / 3.0).max(x_lo)) {
                        for m in 0..M {
                            y[m][j] = v[m];
                        }
                    }
                }
                y.map(cubic)
            })
            .collect();
        BitTable { base, x_lo, seg }
    }
    /// NaN where the function had no value; the caller decides what that means.
    #[inline(always)]
    pub fn at(&self, x: f64) -> [f64; M] {
        debug_assert!(x >= self.x_lo * (1.0 - 1e-9) && x <= 2.0 + 1e-9, "x = {x} outside [{}, 2]", self.x_lo);
        let b = x.max(self.x_lo).to_bits();
        let i = ((b >> (52 - SEG)) - self.base).min(self.seg.len() as u64 - 1);
        // Position in the segment, u in [-1, 1].
        let lo = f64::from_bits((self.base + i) << (52 - SEG));
        let hi = f64::from_bits((self.base + i + 1) << (52 - SEG));
        let u = (2.0 * x - lo - hi) / (hi - lo);
        let s = &self.seg[i as usize];
        std::array::from_fn(|m| s[m][0] + u * (s[m][1] + u * (s[m][2] + u * s[m][3])))
    }
}

/// Cubic through four equally spaced points u = -1, -1/3, 1/3, 1.
pub fn cubic(y: [f64; 4]) -> [f64; 4] {
    let (e0, o0) = (0.5 * (y[3] + y[0]), 0.5 * (y[3] - y[0]));
    let (e1, o1) = (0.5 * (y[2] + y[1]), 0.5 * (y[2] - y[1]));
    let c2 = (e0 - e1) * 9.0 / 8.0;
    let c3 = (o0 - 3.0 * o1) * 9.0 / 8.0;
    [e0 - c2, o0 - c3, c2, c3]
}
