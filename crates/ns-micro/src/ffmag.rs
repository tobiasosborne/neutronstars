//! Magnetic free-free Coulomb logarithms in the Born approximation, with both
//! particles in Landau levels and finite proton mass.
//!
//! Truth: `opacity.coulomb-log-born-magnetic` (PC03 eq. 44, recovered as the
//! infinite-mass limit) and `opacity.ff-force-correlator` (derived here).
//!
//! Between eigenstates of the free pair Hamiltonian the equations of motion give
//! `(omega + alpha w_ce) m_e v_e = F` and `(omega - alpha w_cp) m_p v_p = -F`
//! with the same force operator `F = -grad V`. The first-order Born absorption
//! is therefore exactly a classical two-fluid Lorentz factor times the
//! correlation function of `F`, which is a Gaussian average over free motion:
//!
//! ```text
//! Lambda_a = 3/(4 pi^{3/2}) e^{u/2} Int ds e^{ius} Int d^3k f_a(k)/k^4 exp[-a(s) k_z^2 - b(s) k_t^2]
//! f_0 = k_z^2,  f_{+1} = f_{-1} = k_t^2/2,  a = r (s^2 + 1/4),  r = 1 + m_e/m_p
//! b = (1/zeta_e) sum_{x = e,p} [cosh(zeta_x/2) - cos(zeta_x s)]/sinh(zeta_x/2)
//! ```
//!
//! `f_{+1} = f_{-1}` proves PC03's remark that their "quantum correction factor"
//! is the same for both circular polarisations. Expanding `exp(z k_t^2 cos zeta s)`
//! in Bessel functions gives the harmonic sum used for production; the time
//! integral itself covers the regime where proton Landau levels are unresolved.

use crate::constants::ME_MP;
use crate::special::{bessel_k01_scaled, gauss_legendre};
use std::sync::OnceLock;

/// Half-width given to the logarithmic spikes at cyclotron harmonics, as a
/// fraction of the harmonic spacing. The unscreened Born result diverges like
/// `ln^2` there; any real line width cuts it off.
pub const HARMONIC_WIDTH: f64 = 1e-4;
/// Below this `zeta_e` electron harmonics are kept and proton harmonics, whose
/// spacing is then below 0.03 kT, are averaged over.
pub const ZETA_E_GROUND: f64 = 60.0;

/// `(Lambda_0, Lambda_1)` for photon energy `u = h nu / kT` and
/// `zeta_e = hbar w_ce / kT`, `zeta_p = (m_e/m_p) zeta_e`.
pub fn coulomb_logs(u: f64, zeta_e: f64) -> (f64, f64) {
    assert!(
        u > 0.0 && zeta_e > 0.0 && u.is_finite() && zeta_e.is_finite(),
        "coulomb_logs: need u > 0 and zeta_e > 0, got {u}, {zeta_e}"
    );
    if zeta_e >= ZETA_E_GROUND {
        // Electrons in n = 0 before and after: exp(-zeta_e/2) < 1e-13 dropped.
        let zp = ME_MP * zeta_e;
        let z = 1.0 / (zeta_e * (0.5 * zp).sinh());
        let gap = (1.0 / (0.5 * zeta_e).tanh() + (0.25 * zp).tanh()) / zeta_e;
        harmonic_sum(u, 1.0 + ME_MP, gap, z, zp)
    } else {
        time_domain(u, zeta_e, true)
    }
}

/// PC03 eq. 44: fixed Coulomb centre, electron harmonics only.
pub fn coulomb_logs_fixed_ion(u: f64, zeta_e: f64) -> (f64, f64) {
    assert!(u > 0.0 && zeta_e > 0.0, "coulomb_logs_fixed_ion: got {u}, {zeta_e}");
    let z = 1.0 / (zeta_e * (0.5 * zeta_e).sinh());
    harmonic_sum(u, 1.0, (0.25 * zeta_e).tanh() / zeta_e, z, zeta_e)
}

/// `b(s) = gap + z (1 - cos(zeta s))`, `a(s) = r (s^2 + 1/4)`.
///
/// ```text
/// L_0 = 3/(4 sqrt r) e^{u/2} sum_m Int dy y x K_1(x)/(y + r/4) rho^|m| / R
/// L_1 = 3/(4 sqrt r) e^{u/2} sum_m Int dy y K_0(x) rho^|m| (P + |m| R)/R^3
/// P = y + gap + z, R^2 = P^2 - z^2, rho = z/(P + R), x = |u - m zeta| sqrt((y + r/4)/r)
/// ```
fn harmonic_sum(u: f64, r: f64, gap: f64, z: f64, zeta: f64) -> (f64, f64) {
    // y = e^v. The integrand is analytic for |Im v| < pi, so a step of 0.5
    // leaves an error of order exp(-4 pi^2) = 7e-18 relative to its peak.
    const DV: f64 = 0.5;
    let w0 = HARMONIC_WIDTH * zeta;
    let wmin = {
        let m = (u / zeta).round();
        if m == 0.0 { u } else { (u - m * zeta).hypot(w0) }
    };
    let v_lo = (gap.min(0.25) * 1e-9).ln();
    let v_hi = (r * (45.0 / wmin).powi(2) + 1.0).ln();
    let n = ((v_hi - v_lo) / DV).ceil() as usize;
    let (mut s0, mut s1) = (0.0, 0.0);
    for i in 0..=n {
        let y = (v_lo + i as f64 * DV).exp();
        let rr = ((y + gap) * (y + gap + 2.0 * z)).sqrt();
        let p = y + gap + z;
        let lrho = (z / (p + rr)).ln();
        let q = ((y + 0.25 * r) / r).sqrt();
        let (mut t0, mut t1) = (0.0, 0.0);
        // exponent(m) = u/2 - |u - m zeta| q + |m| ln rho: concave, one peak.
        let mut add = |m: i64| -> f64 {
            // m = 0 is the ordinary soft-photon limit, not a harmonic: no width.
            let (am, w) = (m.unsigned_abs() as f64, u - m as f64 * zeta);
            let x = q * if m == 0 { w } else { w.hypot(w0) };
            let ex = (0.5 * u - x + if m == 0 { 0.0 } else { am * lrho }).exp();
            if ex < 1e-19 {
                return ex;
            }
            let (k0, k1) = bessel_k01_scaled(x);
            t0 += ex * x * k1;
            t1 += ex * k0 * (p + am * rr);
            ex
        };
        // For 0 <= m <= u/zeta the exponent is linear in m, outside it falls:
        // walk down from the larger end of that range, then outwards.
        let m_top = (u / zeta).floor() as i64;
        let up = zeta * q + lrho > 0.0;
        let (mut m, end, step) = if up { (m_top, -1, -1) } else { (0, m_top + 1, 1) };
        let mut stopped = false;
        while m != end {
            if add(m) < 1e-19 {
                stopped = true;
                break;
            }
            m += step;
        }
        if up || !stopped {
            m = m_top + 1;
            while add(m) > 1e-18 {
                m += 1;
            }
        }
        if !up || !stopped {
            m = -1;
            while add(m) > 1e-18 {
                m -= 1;
            }
        }
        s0 += y * y * t0 / ((y + 0.25 * r) * rr);
        s1 += y * y * t1 / (rr * rr * rr);
    }
    let c = 0.75 / r.sqrt() * DV;
    (c * s0, c * s1)
}

/// Direct time integral, cut by a smooth window. The proton is allowed at most
/// one cyclotron half-turn, which averages over its unresolved harmonics.
/// With `finite_mass = false` the ion is fixed.
///
/// The path is `s = x + i sigma` with `sigma` just below the branch point
/// `s = i/2`, so `e^{u/2} e^{ius}` never exceeds `e^2` and no digits cancel.
pub fn time_domain(u: f64, zeta_e: f64, finite_mass: bool) -> (f64, f64) {
    static GL: OnceLock<(Vec<f64>, Vec<f64>)> = OnceLock::new();
    let (gx, gw) = GL.get_or_init(|| gauss_legendre(20));
    let (r, zp) = if finite_mass { (1.0 + ME_MP, ME_MP * zeta_e) } else { (1.0, 0.0) };
    // Distance to the branch point.
    let gap = (2.0 / u).min(0.5);
    let sig = 0.5 - gap;
    // The window equals 1 to all orders at s = 0, so a spectrum smooth on the
    // scale of its inverse length (u/50, or 1/20 of the electron harmonic
    // spacing) is unchanged beyond rounding.
    let rev = 2.0 * std::f64::consts::PI / zeta_e;
    let s_max = (300.0 / u).max(300.0f64.min(120.0 * rev)).min(if finite_mass { std::f64::consts::PI / zp } else { f64::MAX });
    // [cosh(z/2) - cos(z s)]/sinh(z/2) for complex s, without overflow.
    let landau = |z: f64, x: f64| -> C {
        let sh = (0.5 * z).sinh();
        // cosh(z/2) - cosh(z sig) = 2 sinh(z (1/2+sig)/2) sinh(z gap/2)
        let base = 2.0 * (0.5 * z * (0.5 + sig)).sinh() * (0.5 * z * gap).sinh();
        let osc = 2.0 * (0.5 * z * x).sin().powi(2) * (z * sig).cosh();
        C((base + osc) / sh, (z * x).sin() * (z * sig).sinh() / sh)
    };
    let (mut s0, mut s1) = (0.0, 0.0);
    let mut lo = 0.0;
    while lo < s_max {
        // Branch points of the integrand sit a distance `gap` above every
        // electron cyclotron period; panels shrink towards them.
        let d = if zeta_e < 300.0 { (lo - (lo / rev).round() * rev).abs() } else { lo };
        let hi = (lo + (0.4 * gap.max(d)).min(6.0 / u.max(1.0))).min(s_max);
        let (c, h) = (0.5 * (lo + hi), 0.5 * (hi - lo));
        for (xi, wi) in gx.iter().zip(gw) {
            let x = c + h * xi;
            let mut b = landau(zeta_e, x);
            if finite_mass {
                let p = landau(zp, x);
                b = C(b.0 + p.0, b.1 + p.1);
            }
            let b = C(b.0 / zeta_e, b.1 / zeta_e);
            // s^2 + 1/4 = x^2 + gap (1 - gap) + 2 i x sigma
            let a = C(r * (x * x + gap * (1.0 - gap)), 2.0 * r * x * sig);
            // C-infinity step from 1 at s_max/2 to 0 at s_max.
            let t = 2.0 * x / s_max - 1.0;
            let win = if t > 0.0 { 1.0 / (1.0 + (1.0 / (1.0 - t) - 1.0 / t).exp()) } else { 1.0 };
            let (i0, i2) = angular(a, b);
            let f = h * wi * win;
            let (sn, cs) = (u * x).sin_cos();
            s0 += f * (cs * i2.0 - sn * i2.1);
            s1 += f * 0.5 * (cs * (i0.0 - i2.0) - sn * (i0.1 - i2.1));
        }
        lo = hi;
    }
    let c = 3.0 * (u * gap).exp();
    (c * s0, c * s1)
}

/// Minimal complex number for the shifted contour.
#[derive(Clone, Copy)]
struct C(f64, f64);
impl C {
    fn mul(self, o: C) -> C {
        C(self.0 * o.0 - self.1 * o.1, self.0 * o.1 + self.1 * o.0)
    }
    fn div(self, o: C) -> C {
        let n = o.0 * o.0 + o.1 * o.1;
        C((self.0 * o.0 + self.1 * o.1) / n, (self.1 * o.0 - self.0 * o.1) / n)
    }
    fn sqrt(self) -> C {
        let m = self.0.hypot(self.1);
        let a = (0.5 * (m + self.0.abs())).sqrt();
        if a == 0.0 {
            return C(0.0, 0.0);
        }
        let b = 0.5 * self.1 / a;
        if self.0 >= 0.0 { C(a, b) } else { C(b.abs(), a.copysign(self.1)) }
    }
}

/// `(Int_0^1 dc / sqrt(b + D c^2), Int_0^1 c^2 dc / sqrt(b + D c^2))`, `D = a - b`,
/// for `a`, `b` in the right half plane or on the continuous branch from it.
fn angular(a: C, b: C) -> (C, C) {
    let d = C(a.0 - b.0, a.1 - b.1);
    let e = d.div(b);
    let sb = b.sqrt();
    if e.0.hypot(e.1) < 0.05 {
        // Binomial series: sum C(-1/2, k) e^k / (2k+1), and /(2k+3).
        let (mut t, mut i0, mut i2) = (C(1.0, 0.0), C(0.0, 0.0), C(0.0, 0.0));
        for k in 0..13 {
            let k = k as f64;
            i0 = C(i0.0 + t.0 / (2.0 * k + 1.0), i0.1 + t.1 / (2.0 * k + 1.0));
            i2 = C(i2.0 + t.0 / (2.0 * k + 3.0), i2.1 + t.1 / (2.0 * k + 3.0));
            let f = -(2.0 * k + 1.0) / (2.0 * k + 2.0);
            t = t.mul(C(f * e.0, f * e.1));
        }
        return (i0.div(sb), i2.div(sb));
    }
    // asinh(sqrt(D/b))/sqrt(D) = ln[(sqrt a + sqrt D)/sqrt b]/sqrt D
    let (sa, sd) = (a.sqrt(), d.sqrt());
    let q = C(sa.0 + sd.0, sa.1 + sd.1).div(sb);
    let i0 = C(q.0.hypot(q.1).ln(), q.1.atan2(q.0)).div(sd);
    let n = b.mul(i0);
    let i2 = C(sa.0 - n.0, sa.1 - n.1).div(C(2.0 * d.0, 2.0 * d.1));
    (i0, i2)
}
