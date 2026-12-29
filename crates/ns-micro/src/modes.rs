//! Dielectric response of the electron-proton plasma plus vacuum, and its two
//! normal modes.
//!
//! Truth: `opacity.two-fluid-response` (derived here; PC03 eqs. 49-52 are its
//! small-damping form), `opacity.mode-parameters-k`, `opacity.mode-parameter-beta`,
//! `opacity.mode-polarization-vector`.

use crate::dual::Real;
use crate::vacuum::Vacuum;

/// Response of one cyclic polarisation, per unit `omega_pe^2`.
#[derive(Clone, Copy, Debug)]
pub struct Channel<R> {
    /// `Re(1 - eps) omega / omega_pe^2`-type susceptibility: `eps = 1 - w_pe^2 * h`.
    pub h: R,
    /// Free-free, electron-scattering and proton-scattering parts of
    /// `(omega/c) Im eps`, divided by `omega_pe^2 / c`.
    pub ff: R,
    pub se: R,
    pub sp: R,
}

/// Two charged fluids with friction. For cyclic polarisation `alpha`
/// (`e^{-i omega t}`), with `a_e = w + alpha w_ce + i nu_e`,
/// `a_p = w - alpha w_cp + i nu_p`, `mu = m_e/m_p` and friction `nu_ei`:
///
/// ```text
/// eps_alpha = 1 - (w_pe^2/w) (a_p + mu a_e)/D,  D = a_e a_p + i nu_ei (a_p + mu a_e)
/// (w/c) Im eps = (w_pe^2/c) [nu_ei |a_p + mu a_e|^2 + nu_e |a_p|^2 + mu nu_p |a_e|^2]/|D|^2
/// ```
///
/// The three terms are the powers dissipated by friction and by the two
/// radiation-reaction forces, so absorption and scattering are separated
/// exactly at both cyclotron resonances. `mu (w + alpha w_ce) + w - alpha w_cp
/// = w (1 + mu)` holds identically and is used to avoid cancellation.
#[inline(always)]
pub fn channel<R: Real>(w: f64, re: f64, rp: f64, nu_e: f64, nu_p: f64, mu: f64, nu_ei: R) -> Channel<R> {
    // re = w + alpha w_ce, rp = w - alpha w_cp
    let sr = w * (1.0 + mu);
    let si = nu_p + mu * nu_e;
    // D = a_e a_p + i nu_ei (sr + i si)
    let dr = (-nu_ei).scale(si).shift(re * rp - nu_e * nu_p);
    let di = nu_ei.scale(sr).shift(re * nu_p + rp * nu_e);
    let inv = R::cst(1.0) / (dr * dr + di * di);
    Channel {
        h: (dr.scale(sr) + di.scale(si)) * inv.scale(1.0 / w),
        ff: nu_ei * inv.scale(sr * sr + si * si),
        se: inv.scale(nu_e * (rp * rp + nu_p * nu_p)),
        sp: inv.scale(mu * nu_p * (re * re + nu_e * nu_e)),
    }
}

/// Mode `j`: squared cyclic components, `n^2`, ellipticity.
#[derive(Clone, Copy, Debug)]
pub struct Modes<R> {
    /// `|e_{j,alpha}|^2`, `alpha = -1, 0, +1`; j = 0 is X, j = 1 is O.
    pub e2: [[R; 3]; 2],
    /// Real part of the squared refractive index; `<= 0` means evanescent.
    pub n2: [R; 2],
    /// `[K_1, 1/K_2]`, both of modulus <= 1 (up to O(m) at the resonance).
    pub k: [R; 2],
    /// Numerator and denominator of `beta_pol = num/den`.
    pub beta: [R; 2],
}

/// Normal modes from the Hermitian part of the dielectric tensor.
/// `chi[a]` holds `eps_alpha - 1` for `alpha = -1, 0, +1` (plasma only).
#[inline(always)]
pub fn modes<R: Real>(chi: [R; 3], v: &Vacuum, mu_b: f64) -> Modes<R> {
    let (c, s2) = (mu_b, 1.0 - mu_b * mu_b);
    let s = s2.sqrt();
    // Differences are formed from chi, not from eps ~ 1.
    let g = (chi[2] - chi[0]).scale(0.5);
    let e = (chi[2] + chi[0]).scale(0.5).shift(1.0 + v.a_hat);
    let eta = chi[1].shift(1.0 + v.a_hat + v.q);
    let ede = (chi[1] - (chi[2] + chi[0]).scale(0.5)).shift(v.q); // eta' - eps'
    let ma = v.m / (1.0 + v.a_hat);
    // beta = num/den; both finite for every angle.
    let num = ((ede + eta.scale(ma)) * e + g * g).scale(s2);
    let den = (g * eta).scale(2.0 * c);
    let lam = 1.0 + ma * s2;
    let root = (num * num + (den * den).scale(lam)).sqrt();
    // big = num + sign(num) root is free of cancellation.
    let big = if num.val() >= 0.0 { num + root } else { num - root };
    let ibig = R::cst(1.0) / big;
    let kx = -(den * ibig).scale(lam); // K_1
    let ko = den * ibig; // 1/K_2
    let izz = R::cst(1.0) / (e.scale(s2) + eta.scale(c * c)); // 1/eps_zz in the k frame
    // With B = (sin, 0, cos) in the k frame, D.k = 0 gives K_z with the sign below;
    // PLCH04 print the opposite sign, which is B = (-sin, 0, cos). |e|^2 is the same.
    // X mode, normalised to e_y = 1: (i kx, 1, i kzx).
    let kzx = (g - (ede * kx).scale(c)) * izz.scale(s);
    let dx = R::cst(1.0) / ((kx * kx) + (kzx * kzx)).shift(1.0);
    // O mode, normalised to e_x = i: (i, ko, i kzo).
    let kzo = (g * ko - ede.scale(c)) * izz.scale(s);
    let dox = R::cst(1.0) / ((ko * ko) + (kzo * kzo)).shift(1.0);
    let xt = kx.scale(c) - kzx.scale(s); // e_x in the B frame / i
    let xz = kx.scale(s) + kzx.scale(c);
    let ot = (-kzo).scale(s).shift(c);
    let oz = kzo.scale(c).shift(s);
    let sq = |a: R| a * a;
    let (hx, ho) = (dx.scale(0.5), dox.scale(0.5));
    Modes {
        e2: [
            [sq(xt.shift(-1.0)) * hx, sq(xz) * dx, sq(xt.shift(1.0)) * hx],
            [sq(ot - ko) * ho, sq(oz) * dox, sq(ot + ko) * ho],
        ],
        n2: [
            (e + g * xt).scale(1.0 / (1.0 + v.a_hat + v.m * s2)),
            ((e * ot + g * ko).scale(c) + (eta * oz).scale(s)).scale(1.0 / (1.0 + v.a_hat)),
        ],
        k: [kx, ko],
        beta: [num, den],
    }
}
