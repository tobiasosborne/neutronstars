//! What the transfer needs to know about matter, and the analytic stand-ins.
use crate::consts::*;
use crate::quad::{gauss_legendre, Basis, NP};
use crate::simd::Num;
use std::f64::consts::PI;

/// Local response of the plasma at one (nu, rho, T). Basic polarisations in the
/// order alpha = +1, -1, 0 (opacity.mode-absorption-opacity, opacity.mode-scattering-opacity).
#[derive(Clone, Copy, Debug, Default)]
pub struct Response {
    /// true absorption, cm^2/g
    pub abs: [f64; 3],
    /// scattering products s_{++}, s_{--}, s_{00}, s_{+-}, s_{+0}, s_{-0}, cm^2/g
    pub scat: [f64; 6],
    /// Re(epsilon) - 1, Re(eta) - 1, Re(g) of the plasma tensor
    pub eps_m1: f64,
    pub eta_m1: f64,
    pub g: f64,
}

/// Vacuum polarisation coefficients a - 1, q, m (opacity.vacuum-coeffs-heyl-hernquist).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Vacuum {
    pub a_hat: f64,
    pub q: f64,
    pub m: f64,
}

impl Vacuum {
    /// One-loop Euler-Heisenberg response at field `b` (G), hbar omega << m_e c^2.
    ///
    /// a_hat = (alpha/2pi) F'(b)/b, a_hat + m = (alpha/2pi) F''(b) with the proper-time
    /// action F(b) = int e^-t/t^3 [bt coth bt - 1 - (bt)^2/3] dt, and
    /// a_hat + q = (alpha/2pi)[2b^2/9 - (2/3) X'(1/b)], X'(x) = psi(x/2)+1/(3x^2)+1/x+ln(2/x)
    /// (truth/analysis/vacuum_resonance.md sect. 2.2-2.3).
    pub fn one_loop(b_gauss: f64) -> Vacuum {
        assert!(b_gauss >= 0.0 && b_gauss.is_finite(), "Vacuum::one_loop: B = {b_gauss}");
        if b_gauss == 0.0 {
            return Vacuum::default();
        }
        let b = b_gauss / B_Q;
        // F'(b)/b and F''(b) as integrals over t of e^-t t^{-1} k(z), z = b t.
        // d/db [z coth z - z^2/3] = t f1(z); f1 = coth z - z/sinh^2 z - 2z/3
        // d2/db2 = t^2 f2(z); f2 = 2(z coth z - 1)/sinh^2 z - 2/3
        let (mut i1, mut i2) = (0.0, 0.0);
        let mut lo = 0.0;
        let mut hi = 0.25f64.min(1.0 / b);
        while lo < 60.0 {
            let (x, w) = gauss_legendre(24, lo, hi);
            for (t, w) in x.iter().zip(&w) {
                let z = b * t;
                let (f1_z, f2) = if z < 0.3 {
                    // z coth z = 1 + z^2/3 - z^4/45 + 2 z^6/945 - z^8/4725 + 2 z^10/93555 - ...
                    let z2 = z * z;
                    let c = [-1.0 / 45.0, 2.0 / 945.0, -1.0 / 4725.0, 2.0 / 93555.0, -1382.0 / 638512875.0, 4.0 / 18243225.0];
                    let (mut a, mut s) = (0.0, 0.0);
                    let mut zp = z2;
                    for (k, c) in c.iter().enumerate() {
                        let n = 2.0 * k as f64 + 4.0;
                        a += n * c * zp;
                        s += n * (n - 1.0) * c * zp;
                        zp *= z2;
                    }
                    (a, s)
                } else {
                    let sh = z.sinh();
                    let coth = z.cosh() / sh;
                    let is2 = if z > 300.0 { 0.0 } else { 1.0 / (sh * sh) };
                    let coth = if z > 300.0 { 1.0 } else { coth };
                    ((coth - z * is2 - 2.0 * z / 3.0) / z, 2.0 * (z * coth - 1.0) * is2 - 2.0 / 3.0)
                };
                let e = (-t).exp() / t;
                i1 += w * e * f1_z;
                i2 += w * e * f2;
            }
            lo = hi;
            hi *= 1.7;
        }
        let k = ALPHA_F / (2.0 * PI);
        let a_hat = k * i1;
        let m = k * i2 - a_hat;
        let x = 1.0 / b;
        let xp = {
            // psi(z) - ln z + 1/(2z) + 1/(12 z^2), z = x/2, shifted up then asymptotic
            let mut z = x / 2.0;
            let mut s = z.recip() / 2.0 + 1.0 / (12.0 * z * z) - z.ln();
            if z < 12.0 {
                while z < 12.0 {
                    s -= 1.0 / z;
                    z += 1.0;
                }
                let i = 1.0 / (z * z);
                s + z.ln() - 0.5 / z - i * (1.0 / 12.0 - i * (1.0 / 120.0 - i * (1.0 / 252.0 - i * (1.0 / 240.0 - i / 132.0))))
            } else {
                let i = 1.0 / (z * z);
                i * i * (1.0 / 120.0 - i * (1.0 / 252.0 - i * (1.0 / 240.0 - i / 132.0)))
            }
        };
        Vacuum { a_hat, q: k * (2.0 * b * b / 9.0 - 2.0 / 3.0 * xp) - a_hat, m }
    }
}

/// Matter as seen by the transfer solver.
pub trait Medium: Sync {
    fn label(&self) -> String;
    /// Magnetic field, G. Zero selects the unmagnetised (degenerate-mode) limit.
    fn field(&self) -> f64;
    fn vacuum(&self) -> Vacuum;
    /// rho(P, T), g/cm^3
    fn density(&self, p: f64, t: f64) -> f64;
    fn response(&self, nu: f64, rho: f64, t: f64) -> Response;
    /// Opacity for conduction in F = (16 sigma T^3 / 3 kappa_c) dT/dm, cm^2/g
    fn conductive_opacity(&self, _rho: f64, _t: f64) -> f64 {
        f64::INFINITY
    }
}

/// Frequency-, angle- and mode-independent opacity: the Milne problem.
/// `albedo` splits the opacity into (isotropised) scattering and absorption.
pub struct Grey {
    pub kappa: f64,
}
impl Medium for Grey {
    fn label(&self) -> String {
        "test: grey".into()
    }
    fn field(&self) -> f64 {
        0.0
    }
    fn vacuum(&self) -> Vacuum {
        Vacuum::default()
    }
    fn density(&self, p: f64, t: f64) -> f64 {
        p * MP / (2.0 * KB * t)
    }
    fn response(&self, _nu: f64, _rho: f64, _t: f64) -> Response {
        Response { abs: [self.kappa; 3], ..Default::default() }
    }
}

/// STUB opacity source of lane `atm`: fully ionised hydrogen, ideal gas, classical (Born,
/// field-free) Coulomb logarithm in both polarisations. To be replaced by `ns-micro`.
///
/// Equations: opacity.ff-cross-section-finite-proton-mass, opacity.scattering-electron-magnetic,
/// opacity.scattering-proton-magnetic, opacity.damping-frequencies, opacity.coulomb-log-classical;
/// tensor: refs/ho_lai_2003_atmospheres_vacuum.tex "For a cold electron-ion plasma".
pub struct IonisedStub {
    b: f64,
    vac: Vacuum,
    /// ln-spaced table of the Coulomb logarithm on [`U0`, `U1`]
    lam: Vec<[f64; NP]>,
    /// absorption multiplier for tests
    pub scattering: bool,
}
const U0: f64 = -20.0;
const U1: f64 = 14.0;
const NU_TAB: usize = 136;

/// e^x K_0(x) = int_0^inf exp(-x (cosh t - 1)) dt, trapezoidal (double-exponentially convergent).
pub fn k0_scaled(x: f64) -> f64 {
    assert!(x > 0.0, "k0_scaled: x = {x}");
    let h = 0.05 / (1.0 + x.sqrt() * 0.3);
    let mut s = 0.5;
    let mut t = h;
    loop {
        let sh = (0.5 * t).sinh();
        let f = (-2.0 * x * sh * sh).exp();
        s += f;
        if f < 1e-18 {
            return s * h;
        }
        t += h;
    }
}

impl IonisedStub {
    pub fn new(b: f64, vacuum: bool) -> Self {
        assert!((0.0..=1e16).contains(&b), "IonisedStub: B = {b} G outside [0, 1e16]");
        let bas = Basis::get();
        let h = (U1 - U0) / NU_TAB as f64;
        let lam = (0..NU_TAB)
            .map(|e| {
                let mut v = [0.0; NP];
                for i in 0..NP {
                    let lu = U0 + h * (e as f64 + 0.5 * (bas.x[i] + 1.0));
                    v[i] = k0_scaled(0.5 * lu.exp());
                }
                v
            })
            .collect();
        IonisedStub { b, vac: if vacuum { Vacuum::one_loop(b) } else { Vacuum::default() }, lam, scattering: true }
    }
    /// Lambda_cl(u) = e^{u/2} K_0(u/2) (opacity.coulomb-log-classical)
    pub fn coulomb_log(&self, u: f64) -> f64 {
        let lu = u.ln();
        assert!((U0..U1).contains(&lu), "coulomb_log: u = {u:e} outside table");
        let s = (lu - U0) / (U1 - U0) * NU_TAB as f64;
        let e = (s as usize).min(NU_TAB - 1);
        let v = Basis::get().eval(2.0 * (s - e as f64) - 1.0);
        (0..NP).map(|i| v[i] * self.lam[e][i]).sum()
    }
}

impl Medium for IonisedStub {
    fn label(&self) -> String {
        format!(
            "STUB ns-atm: fully ionised H, ideal gas, classical Coulomb log, B = {:.4e} G, vacuum {}",
            self.b,
            if self.vac == Vacuum::default() { "off" } else { "one-loop" }
        )
    }
    fn field(&self) -> f64 {
        self.b
    }
    fn vacuum(&self) -> Vacuum {
        self.vac
    }
    fn density(&self, p: f64, t: f64) -> f64 {
        // rho = m_p P / (2 k T): refs/ho_lai_2003_atmospheres_vacuum.tex "$P=2\rho kT/\mpr$"
        p * MP / (2.0 * KB * t)
    }
    fn response(&self, nu: f64, rho: f64, t: f64) -> Response {
        let w = 2.0 * PI * nu;
        let ne = rho / MP;
        let u = H * nu / (KB * t);
        let v = 4.0 * PI * E * E * ne / (ME * w * w) * (1.0 + ME / MP);
        let kt = SIGMA_T / MP;
        // nu_ff from alpha_0 of HL03 eq. (kffmagcoef) and Lambda = (pi/sqrt3) g:
        // kappa_ff(B=0) = alpha_0/rho * 4 Lambda/3, and = 4 pi e^2 n_e nu_ff/(m_e c omega^2 rho)
        let a0 = 4.0 * PI * PI * ALPHA_F.powi(3) * (HBAR * C / ME).powi(2) * (2.0 * ME / (PI * KB * t)).sqrt() * ne * ne
            / (w * w * w)
            * -(-u).exp_m1();
        let k0 = a0 / rho * 4.0 / 3.0 * self.coulomb_log(u);
        let g_ff = k0 * rho * C / (v / (1.0 + ME / MP) * w); // nu_ff / omega
        let g_re = 2.0 / 3.0 * E * E * w / (ME * C * C * C);
        let g_ri = g_re * ME / MP;
        let su = E * self.b / (ME * C * w);
        let si = su * ME / MP;
        let mut r = Response::default();
        let mut chi = [0.0; 3];
        let (mut xe, mut xi) = ([0.0; 3], [0.0; 3]);
        for (k, al) in [1.0, -1.0, 0.0].into_iter().enumerate() {
            let pe = 1.0 + al * su;
            let pi = 1.0 - al * si;
            let gam = g_ff + pe * g_ri + pi * g_re;
            let x = pe * pi;
            let den = x * x + gam * gam;
            r.abs[k] = k0 / den;
            chi[k] = -v * x / den;
            xe[k] = pe;
            xi[k] = pi;
        }
        r.eps_m1 = 0.5 * (chi[0] + chi[1]);
        r.g = 0.5 * (chi[0] - chi[1]);
        r.eta_m1 = chi[2];
        if self.scattering {
            let ge = g_ff + g_re;
            let gi = g_ff * ME / MP + g_ri;
            let mr = (ME / MP) * (ME / MP);
            for (k, (a, b)) in [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)].into_iter().enumerate() {
                let f = |x: &[f64; 3], g: f64| (x[a] * x[b] + g * g) / ((x[a] * x[a] + g * g) * (x[b] * x[b] + g * g));
                r.scat[k] = kt * (f(&xe, ge) + mr * f(&xi, gi));
            }
        }
        r
    }
}

/// Angle-independent part of the normal-mode problem at one depth and frequency.
#[derive(Clone, Copy, Debug)]
pub struct ModeState {
    /// beta = a0 sin^2 th / (b0 cos th)
    pub a0: f64,
    pub b0: f64,
    /// r = 1 + r1 sin^2 th
    pub r1: f64,
    /// K_z = (k1 sin cos K + k2 sin)/(e1 sin^2 + e2 cos^2)
    pub k1: f64,
    pub k2: f64,
    pub e1: f64,
    pub e2: f64,
    /// K_z of the X mode without cancellation, see `vectors`
    pub k3: f64,
    pub k4: f64,
}

impl ModeState {
    /// opacity.mode-parameters-k, opacity.mode-parameter-beta, in cancellation-free form.
    pub fn new(r: &Response, vac: &Vacuum, magnetised: bool) -> ModeState {
        if !magnetised {
            // degenerate modes: linear basis, X = k x z, O in the k-z plane
            return ModeState { a0: 1.0, b0: 0.0, r1: 0.0, k1: 0.0, k2: 0.0, e1: 1.0, e2: 1.0, k3: 0.0, k4: 0.0 };
        }
        let e1 = 1.0 + r.eps_m1 + vac.a_hat;
        let e2 = 1.0 + r.eta_m1 + vac.a_hat + vac.q;
        let mm = vac.m / (1.0 + vac.a_hat);
        // numerator of beta: eta' - eps' + g^2/eps' + eta' m/a
        let d = (r.eta_m1 - r.eps_m1) + vac.q + r.g * r.g / e1 + e2 * mm;
        let de = (r.eps_m1 - r.eta_m1) - vac.q;
        ModeState {
            a0: d * e1,
            b0: 2.0 * r.g * e2,
            r1: mm,
            k1: -de,
            k2: -r.g,
            e1,
            e2,
            k3: 2.0 * r.g * (r.g * r.g - de * de),
            k4: 2.0 * r.g * mm * de * e2,
        }
    }
    /// Real cyclic components (e_+, e_-, e_0) of the X and O modes at cos th = c >= 0.
    /// `side` = sign of a0 to assume when a0 vanishes (the two faces of the vacuum resonance).
    ///
    /// K_z,j = N_j/eps_zz with N_j = -(D c K_j + g) s, D = eps' - eta', eps_zz = eps' s^2 + eta' c^2.
    /// Where eps_zz -> 0 (photon energies below the plasma energy) only the O mode is longitudinal;
    /// N_X vanishes with eps_zz and N_X/eps_zz is rounding noise. From K_X K_O = -r, K_X + K_O = 2 beta,
    ///   N_X N_O = s^2 eps_zz [ (g^2 - D^2)/eta' + (m/a) s^2 D ],
    /// so K_z,X = s^2 [...]/N_O is regular there.
    #[inline(always)]
    pub fn vectors<S: Num>(&self, c: S, side: f64) -> [[S; 3]; 2] {
        let f = S::set;
        let one = f(1.0);
        let c2 = c * c;
        let s2 = one - c2;
        let s = s2.abs().sqrt();
        // without a field the basis (X = k x z) does not depend on the size of a; keep it finite at c = 1
        let a = if self.b0 == 0.0 { f(self.a0) } else { f(self.a0) * s2 };
        let b = f(self.b0) * c;
        let r = one + f(self.r1) * s2;
        let root = (a * a + r * b * b).sqrt();
        let q = a + if side != 0.0 { root * f(side) } else { root.flip(a) };
        let ezz = f(self.e1) * s2 + f(self.e2) * c2;
        let size = f(self.e1.abs()) * s2 + f(self.e2.abs()) * c2;
        let iez = one / ezz;
        // O: (q, b, z_o);  X: (-r b, q, z_x), up to normalisation; E ~ (i x, y, i z)
        let no = f(self.k1) * c * q + f(self.k2) * b;
        let zo = s * no * iez;
        let xx = -(r * b);
        let direct = s * (f(self.k1) * c * xx + f(self.k2) * q) * iez;
        let regular = q * s * c * (f(self.k3) + f(self.k4) * s2) / no;
        let zx = (ezz.abs() - f(0.5) * size).pick(direct, regular);
        let cyc = |x: S, y: S, z: S| {
            let n = one / (f(2.0) * (x * x + y * y + z * z)).sqrt();
            let xb = x * c + z * s;
            [(xb + y) * n, (xb - y) * n, (z * c - x * s) * n * f(std::f64::consts::SQRT_2)]
        };
        [cyc(xx, q, zx), cyc(q, b, zo)]
    }
    pub fn beta(&self, c: f64) -> f64 {
        self.a0 * (1.0 - c * c) / (self.b0 * c)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn vacuum_coefficients_match_independent_mpmath_values() {
        // truth/analysis/vacuum_resonance.md sect. 3.2: f_B(1e13) = 0.9798393338, f_B(4e12) = 0.9959245811, f_B(1e15) = 2.25560449
        for (b, want, tol) in [(1e13, 0.9798393338, 1e-9), (4e12, 0.9959245811, 1e-9), (1e15, 2.25560449, 1e-8)] {
            let v = Vacuum::one_loop(b);
            let delta = ALPHA_F / (45.0 * PI) * (b / B_Q).powi(2);
            let f = (3.0 * delta / (v.q + v.m)).sqrt();
            println!("f_B({b:e}) expected {want} (analysis, mpmath) computed {f} err {:.2e} tol {tol:e}", f - want);
            assert!((f - want).abs() < tol);
        }
        let v = Vacuum::one_loop(1e-4 * B_Q);
        let d = ALPHA_F / (45.0 * PI) * 1e-8;
        assert!((v.a_hat / (-2.0 * d) - 0.9999999914285717).abs() < 1e-10);
        assert!((v.q / (7.0 * d) - 0.9999999946938777).abs() < 1e-7, "{}", v.q / (7.0 * d));
        assert!((v.m / (-4.0 * d) - 0.9999999828571435).abs() < 1e-10);
    }

    #[test]
    fn scaled_bessel_k0() {
        // mpmath: exp(x) besselk(0, x)
        for (x, want) in [(1e-6, 13.931456005075459), (0.1, 2.682326102262894), (1.0, 1.144463079806895), (30.0, 0.22788666561625373)] {
            let g = k0_scaled(x);
            assert!((g / want - 1.0).abs() < 1e-11, "x={x} {g} {want}");
        }
        let m = IonisedStub::new(0.0, false);
        for u in [3e-8, 1e-3, 0.7, 40.0, 9e4] {
            assert!((m.coulomb_log(u) / k0_scaled(u / 2.0) - 1.0).abs() < 1e-8, "{u}");
        }
    }

    #[test]
    fn mode_vectors_solve_the_wave_equation() {
        // Residual of {eps/a + n^2[kk - 1 - (m/a)(k x B)(k x B)]} E = 0 (HL03 eq. nrefract)
        for &(b, nu_kev, rho, t) in &[(1.5e13, 0.3, 1e-2, 5e5), (1e14, 2.0, 30.0, 5e6), (1.5e13, 0.0025, 1.0, 1e6), (1.5e13, 0.028, 0.95, 5e5), (1.5e13, 0.028, 3.0, 5e5), (5e14, 1.0, 1e-3, 5e6)] {
            let med = IonisedStub::new(b, true);
            let v = med.vacuum();
            let r = med.response(nu_kev * KEV / H, rho, t);
            let ms = ModeState::new(&r, &v, true);
            for c in [0.03, 0.4, 0.8, 0.999, 0.999999] {
                let s = (1.0f64 - c * c).sqrt();
                let vecs = ms.vectors(c, 0.0);
                let dot: f64 = (0..3).map(|k| vecs[0][k] * vecs[1][k]).sum();
                for e in vecs {
                    let n: f64 = e.iter().map(|x| x * x).sum();
                    assert!((n - 1.0).abs() < 1e-14);
                    // back to (i x, y, i z) in the k frame
                    let r2 = std::f64::consts::SQRT_2;
                    let (xb, y, zb) = ((e[0] + e[1]) / r2, (e[0] - e[1]) / r2, e[2]);
                    let (x, z) = (xb * c - zb * s, xb * s + zb * c);
                    let (e1, e2, g) = (ms.e1, ms.e2, r.g);
                    let a = 1.0 + v.a_hat;
                    // rows of eps in the k frame acting on (i x, y, i z); factor i removed
                    let dx = (e1 * c * c + e2 * s * s) * x + g * c * y + (e1 - e2) * s * c * z;
                    let dy = g * c * x + e1 * y + g * s * z;
                    let dz = (e1 - e2) * s * c * x + g * s * y + (e1 * s * s + e2 * c * c) * z;
                    // z row: D_z = 0; x and y rows give the same n^2
                    let scale = x.abs().max(y.abs()).max(z.abs());
                    assert!(dz.abs() < 1e-9 * scale.max(e2.abs() * z.abs()), "Dz {dz}");
                    let rr = 1.0 + v.m / a * s * s;
                    let cross = dx * (rr * y) - dy * x; // n^2 equal from both rows
                    assert!(cross.abs() < 1e-9 * (dx * y).abs().max((dy * x).abs()) + 3e-14 * scale * scale, "c={c} {cross:e}");
                }
                if rho < 1e-1 {
                    assert!(dot.abs() < 2e-2, "near-orthogonal at low density, got {dot}");
                }
            }
        }
    }

    #[test]
    fn x_mode_is_smooth_through_the_plasma_resonance() {
        // At v_e ~ 1/cos^2 th the k-frame eps_zz vanishes. mpmath (40 digits) reference: oracle/modes.py
        let med = IonisedStub::new(1.5e13, true);
        let v = med.vacuum();
        let nu = 0.028 * KEV / H;
        for c in [0.2, 0.5, 0.9] {
            let k = |rho: f64| ModeState::new(&med.response(nu, rho, 5e5), &v, true).vectors(c, 0.0)[0][2];
            // locate eps_zz = 0
            let ez = |rho: f64| {
                let m = ModeState::new(&med.response(nu, rho, 5e5), &v, true);
                m.e1 * (1.0 - c * c) + m.e2 * c * c
            };
            let (mut a, mut b) = (0.1, 1e3);
            for _ in 0..200 {
                let m = 0.5 * (a + b);
                if ez(m) > 0.0 { a = m } else { b = m }
            }
            for d in [1e-15, 1e-12, 1e-9, 1e-6] {
                let (l, r) = (k(a * (1.0 - d)), k(a * (1.0 + d)));
                assert!((l / r - 1.0).abs() < 1e-5, "c={c} d={d:e}: e_0(X) = {l:e} vs {r:e}");
            }
        }
    }

    #[test]
    fn stub_reduces_to_thomson_and_kramers_without_field() {
        let m = IonisedStub::new(0.0, false);
        let r = m.response(1.0 * KEV / H, 1.0, 1e6);
        assert!((r.scat[2] / (SIGMA_T / MP) - 1.0).abs() < 1e-6);
        // HL03: kappa_0 = 9.3 rho_1 T6^-1/2 E1^-3 (1 - e^{-E/kT}) for unit Gaunt factor
        let u: f64 = KEV / (KB * 1e6);
        let gaunt = 3f64.sqrt() / PI * m.coulomb_log(u);
        let k = r.abs[2] / gaunt / (1.0 - (-u).exp());
        println!("kappa_0 expected 9.3 (HL03) computed {k:.4}");
        assert!((k - 9.3).abs() < 0.05, "{k}");
    }
}
