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
    /// Im(eta): collisional damping of the oscillations along B
    pub eta_im: f64,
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
            if k == 2 {
                r.eta_im = v * gam / den;
            }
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

impl<M: Medium + Send + ?Sized> Medium for std::sync::Arc<M> {
    fn label(&self) -> String {
        (**self).label()
    }
    fn field(&self) -> f64 {
        (**self).field()
    }
    fn vacuum(&self) -> Vacuum {
        (**self).vacuum()
    }
    fn density(&self, p: f64, t: f64) -> f64 {
        (**self).density(p, t)
    }
    fn response(&self, nu: f64, rho: f64, t: f64) -> Response {
        (**self).response(nu, rho, t)
    }
    fn conductive_opacity(&self, rho: f64, t: f64) -> f64 {
        (**self).conductive_opacity(rho, t)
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
    /// eps' and Re(eta') of the plasma plus the vacuum, g
    pub e1: f64,
    pub e2: f64,
    pub g: f64,
    /// Im(eta')
    pub im: f64,
}

impl ModeState {
    /// opacity.mode-parameters-k, opacity.mode-parameter-beta, in cancellation-free form.
    pub fn new(r: &Response, vac: &Vacuum, magnetised: bool) -> ModeState {
        if !magnetised {
            // degenerate modes: linear basis, X = k x z, O in the k-z plane
            return ModeState { a0: 1.0, b0: 0.0, r1: 0.0, e1: 1.0, e2: 1.0, g: 0.0, im: 0.0 };
        }
        let e1 = 1.0 + r.eps_m1 + vac.a_hat;
        let e2 = 1.0 + r.eta_m1 + vac.a_hat + vac.q;
        let mm = vac.m / (1.0 + vac.a_hat);
        // numerator of beta: eta' - eps' + g^2/eps' + eta' m/a
        let d = (r.eta_m1 - r.eps_m1) + vac.q + r.g * r.g / e1 + e2 * mm;
        ModeState { a0: d * e1, b0: 2.0 * r.g * e2, r1: mm, e1, e2, g: r.g, im: r.eta_im }
    }
    /// Real cyclic components (e_+, e_-, e_0) of the X and O modes at cos th = c >= 0.
    /// `side` = sign of a0 to assume when a0 vanishes (the two faces of the vacuum resonance).
    ///
    /// rt.mode-vectors-damped: with k-frame amplitudes E ~ (i x, y, i z), D_z = 0 gives z, and in the frame of B
    ///   E_x = Q/eps_zz,  Q = eta' c x - g s^2 y,     E_z = -s P/eps_zz,  P = eps' x + g c y,
    /// where eps_zz = eps' s^2 + eta' c^2. O is (x, y) = (q, b), X is (-r b, q), with b = 2 g eta' c and
    /// q = a +- sqrt(a^2 + r b^2). Where eps_zz vanishes (below the plasma energy) only O is longitudinal. For X
    /// both numerators vanish with eps_zz; q^2 = 2 a q + r b^2 gives
    ///   P_X P_O = 2 g c q eps_zz (g^2 - eps'^2),   Q_X Q_O = 2 g c eta' q eps_zz (eps' s^2 - r eta'),
    /// which is free of the cancellation.
    ///
    /// Collisions broaden the resonance to Im(eta'), which near B is much wider than the angle. With complex eta' in
    /// Q and eps_zz, and |b| in the root (the phase of the ellipticity x/y is left out),
    ///   Im E_x = c s^2 Im(eta') P/|eps_zz|^2 for O,  2 g r Im(eta') q/(q - 2 g^2 s^2) for X,
    /// E_z has the phase of 1/eps_zz. The second result holds the squares of these out-of-phase parts, [j][transverse,
    /// along B], the first belonging to e_+ and e_- alike. |e|^2 is the sum of both; the vectors remain smooth.
    #[inline(always)]
    pub fn damped_vectors<S: Num>(&self, c: S, side: f64) -> ([[S; 3]; 2], [[S; 2]; 2]) {
        let f = S::set;
        let one = f(1.0);
        // c = 0 and c = 1 stand for the limits c -> 0+ and c -> 1-: where a0 or sin^2 vanishes too, the modes
        // or their labels would be undefined otherwise
        let c = c + f(1e-30);
        let c2 = c * c;
        let s2 = (one - c2).abs() + f(1e-30);
        let s = s2.sqrt();
        // without a field the basis (X = k x z) does not depend on the size of a; keep it finite at c = 1
        let a = if self.b0 == 0.0 { f(self.a0) } else { f(self.a0) * s2 };
        let b = f(self.b0) * c;
        let r = one + f(self.r1) * s2;
        let root = (a * a + r * c2 * f(self.b0 * self.b0 + 4.0 * self.g * self.g * self.im * self.im)).sqrt();
        let q = a + if side != 0.0 { root * f(side) } else { root.flip(a) };
        let (e1, e2, g) = (f(self.e1), f(self.e2), f(self.g));
        let (re, im) = (e1 * s2 + e2 * c2, f(self.im) * c2);
        let size = (re * re + im * im).sqrt();
        let iez = one / size;
        let (gc, gs2) = (g * c, g * s2);
        let (p0, p1) = (e1 * q, gc * b);
        let po = p0 + p1;
        // O, times |eps_zz|
        let ox = ((e2 * c * q - gs2 * b) * re + f(self.im) * c * q * im) * iez;
        let oi = f(self.im) * c * s2 * po * iez;
        let oy = b * size;
        let (oz, zi) = (-(s * po * re * iez), s * po * im * iez);
        // X, in the regular form unless a denominator suffers from cancellation (|g| of order one)
        let x = -(r * b);
        let direct = iez.flip(re);
        let quarter = f(0.25);
        let gq = f(2.0) * g * q;
        let (d0, d1) = (q, f(2.0 * self.g) * gs2);
        let dx = d0 - d1;
        let regular = dx.abs() - quarter * (d0.abs() + d1.abs());
        let xx = regular.pick(gq * (e1 * s2 - r * e2) / dx, (e2 * c * x - gs2 * q) * direct);
        let xi = regular.pick(gq * r * f(self.im) / dx, f(0.0));
        let xz = (po.abs() - quarter * (p0.abs() + p1.abs())).pick(gq * c * s * f(self.e1 * self.e1 - self.g * self.g) / po, -(s * (e1 * x + gc * q) * direct));
        let r2 = f(std::f64::consts::SQRT_2);
        let (x2, o2, z2) = (xi * xi, oi * oi, zi * zi);
        let nx = one / (f(2.0) * (xx * xx + x2 + q * q + xz * xz)).sqrt();
        let no = one / (f(2.0) * (ox * ox + o2 + oy * oy + oz * oz + z2)).sqrt();
        (
            [[(xx + q) * nx, (xx - q) * nx, xz * nx * r2], [(ox + oy) * no, (ox - oy) * no, oz * no * r2]],
            [[x2 * nx * nx, f(0.0)], [o2 * no * no, f(2.0) * z2 * no * no]],
        )
    }
    /// The part of the mode vectors in phase with their transverse components: all of it without damping.
    #[inline(always)]
    pub fn vectors<S: Num>(&self, c: S, side: f64) -> [[S; 3]; 2] {
        self.damped_vectors(c, side).0
    }
    /// |e_alpha|^2 of the X and O modes.
    #[inline(always)]
    pub fn squares<S: Num>(&self, c: S, side: f64) -> [[S; 3]; 2] {
        let (e, d) = self.damped_vectors(c, side);
        [0, 1].map(|j| [e[j][0] * e[j][0] + d[j][0], e[j][1] * e[j][1] + d[j][0], e[j][2] * e[j][2] + d[j][1]])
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
            // the equation is that of the Hermitian part
            let r = Response { eta_im: 0.0, ..med.response(nu_kev * KEV / H, rho, t) };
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

    /// Damping by collisions broadens the plasma resonance eps_zz = 0 to Im(eta), at optical energies far more
    /// than the angle to B over which undamped modes turn longitudinal. Reference: the eigenvectors of the
    /// tensor with complex eta, K = beta +- sqrt(beta^2 + r), in complex arithmetic.
    #[test]
    fn damped_modes_follow_the_complex_tensor() {
        type Z = [f64; 2];
        let mul = |a: Z, b: Z| [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]];
        let add = |a: Z, b: Z| [a[0] + b[0], a[1] + b[1]];
        let sc = |a: Z, s: f64| [a[0] * s, a[1] * s];
        let abs2 = |a: Z| a[0] * a[0] + a[1] * a[1];
        let div = |a: Z, b: Z| sc(mul(a, [b[0], -b[1]]), 1.0 / abs2(b));
        let sqrt = |a: Z| {
            let m = abs2(a).sqrt();
            let r = (0.5 * (m + a[0].abs())).sqrt();
            if a[0] >= 0.0 { [r, 0.5 * a[1] / r] } else { [0.5 * a[1].abs() / r, r.copysign(a[1])] }
        };
        let med = IonisedStub::new(1.5e13, true);
        let v = med.vacuum();
        let mut worst = [0.0f64; 2];
        let mut inside = 0;
        for (ev, t) in [(1.0, 3e5), (4.0, 4e5), (28.0, 5e5)] {
            let nu = ev * 1e-3 * KEV / H;
            // density of the plasma resonance
            let (mut a, mut b) = (1e-6, 1e3);
            for _ in 0..200 {
                let m = f64::sqrt(a * b);
                if med.response(nu, m, t).eta_m1 > -1.0 { a = m } else { b = m }
            }
            for f in [0.3, 0.8, 0.95, 0.999, 1.001, 1.05, 1.3, 3.0] {
                let r = med.response(nu, a * f, t);
                let ms = ModeState::new(&r, &v, true);
                for al in [1e-3f64, 1e-2, 0.1, 0.5, 1.4] {
                    let (c, s) = (al.cos(), al.sin());
                    // Inside sin^2 = 2 |g| Im(eta) / eps' the damped modes stay circular across the resonance and
                    // exchange their labels where |K_1| = |K_2|, not exactly at Re(eta') = 0.
                    if s * s < 4.0 * (2.0 * r.g.abs() * r.eta_im / ms.e1) {
                        inside += 1;
                        continue;
                    }
                    let (e1, g, rr) = (ms.e1, r.g, 1.0 + ms.r1 * s * s);
                    let h: Z = [ms.e2, r.eta_im];
                    let d = add(add(h, [-e1 + g * g / e1, 0.0]), sc(h, ms.r1));
                    let beta = div(sc(d, e1 * s * s), sc(h, 2.0 * g * c));
                    let root = sqrt(add(mul(beta, beta), [rr, 0.0]));
                    let (k1, k2) = (add(beta, root), add(beta, sc(root, -1.0)));
                    let ko = if abs2(k1) > abs2(k2) { k1 } else { k2 };
                    let zz = add([e1 * s * s, 0.0], sc(h, c * c));
                    // O mode, e_y = 1 and e_x = K, in the frame of B; then the cyclic components
                    let ex = div(add(sc(mul(h, ko), c), [-g * s * s, 0.0]), zz);
                    let ez = div(sc(add(sc(ko, e1), [g * c, 0.0]), -s), zz);
                    let n = abs2(ex) + 1.0 + abs2(ez);
                    let want = [0.5 * abs2(add(ex, [1.0, 0.0])) / n, 0.5 * abs2(add(ex, [-1.0, 0.0])) / n, abs2(ez) / n];
                    let got = ms.squares(c, 0.0)[1];
                    for k in 0..3 {
                        let e = if k == 2 { (got[k] / want[k] - 1.0).abs() } else { (got[k] - want[k]).abs() };
                        let i = usize::from(k == 2);
                        if e > worst[i] {
                            worst[i] = e;
                            println!("{ev} eV rho/rho_p {f} Im eta {:.1e} angle {al}: |e_{k}|^2 of O expected {:.4e} computed {:.4e}", r.eta_im, want[k], got[k]);
                        }
                    }
                }
            }
        }
        println!("largest error of |e|^2: transverse {:.1e} (tol 1e-2), along B, relative {:.1e} (tol 3e-3); {inside} points in the cone of label exchange left out", worst[0], worst[1]);
        assert!(worst[0] < 1e-2 && worst[1] < 3e-3 && inside < 15);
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
