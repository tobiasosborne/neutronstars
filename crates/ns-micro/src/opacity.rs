//! Mode-resolved opacities: the certified fast path over the exact kernels.
//!
//! Truth: `pipeline.mode-opacities`, `pipeline.free-free-opacity`,
//! `pipeline.scattering-opacity`, `opacity.ff-effective-frequency`,
//! `opacity.damping-frequencies`, `opacity.mode-absorption-opacity`,
//! `opacity.mode-scattering-opacity`, `opacity.approx-ff-non-born-correction`,
//! `pipeline.vacuum-mode-conversion`.
//!
//! At fixed field and frequency the expensive physics depends on temperature
//! alone. Each [`Line`] therefore stores one short polynomial in `ln T` per
//! Coulomb logarithm, computed from the exact kernels and checked against them.
//! Bound electrons add nine thermal averages, see `bound`.

use crate::atoms::{Atoms, Grid};
use crate::bound::{Averages, Partial, Place, RHO_LOW, T_LOW};
use crate::constants::*;
use crate::distorted::PairsAt;
use crate::dual::{D2, Real};
use crate::eos::Eos;
use crate::ffmag::{ZETA_E_GROUND, coulomb_logs, time_domain};
use crate::gaunt::{gaunt_thermal, gaunt_thermal_born};
use crate::modes::{Channel, Modes, channel, modes};
use crate::special::Cheb;
use crate::vacuum::{Vacuum, vacuum};
use std::path::Path;
use std::sync::Arc;

pub const T_MIN: f64 = 5e4;
pub const T_MAX: f64 = 1e7;
/// Lowest field for [`Matter::Partial`]: below it the adiabatic treatment of the
/// moving electron fails by more than a percent of the binding energy.
const B_PARTIAL: f64 = 2e12;
/// Number of `ln T` panels and polynomial coefficients per panel.
const PANELS: usize = 5;
const NC: usize = 11;

/// Composition of the plasma.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Matter {
    /// Fully ionised hydrogen, ideal gas.
    Ionised,
    /// Electrons, protons and moving atoms in ionisation equilibrium, non-ideal.
    Partial,
}

/// Correction of the Born free-free logarithm at low photon and thermal energy.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum NonBorn {
    /// The best the composition allows: `DistortedWaves` for [`Matter::Partial`],
    /// `ZeroFieldRatio` for [`Matter::Ionised`].
    #[default]
    Auto,
    /// First Born approximation, exact in the field.
    None,
    /// PC03: multiply by the zero-field ratio exact/Born, from our own exact factor.
    /// It enhances absorption. In a quantising field the free pairs absorb less than
    /// Born instead; without bound states this ansatz has the wrong sign.
    ZeroFieldRatio,
    /// Exact motion along the field in the Coulomb potential, see [`crate::distorted`].
    /// Needs the bound states of [`Matter::Partial`], which carry the rest.
    DistortedWaves,
}

#[derive(Clone, Copy, Debug)]
pub struct Config {
    pub b: f64,
    pub matter: Matter,
    pub non_born: NonBorn,
}

/// An input outside the domain, with the offending values in the text.
#[derive(Clone, Debug, PartialEq)]
pub struct Error(pub String);
impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}
impl std::error::Error for Error {}

macro_rules! domain {
    ($c:expr, $($a:tt)*) => { if !$c { return Err(Error(format!($($a)*))); } };
}


/// Everything that depends on the field alone.
#[derive(Clone, Debug)]
pub struct Micro {
    pub b: f64,
    pub vac: Vacuum,
    pub non_born: NonBorn,
    /// Temperatures covered by a [`Line`], K.
    pub t_range: [f64; 2],
    wce: f64,
    wcp: f64,
    bound: Option<Arc<Bound>>,
}
#[derive(Debug)]
struct Bound {
    partial: Partial,
    /// The probes of `partial` that have an equilibrium: index and state.
    probes: Vec<(usize, Point)>,
}

/// Free-free logarithm polynomials: `nu_ei/n_e` for alpha = 0 and |alpha| = 1.
type Panel = [[f64; 2]; NC];

/// Everything that depends on field and frequency.
#[derive(Clone, Debug)]
pub struct Line {
    pub nu: f64,
    /// Largest relative residual of the polynomials against the exact kernels,
    /// measured at points not used in the fit.
    pub cert: f64,
    /// Largest spurious negative bound absorption that was removed, relative to the
    /// total absorption of the same polarisation. 0 for `Matter::Ionised`.
    pub removed: f64,
    w: f64,
    /// `omega + alpha w_ce` and `omega - alpha w_cp`.
    re: [f64; 3],
    rp: [f64; 3],
    nu_e: f64,
    nu_p: f64,
    vac: Vacuum,
    panels: [Panel; PANELS],
    /// `d x/d ln T` in a panel.
    dx: f64,
    bound: Option<Averages>,
}

/// One thermodynamic state.
#[derive(Clone, Copy, Debug)]
pub struct Point {
    pub rho: f64,
    pub t: f64,
    pub eos: Eos,
    /// `4 pi e^2 n_e / m_e` and the same divided by `rho c`.
    wpe2: D2,
    wpe2_rho_c: D2,
    /// Plasma frequency of the free electrons, `n_e` slopes halved.
    wpe: D2,
    /// Coulomb part of the logarithm of the pair density; 0 for `Matter::Ionised`.
    ln_pair: D2,
    panel: usize,
    /// Position in the panel, [-1, 1].
    x: f64,
    place: Option<Place>,
}

/// Angle-independent part of an evaluation: reuse it over a set of angles.
#[derive(Clone, Copy, Debug)]
pub struct Slab<'a, R> {
    /// Absorption and scattering opacity per cyclic polarisation, cm^2/g.
    pub kappa_abs_a: [R; 3],
    pub sigma_sca: [R; 3],
    chi: [R; 3],
    vac: &'a Vacuum,
}

#[derive(Clone, Copy, Debug)]
pub struct Opacity<R> {
    pub kappa_abs: [R; 2],
    pub kappa_sca: [R; 2],
    pub e2: [[R; 3]; 2],
    pub sigma_sca: [R; 3],
    /// Real part of `n^2`; `<= 0` means the mode is evanescent.
    pub n2: [R; 2],
    /// `[K_X, 1/K_O]`.
    pub k: [R; 2],
    /// `beta_pol = beta[0]/beta[1]`; the vacuum resonance is `beta[0] = 0`.
    pub beta: [R; 2],
}
pub type ModeOpacity = Opacity<f64>;
pub type ModeOpacityD = Opacity<D2>;

/// Vacuum resonance at fixed frequency, angle and temperature.
#[derive(Clone, Copy, Debug)]
pub struct VacuumResonance {
    /// Density at which `beta_pol = 0`, g/cm^3.
    pub rho_v: f64,
    /// Adiabaticity per unit scale height: `gamma = gamma_h * H_rho`, 1/cm.
    pub gamma_h: f64,
    /// `|n_X - n_O|` at the resonance.
    pub dn: f64,
}
impl VacuumResonance {
    /// Probability that a photon jumps between branches (keeps its X/O character
    /// label unchanged in the sense of Lai & Ho 2002): `exp(-pi gamma/2)`.
    pub fn p_jump(&self, h_rho: f64) -> f64 {
        assert!(h_rho > 0.0, "p_jump: H_rho = {h_rho}");
        (-0.5 * std::f64::consts::PI * self.gamma_h * h_rho).exp()
    }
}

impl Micro {
    /// For [`Matter::Partial`] this solves some thousand atomic states and takes a
    /// minute on twelve cores; see [`Micro::cached`].
    pub fn new(c: Config) -> Result<Micro, Error> {
        Micro::with(c, None)
    }
    /// Like [`Micro::new`], keeping the computed atomic table in `dir`.
    pub fn cached(c: Config, dir: &Path) -> Result<Micro, Error> {
        Micro::with(c, Some(dir))
    }
    /// [`Matter::Partial`] with a given atomic table.
    pub fn from_atoms(c: Config, atoms: Atoms) -> Result<Micro, Error> {
        domain!(c.matter == Matter::Partial, "Micro::from_atoms: atoms in {:?} matter", c.matter);
        Micro::bare(c)?.join(atoms)
    }
    fn with(c: Config, dir: Option<&Path>) -> Result<Micro, Error> {
        let mut m = Micro::bare(c)?;
        if c.matter == Matter::Partial {
            let g = Grid::default();
            let atoms = match dir {
                None => Atoms::new(c.b, &g),
                Some(d) => Atoms::cached(c.b, &g, d).map_err(|e| Error(format!("Micro::cached: {}: {e}", d.display())))?,
            };
            m = m.join(atoms)?;
        }
        Ok(m)
    }
    fn bare(c: Config) -> Result<Micro, Error> {
        domain!((1e11..=1e14).contains(&c.b), "Micro::new: B = {} G outside [1e11, 1e14]", c.b);
        domain!(c.matter == Matter::Ionised || (B_PARTIAL..=1e14).contains(&c.b), "Micro::new: Matter::Partial needs B in [{B_PARTIAL}, 1e14] G, got {}", c.b);
        let non_born = match (c.non_born, c.matter) {
            (NonBorn::Auto, Matter::Ionised) => NonBorn::ZeroFieldRatio,
            (NonBorn::Auto, Matter::Partial) => NonBorn::DistortedWaves,
            (x, _) => x,
        };
        domain!(non_born != NonBorn::DistortedWaves || c.matter == Matter::Partial, "Micro::new: NonBorn::DistortedWaves without the bound states of Matter::Partial would miss most of the absorption");
        Ok(Micro { b: c.b, vac: vacuum(c.b), non_born, t_range: [T_MIN, T_MAX], wce: omega_ce(c.b), wcp: omega_cp(c.b), bound: None })
    }
    fn join(mut self, atoms: Atoms) -> Result<Micro, Error> {
        let partial = Partial::new(atoms, self.b).map_err(Error)?;
        self.t_range = [T_LOW, partial.t_max()];
        let bare = Bound { partial, probes: vec![] };
        self.bound = Some(Arc::new(bare));
        let mut probes = vec![];
        for (i, p) in self.partial().unwrap().probes().iter().enumerate() {
            if let Ok(x) = self.point(p.rho, p.t) {
                probes.push((i, x));
            }
        }
        Arc::get_mut(self.bound.as_mut().unwrap()).unwrap().probes = probes;
        Ok(self)
    }
    /// The atoms behind [`Matter::Partial`].
    pub fn partial(&self) -> Option<&Partial> {
        self.bound.as_ref().map(|b| &b.partial)
    }

    /// Exact `nu_ei / n_e` for (alpha = 0, |alpha| = 1), cm^3/s: the slow path.
    /// `hot` selects the representation that is valid up to `t_hot >= t`.
    pub fn collision_rate_exact(&self, nu: f64, t: f64, t_hot: f64) -> [f64; 2] {
        self.collision_rate(nu, t, t_hot, self.pairs_at(nu).as_ref())
    }
    fn pairs_at(&self, nu: f64) -> Option<PairsAt> {
        (self.non_born == NonBorn::DistortedWaves).then(|| self.partial().expect("DistortedWaves needs Matter::Partial").atoms.pairs.at(H * nu / (2.0 * RY)))
    }
    fn collision_rate(&self, nu: f64, t: f64, t_hot: f64, pairs: Option<&PairsAt>) -> [f64; 2] {
        let u = H * nu / (KB * t);
        let ze = HBAR * self.wce / (KB * t);
        let (l0, l1) = if ze * t / t_hot >= ZETA_E_GROUND { coulomb_logs(u, ze) } else { time_domain(u, ze, true) };
        let nb = match self.non_born {
            NonBorn::Auto => unreachable!("resolved in Micro::with"),
            NonBorn::None => [1.0; 2],
            NonBorn::ZeroFieldRatio => [gaunt_thermal(u, RY / (KB * t)) / gaunt_thermal_born(u); 2],
            // opacity.ff-distorted-waves
            NonBorn::DistortedWaves => pairs.unwrap().eval(KB * t / (2.0 * RY)),
        };
        // opacity.ff-effective-frequency (PC03 eq. 41) without n_e
        let pre = 4.0 / 3.0 * (2.0 * std::f64::consts::PI / (ME * KB * t)).sqrt() * E.powi(4) / (H * nu)
            * -(-u).exp_m1();
        [pre * nb[0] * l0, pre * nb[1] * l1]
    }

    /// Prepare one photon frequency (Hz).
    pub fn line(&self, nu: f64) -> Result<Line, Error> {
        domain!((1e13..=1e20).contains(&nu), "Micro::line: nu = {nu} Hz outside [1e13, 1e20]");
        let ha = H * nu / (2.0 * RY);
        if let Some(p) = self.partial() {
            let ([lo, hi], ev) = (p.atoms.pairs.w, 2.0 * RY / EV);
            domain!((lo..=hi).contains(&ha), "Micro::line: nu = {nu} Hz, {:.4} eV, outside [{:.4}, {:.1}] eV of Matter::Partial", ha * ev, lo * ev, hi * ev);
        }
        let w = 2.0 * std::f64::consts::PI * nu;
        let [t0, t1] = self.t_range;
        let (l0, dl) = (t0.ln(), (t1 / t0).ln() / PANELS as f64);
        let pairs = self.pairs_at(nu);
        let mut panels = [[[0.0; 2]; NC]; PANELS];
        let mut cert = 0.0f64;
        for (i, panel) in panels.iter_mut().enumerate() {
            let a = l0 + i as f64 * dl;
            let t_hot = (a + dl).exp();
            // The rates vary by decades, their logarithms by little.
            let ln = |x: f64| self.collision_rate(nu, x.exp().clamp(t0, t1), t_hot, pairs.as_ref()).map(f64::ln);
            let y: Vec<[f64; 2]> = Cheb::nodes(a, a + dl, NC).iter().map(|&x| ln(x)).collect();
            for k in 0..2 {
                let c = Cheb::from_nodes(a, a + dl, &y.iter().map(|v| v[k]).collect::<Vec<_>>()).to_monomial();
                for j in 0..NC {
                    panel[j][k] = c[j];
                }
            }
            for f in [0.0, 0.93] {
                let e = ln(a + f * dl);
                let p = horner(panel, 2.0 * f - 1.0);
                cert = cert.max((p[0].0 - e[0]).abs()).max((p[1].0 - e[1]).abs());
            }
        }
        let g = |m: f64| 2.0 / 3.0 * E * E * w * w / (m * C * C * C); // opacity.damping-frequencies
        let mut line = Line {
            nu,
            cert,
            removed: 0.0,
            w,
            re: [-1.0, 0.0, 1.0].map(|a| w + a * self.wce),
            rp: [-1.0, 0.0, 1.0].map(|a| w - a * self.wcp),
            nu_e: g(ME),
            nu_p: g(MP),
            vac: self.vac,
            panels,
            dx: 2.0 / dl,
            bound: None,
        };
        if let Some(b) = &self.bound {
            let av = b.partial.averages(ha);
            // Certificate: fast against exact averages, relative to the full opacity.
            line.bound = Some(av);
            let av = line.bound.as_ref().unwrap();
            let (mut worst, mut removed) = (0.0f64, 0.0f64);
            for (i, p) in &b.probes {
                let place = p.place.as_ref().unwrap();
                let (s, fast, exact) = (line.slab(p), av.eval::<f64>(place), av.exact[*i]);
                let k = place.pairs_per_g.v * -(-H * nu / (KB * p.t)).exp_m1();
                let chi = s.chi.iter().fold(0.0f64, |a, x| a.max(x.abs()));
                for q in 0..3 {
                    let d = |f: [f64; 3], e: [f64; 3]| (f[q] - e[q]).abs();
                    worst = worst.max(d(fast.abs, exact.abs) * k / s.kappa_abs_a[q]).max(d(fast.sca, exact.sca) * place.per_g.v / s.sigma_sca[q]).max(d(fast.chi, exact.chi) * place.n_h.v / chi);
                    removed = removed.max(av.removed[*i][q] * k / s.kappa_abs_a[q]);
                }
            }
            (line.cert, line.removed) = (line.cert.max(worst), removed);
        }
        Ok(line)
    }

    /// Prepare one state (g/cm^3, K).
    pub fn point(&self, rho: f64, t: f64) -> Result<Point, Error> {
        domain!((T_MIN..=T_MAX).contains(&t), "Micro::point: T = {t} K outside [{T_MIN}, {T_MAX}]");
        domain!((1e-9..=1e3).contains(&rho), "Micro::point: rho = {rho} g/cm^3 outside [1e-9, 1e3]");
        let (eos, ln_pair, place) = match self.partial() {
            None => (Eos::ionised(rho, t, self.b), D2::default(), None),
            Some(p) => {
                domain!((T_LOW..=p.t_max()).contains(&t) && rho >= RHO_LOW, "Micro::point: rho = {rho} g/cm^3, T = {t} K outside [{RHO_LOW}, 1e3] x [{T_LOW}, {:.4e}] of Matter::Partial", p.t_max());
                let b = p.saha.balance(rho, t).map_err(Error)?;
                let place = p.place(rho, t, &b).map_err(Error)?;
                (b.eos, b.ln_pair, Some(place))
            }
        };
        let wpe2 = eos.n_e.scale(4.0 * std::f64::consts::PI * E * E / ME);
        let q = wpe2.scale(1.0 / (rho * C));
        let [t0, t1] = self.t_range;
        let y = (t / t0).ln() / ((t1 / t0).ln() / PANELS as f64);
        let panel = (y as usize).min(PANELS - 1);
        Ok(Point { rho, t, eos, wpe2, wpe2_rho_c: D2 { r: q.r - q.v, ..q }, wpe: wpe2.sqrt(), ln_pair, panel, x: 2.0 * (y - panel as f64) - 1.0, place })
    }
}

/// Polynomial and derivative with respect to `x`, both logarithms at once.
#[inline(always)]
fn horner(p: &Panel, x: f64) -> [(f64, f64); 2] {
    let (mut v, mut d) = (p[NC - 1], [0.0; 2]);
    for c in p[..NC - 1].iter().rev() {
        for k in 0..2 {
            d[k] = d[k] * x + v[k];
            v[k] = v[k] * x + c[k];
        }
    }
    [(v[0], d[0]), (v[1], d[1])]
}

impl Line {
    #[inline(always)]
    fn slab_impl<R: Real>(&self, p: &Point) -> Slab<'_, R> {
        let h = horner(&self.panels[p.panel], p.x);
        let ne = R::lift(p.eos.n_e);
        // opacity.pair-screening: a photon of frequency w probes distances up to v/w.
        // There the plasma has lowered ln n_pair by the mean of (1 - e^-x)/x ~ 1/(1 + x/2)
        // of its full value, x = kappa v/w = w_pe/w.
        let near = R::cst(1.0) / R::lift(p.wpe).scale(0.5 / self.w).shift(1.0);
        let rare = R::lift(p.ln_pair) * near;
        let rate = h.map(|(v, d)| ne * (R::lift(D2 { v, r: 0.0, t: d * self.dx }) + rare).exp());
        let ch: [Channel<R>; 3] = std::array::from_fn(|a| {
            channel(self.w, self.re[a], self.rp[a], self.nu_e, self.nu_p, ME_MP, rate[usize::from(a != 1)])
        });
        let (wr, wc) = (R::lift(p.wpe2), R::lift(p.wpe2_rho_c));
        let mut s = Slab {
            kappa_abs_a: std::array::from_fn(|a| wc * ch[a].ff),
            sigma_sca: std::array::from_fn(|a| wc * (ch[a].se + ch[a].sp)),
            chi: std::array::from_fn(|a| -(wr * ch[a].h)),
            vac: &self.vac,
        };
        if let (Some(b), Some(at)) = (&self.bound, &p.place) {
            let q = b.eval::<R>(at);
            // 1 - exp(-u), u = h nu/kT, d u/d ln T = -u
            let u = H * self.nu / (KB * p.t);
            let e = (-u).exp();
            let k = R::lift(at.pairs_per_g) * R::lift(D2 { v: 1.0 - e, r: 0.0, t: -u * e });
            for a in 0..3 {
                s.kappa_abs_a[a] = s.kappa_abs_a[a] + k * q.abs[a];
                s.chi[a] = s.chi[a] + R::lift(at.n_h) * q.chi[a];
                s.sigma_sca[a] = s.sigma_sca[a] + R::lift(at.per_g) * q.sca[a];
            }
        }
        s
    }
    /// The same line without its bound electrons.
    pub fn free_only(&self) -> Line {
        Line { bound: None, ..self.clone() }
    }
    /// Absorption opacity by bound electrons alone, per cyclic polarisation, cm^2/g.
    pub fn bound_abs(&self, p: &Point) -> [f64; 3] {
        match (&self.bound, &p.place) {
            (Some(b), Some(at)) => {
                let k = at.pairs_per_g.v * -(-H * self.nu / (KB * p.t)).exp_m1();
                b.eval::<f64>(at).abs.map(|q| k * q)
            }
            _ => [0.0; 3],
        }
    }
    /// Angle-independent part, values only.
    pub fn slab(&self, p: &Point) -> Slab<'_, f64> {
        self.slab_impl(p)
    }
    /// Angle-independent part with derivatives.
    pub fn slab_d(&self, p: &Point) -> Slab<'_, D2> {
        self.slab_impl(p)
    }
    /// Both modes, all processes, at `mu_b = cos(theta_kB)`.
    pub fn eval(&self, p: &Point, mu_b: f64) -> ModeOpacity {
        self.slab_impl::<f64>(p).at(mu_b)
    }
    /// The same with exact derivatives of the evaluated function.
    pub fn eval_d(&self, p: &Point, mu_b: f64) -> ModeOpacityD {
        self.slab_impl::<D2>(p).at(mu_b)
    }

    /// Density where the plasma and vacuum contributions to `beta_pol` cancel.
    pub fn vacuum_resonance(&self, m: &Micro, mu_b: f64, t: f64) -> Result<Option<VacuumResonance>, Error> {
        domain!(mu_b.abs() < 1.0 && mu_b != 0.0, "vacuum_resonance: mu_b = {mu_b} must be in (-1, 1) without 0");
        // Leading cancellation w_pe^2 = w^2 (q + m), then Newton on the full numerator.
        let mut rho = self.w * self.w * (self.vac.q + self.vac.m) * ME * MH / (4.0 * std::f64::consts::PI * E * E);
        for _ in 0..50 {
            if !(1e-9..=1e3).contains(&rho) {
                return Ok(None);
            }
            let o = self.eval_d(&m.point(rho, t)?, mu_b);
            let step = o.beta[0].v / o.beta[0].r;
            if step.abs() < 1e-13 {
                let dn = (o.n2[0].v.sqrt() - o.n2[1].v.sqrt()).abs();
                // tan 2 theta_m = 1/beta: at resonance 2 |theta_m'| = |d beta/d ln rho| / H_rho.
                let dbeta = (o.beta[0].r / o.beta[1].v).abs();
                return Ok(Some(VacuumResonance { rho_v: rho, gamma_h: self.w / C * dn / dbeta, dn }));
            }
            rho *= (-step.clamp(-1.0, 1.0)).exp();
        }
        Err(Error(format!("vacuum_resonance: no convergence at nu = {}, mu_b = {mu_b}, T = {t}, last rho = {rho}", self.nu)))
    }
}

impl<R: Real> Slab<'_, R> {
    #[inline(always)]
    pub fn at(&self, mu_b: f64) -> Opacity<R> {
        debug_assert!(mu_b.abs() <= 1.0, "Slab::at: mu_b = {mu_b}");
        let m: Modes<R> = modes(self.chi, self.vac, mu_b);
        let dot = |j: usize, s: &[R; 3]| m.e2[j][0] * s[0] + m.e2[j][1] * s[1] + m.e2[j][2] * s[2];
        Opacity {
            kappa_abs: [dot(0, &self.kappa_abs_a), dot(1, &self.kappa_abs_a)],
            kappa_sca: [dot(0, &self.sigma_sca), dot(1, &self.sigma_sca)],
            e2: m.e2,
            sigma_sca: self.sigma_sca,
            n2: m.n2,
            k: m.k,
            beta: m.beta,
        }
    }
}
