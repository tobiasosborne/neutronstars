//! Radiative and hydrostatic equilibrium: Newton's method for ln T at the depth nodes.
//!
//! Hydrostatics is P = g m (rt.hydrostatic-column-mcphac), so every opacity at a given depth is a
//! function of the local temperature alone. The energy equation is used in its flux form: the
//! weak statement "flux through the layer around node k = sigma T_eff^4 / 4 pi" at every k
//! (rt.flux-constraints-val, rt.energy-balance-spw09), which the discrete transfer equation
//! makes identical to local radiative equilibrium.
use crate::consts::*;
use crate::lines::LineSet;
use crate::linalg::Lu;
use crate::medium::Medium;
use crate::quad::{gauss_legendre, Basis, NP, P};
use crate::simd::{assert_cpu, V};
use crate::transfer::*;
use rayon::prelude::*;
use std::f64::consts::PI;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Extent {
    SemiInfinite,
    /// finite hydrogen column, g/cm^2, over a `LowerBoundary`
    Finite(f64),
}

#[derive(Clone, Copy, Debug)]
pub struct ModelSpec {
    pub teff: f64,
    pub gravity: f64,
    /// angle between B and the surface normal, rad, in [0, pi/2]
    pub theta_bn: f64,
    pub column: Extent,
}

#[derive(Clone, Debug)]
pub struct SolverConfig {
    pub m_top: f64,
    /// base of a semi-infinite model, g/cm^2
    pub m_bot: f64,
    pub elements: usize,
    /// rings in cos theta_kB and azimuths per ring (inclined field only)
    pub rings: usize,
    pub azimuths: usize,
    /// Gauss nodes per frequency panel
    pub nu_order: usize,
    /// panels per e-fold of frequency
    pub nu_panels: f64,
    /// required |F/F_0 - 1| at every depth and local radiative equilibrium error
    pub tol: f64,
    /// a model whose balance stalls above `tol`, also with the frequencies doubled, is returned all the same if both
    /// errors are below this (0 = never); `Report` holds the errors reached
    pub accept: f64,
    pub max_newton: usize,
    pub conversion: Conversion,
    pub parallel: bool,
    /// band in units of k T_eff with the full density; half of it outside
    pub dense: (f64, f64),
    /// the same two numbers for the coarse problem (start and preconditioner)
    pub coarse_nu: (usize, f64),
    /// double-Gauss angles instead of the pencil-resolving map
    pub double_gauss: bool,
}
impl Default for SolverConfig {
    fn default() -> Self {
        SolverConfig {
            m_top: 1e-7,
            m_bot: 1e4,
            elements: 26,
            rings: 8,
            azimuths: 8,
            nu_order: 4,
            nu_panels: 4.0,
            tol: 1e-6,
            accept: 0.0,
            max_newton: 30,
            conversion: Conversion::Partial,
            parallel: true,
            dense: (0.1, 20.0),
            coarse_nu: (2, 2.0),
            double_gauss: false,
        }
    }
}

#[derive(Debug, Clone)]
pub enum AtmError {
    Domain(String),
    NotConverged { report: Box<Report> },
}
impl std::fmt::Display for AtmError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            AtmError::Domain(s) => write!(f, "domain error: {s}"),
            AtmError::NotConverged { report } => write!(f, "not converged: {report:?}"),
        }
    }
}
impl std::error::Error for AtmError {}

#[derive(Clone, Debug, Default)]
pub struct Report {
    pub label: String,
    /// per Newton iteration: (max flux error, max equilibrium error, step max |dlnT|)
    pub history: Vec<(f64, f64, f64)>,
    /// the same for the coarse problem that supplies the start
    pub coarse_history: Vec<(f64, f64, f64)>,
    pub flux_error: f64,
    pub equilibrium_error: f64,
    pub frequencies: usize,
    /// times the frequency grids were doubled to get past an undersampled vacuum resonance
    pub refinements: usize,
    pub lines: usize,
    pub seconds: f64,
}

/// Gauss panels in ln nu covering [emin, emax] keV, geometric around the proton cyclotron line.
///
/// The panel edges form a lattice fixed by the field alone (the requested range is widened to whole
/// panels), so models of different T_eff at one field share their frequencies, and with them the
/// tabulated collision rates.
///
/// `dense` = (from, to) keV is the band that needs `per_efold` panels, because the vacuum resonance deposits
/// heat there; outside it neighbouring panels are merged in pairs.
pub fn frequency_grid(emin: f64, emax: f64, b: f64, order: usize, per_efold: f64, dense: (f64, f64)) -> Vec<(f64, f64)> {
    assert!(emin > 0.0 && emax > emin, "frequency_grid: [{emin}, {emax}] keV");
    const NEAR: [f64; 5] = [0.0, 0.0015, 0.012, 0.08, 0.4];
    let l = if b > 0.0 { (HBAR * E * b / (MP * C) / KEV).ln() } else { 0.0 };
    let d = 1.0 / per_efold;
    // k-th edge at a distance from the line
    let edge = |k: usize| if b > 0.0 { if k < 5 { NEAR[k] } else { NEAR[4] + (k - 4) as f64 * d } } else { k as f64 * d };
    let (lo, hi) = (emin.ln(), emax.ln());
    let mut panels = vec![];
    for sign in [-1.0, 1.0] {
        for k in 0.. {
            let (x, y) = (l + sign * edge(k), l + sign * edge(k + 1));
            if (sign < 0.0 && x <= lo) || (sign > 0.0 && x >= hi) {
                break;
            }
            // wide panels next to the line are split to the requested density
            let n = ((y - x).abs() * per_efold - 1e-9).ceil().max(1.0) as usize;
            for i in 0..n {
                let (p, q) = (x + (y - x) * i as f64 / n as f64, x + (y - x) * (i + 1) as f64 / n as f64);
                let (p, q) = (p.min(q), p.max(q));
                if q > lo && p < hi {
                    panels.push((p, q));
                }
            }
        }
    }
    panels.sort_by(|a, b| a.0.total_cmp(&b.0));
    // merge pairs of full-width panels; the pairing is counted from the line, so it is part of the lattice
    let (da, db) = (dense.0.ln(), dense.1.ln());
    let full = |p: &(f64, f64)| (p.1 - p.0 - d).abs() < 1e-9;
    let index = |p: &(f64, f64)| if p.0 >= l { ((p.0 - l - edge(if b > 0.0 { 4 } else { 0 })) / d).round() as i64 } else { ((l - p.1 - edge(if b > 0.0 { 4 } else { 0 })) / d).round() as i64 };
    let mut merged: Vec<(f64, f64)> = vec![];
    for p in panels {
        if let Some(q) = merged.last_mut() {
            let outside = p.0 >= db || p.1 <= da;
            let outside_q = q.0 >= db || q.1 <= da;
            if full(&p) && full(q) && outside && outside_q && index(q).min(index(&p)).rem_euclid(2) == 0 && (index(q) - index(&p)).abs() == 1 {
                q.1 = p.1;
                continue;
            }
        }
        merged.push(p);
    }
    let panels = merged;
    let mut out = vec![];
    for (p, q) in panels {
        let (x, w) = gauss_legendre(order, p, q);
        for (x, w) in x.into_iter().zip(w) {
            let nu = x.exp() * KEV / H;
            out.push((nu, w * nu));
        }
    }
    out
}

#[derive(Clone, Debug)]
pub enum AnyLines {
    Aligned(LineSet<V>),
    Inclined(LineSet<f64>),
}
pub enum AnySystem {
    Aligned(NuSystem<V>),
    Inclined(NuSystem<f64>),
}
macro_rules! each {
    ($s:expr, $x:ident => $e:expr) => {
        match $s {
            AnySystem::Aligned($x) => $e,
            AnySystem::Inclined($x) => $e,
        }
    };
}

impl AnySystem {
    /// Strict solution at every depth, see `NuSystem::solve`.
    pub fn solve(&mut self, tol: f64) {
        each!(self, s => s.solve(tol))
    }
    /// Depth nodes of this frequency.
    pub fn nodes(&self) -> usize {
        each!(self, s => s.n.nq)
    }
    pub fn emergent(&self, col: &Column, dirs: &[(f64, f64)], theta_bn: f64, base: Option<&dyn LowerBoundary>) -> Vec<[f64; 2]> {
        each!(self, s => s.emergent(col, dirs, theta_bn, base))
    }
    pub fn parts(&self, col: &Column, cs: &[f64], mus: &[f64]) -> crate::parts::Parts {
        each!(self, s => s.parts(col, cs, mus))
    }
}

impl AnyLines {
    pub fn new(magnetised: bool, theta_bn: f64, rings: usize, azimuths: usize, double_gauss: bool) -> Self {
        if !magnetised || theta_bn < 1e-6 {
            AnyLines::Aligned(if double_gauss { LineSet::double_gauss(rings) } else { LineSet::aligned(rings) })
        } else {
            AnyLines::Inclined(LineSet::inclined(rings, azimuths, theta_bn))
        }
    }
    pub fn count(&self) -> usize {
        2 * crate::simd::L
            * match self {
                AnyLines::Aligned(l) => l.chunks.len(),
                AnyLines::Inclined(l) => l.chunks.len(),
            }
    }
    pub fn system(&self, col: &Column, nu: f64, base: Option<&dyn LowerBoundary>, theta_bn: f64, o: MeshOptions) -> AnySystem {
        match self {
            AnyLines::Aligned(l) => AnySystem::Aligned(NuSystem::new(col, nu, l, base, theta_bn, o)),
            AnyLines::Inclined(l) => AnySystem::Inclined(NuSystem::new(col, nu, l, base, theta_bn, o)),
        }
    }
}

/// Discretised model: everything but the temperature.
pub struct Problem<'a> {
    pub medium: &'a dyn Medium,
    pub base: Option<&'a dyn LowerBoundary>,
    pub spec: ModelSpec,
    pub mesh: Mesh,
    pub nus: Vec<(f64, f64)>,
    pub lines: AnyLines,
    pub conversion: Conversion,
    pub parallel: bool,
}

pub struct Balance {
    /// the N equations, see `Problem::rows`
    pub eq: Vec<f64>,
    pub totals: Totals,
    pub flux_error: f64,
    pub equilibrium_error: f64,
}

impl<'a> Problem<'a> {
    pub fn h0(&self) -> f64 {
        SIGMA_SB * self.spec.teff.powi(4) / (4.0 * PI)
    }
    fn map<T: Send>(&self, f: impl Fn(usize) -> T + Sync + Send) -> Vec<T> {
        if self.parallel {
            (0..self.nus.len()).into_par_iter().map(f).collect()
        } else {
            (0..self.nus.len()).map(f).collect()
        }
    }
    pub fn systems(&self, theta: &[f64], warm: Option<&[AnySystem]>, tol: f64, derivatives: bool) -> Vec<AnySystem> {
        let col = Column::new(self.medium, self.spec.gravity, &self.mesh, theta);
        let o = MeshOptions { conversion: self.conversion, wien_step: 0.0, derivatives, ..MeshOptions::default() };
        self.map(|i| {
            let mut s = self.lines.system(&col, self.nus[i].0, self.base, self.spec.theta_bn, o);
            each!(&mut s, s => {
                if let Some(w) = warm {
                    let wx = each!(&w[i], w => &w.x);
                    if wx.len() == s.x.len() {
                        s.x.copy_from_slice(wx);
                    }
                }
                s.solve_for_balance(tol);
            });
            s
        })
    }
    /// Conductive Eddington flux (16 sigma T^4 / 3 kappa_c m) dlnT/dx / 4 pi, weak form.
    fn conduction(&self, theta: &[f64], dth: Option<&[f64]>, t: &mut Totals) {
        let bas = Basis::get();
        let hc = |lnt: f64, x: f64, g: f64| {
            let (t, m) = (lnt.exp(), x.exp());
            let k = self.medium.conductive_opacity(self.medium.density(self.spec.gravity * m, t), t);
            if k.is_infinite() { 0.0 } else { 4.0 * SIGMA_SB * t.powi(4) / (3.0 * PI * k * m) * g }
        };
        let xs = self.mesh.nodes();
        for e in 0..self.mesh.n_elem() {
            let h = self.mesh.v[e + 1] - self.mesh.v[e];
            for q in 0..NP {
                let i = e * P + q;
                let grad = |f: &[f64]| (0..NP).map(|k| bas.d[q][k] * f[e * P + k]).sum::<f64>() * 2.0 / h;
                let g = grad(theta);
                let f = match dth {
                    None => hc(theta[i], xs[i], g),
                    Some(d) => {
                        let s = 1e-6;
                        (hc(theta[i] + s * d[i], xs[i], g + s * grad(d)) - hc(theta[i], xs[i], g)) / s
                    }
                };
                let mut v = 0.0;
                for k in 0..NP {
                    v += bas.d[q][k];
                    if k < P {
                        t.c[e * P + k] -= bas.w[q] * v * f;
                    }
                    t.rd[e * P + k] -= bas.w[q] * bas.d[q][k] * f;
                }
            }
        }
    }
    /// The N equations of the energy balance. Row 0: H_top. Row k + 1: where the layer around node k is
    /// opaque (emission em_ref > H_0), the flux through it; where it is transparent, local radiative
    /// equilibrium as ln(absorption / emission). The two forms are linear combinations of each other; each is
    /// evaluated where it does not cancel. The logarithm makes the Wien tail of a cold layer nearly linear in 1/T.
    pub fn rows(&self, t: &Totals, em_ref: &[f64]) -> Vec<f64> {
        let h0 = self.h0();
        let n = t.rd.len();
        let mut eq = vec![0.0; n];
        eq[0] = t.h_top / h0 - 1.0;
        for k in 0..n - 1 {
            eq[k + 1] = if em_ref[k].abs() < h0 { ln_ratio(t.rd[k] / t.em[k]).0 } else { t.c[k] / h0 - 1.0 };
            assert!(eq[k + 1].is_finite(), "energy balance of node {k}: heating {:e}, emission {:e}, flux {:e}", t.rd[k], t.em[k], t.c[k]);
        }
        eq
    }
    /// Variation of `rows` at the state `t0` for the variation `t` of the totals.
    fn d_rows(&self, t0: &Totals, t: &Totals) -> Vec<f64> {
        let h0 = self.h0();
        let n = t.rd.len();
        let mut eq = vec![0.0; n];
        eq[0] = t.h_top / h0;
        for k in 0..n - 1 {
            eq[k + 1] = if t0.em[k].abs() < h0 {
                let x = t0.rd[k] / t0.em[k];
                ln_ratio(x).1 * (t.rd[k] / t0.em[k] - x * t.em[k] / t0.em[k])
            } else {
                t.c[k] / h0
            };
        }
        eq
    }
    /// Energy balance summed over the frequencies, with conduction.
    pub fn totals(&self, theta: &[f64], sys: &[AnySystem]) -> Totals {
        let n = theta.len();
        let parts = self.map(|i| {
            let mut t = Totals::new(n);
            each!(&sys[i], s => s.accumulate(self.nus[i].1, &mut t));
            t
        });
        let mut t = Totals::new(n);
        parts.iter().for_each(|p| t.add(p));
        self.conduction(theta, None, &mut t);
        t
    }
    pub fn balance(&self, theta: &[f64], sys: &[AnySystem]) -> Balance {
        let n = theta.len();
        let t = self.totals(theta, sys);
        let h0 = self.h0();
        let mut flux_error = (t.h_top / h0 - 1.0).abs();
        let mut equilibrium_error = 0.0f64;
        for k in 0..n - 1 {
            flux_error = flux_error.max((t.c[k] / h0 - 1.0).abs());
            let r = if t.em[k].abs() < h0 { t.rd[k] } else { t.c[k] - if k > 0 { t.c[k - 1] } else { t.h_top } };
            equilibrium_error = equilibrium_error.max((r / t.em[k]).abs());
        }
        Balance { eq: self.rows(&t, &t.em), flux_error, equilibrium_error, totals: t }
    }
    /// Directional derivative of `Balance::eq`.
    pub fn jvp(&self, theta: &[f64], sys: &[AnySystem], t0: &Totals, dth: &[f64], tol: f64) -> Vec<f64> {
        let n = theta.len();
        let parts = self.map(|i| {
            let mut t = Totals::new(n);
            each!(&sys[i], s => s.jvp(&self.mesh, self.nus[i].1, dth, tol, &mut t));
            t
        });
        let mut t = Totals::new(n);
        parts.iter().for_each(|p| t.add(p));
        self.conduction(theta, Some(dth), &mut t);
        self.d_rows(t0, &t)
    }
}

/// Coarse Jacobian, factorised, and the same with the slope of the net heating reversed where that rises with T
/// (with the sink that does it, units of H_0 per ln T), if it does anywhere.
pub struct Preconditioner {
    lu: Lu,
    turned: Option<(Lu, Vec<f64>)>,
}
/// Error of the balance above which such layers are pushed towards their stable branch.
const TURN: f64 = 5e-3;

/// ln(1 + x) for x = (absorption - emission)/emission and its derivative, continued by its tangent below
/// 1 + x = 0.1: far from equilibrium the weak-form absorption of a basis function can have the wrong sign.
fn ln_ratio(x: f64) -> (f64, f64) {
    const X0: f64 = -0.9;
    if x > X0 { (x.ln_1p(), 1.0 / (1.0 + x)) } else { (X0.ln_1p() + (x - X0) / (1.0 + X0), 1.0 / (1.0 + X0)) }
}

/// Right-preconditioned GMRES for J x = b. Returns (x, relative residual, iterations).
fn gmres(mut j: impl FnMut(&[f64]) -> Vec<f64>, pre: &Lu, b: &[f64], tol: f64, maxit: usize) -> (Vec<f64>, f64, usize) {
    let n = b.len();
    let dot = |a: &[f64], b: &[f64]| -> f64 { a.iter().zip(b).map(|(x, y)| x * y).sum() };
    let beta = dot(b, b).sqrt();
    if beta == 0.0 {
        return (vec![0.0; n], 0.0, 0);
    }
    let mut v = vec![b.iter().map(|x| x / beta).collect::<Vec<_>>()];
    let mut z: Vec<Vec<f64>> = vec![];
    let mut h: Vec<Vec<f64>> = vec![];
    let mut g = vec![beta];
    let mut rot: Vec<(f64, f64)> = vec![];
    for k in 0..maxit {
        z.push(pre.solve(&v[k]));
        let mut w = j(&z[k]);
        let mut hk = vec![];
        for _ in 0..2 {
            for (i, vi) in v.iter().enumerate() {
                let c = dot(vi, &w);
                w.iter_mut().zip(vi).for_each(|(w, v)| *w -= c * v);
                if hk.len() <= i { hk.push(c) } else { hk[i] += c }
            }
        }
        let nw = dot(&w, &w).sqrt();
        for (i, &(c, s)) in rot.iter().enumerate() {
            let (a, b) = (hk[i], hk[i + 1..].first().copied().unwrap_or(0.0));
            hk[i] = c * a + s * b;
            if i + 1 < hk.len() {
                hk[i + 1] = -s * a + c * b;
            }
        }
        let d = hk[k].hypot(nw);
        rot.push((hk[k] / d, nw / d));
        hk[k] = d;
        h.push(hk);
        let (c, s) = rot[k];
        let gk = g[k];
        g[k] = c * gk;
        g.push(-s * gk);
        if g[k + 1].abs() <= tol * beta || k + 1 == maxit || nw < 1e-300 {
            let mut y = vec![0.0; k + 1];
            for i in (0..=k).rev() {
                let mut t = g[i];
                for l in i + 1..=k {
                    t -= h[l][i] * y[l];
                }
                y[i] = t / h[i][i];
            }
            let mut x = vec![0.0; n];
            for (l, y) in y.iter().enumerate() {
                x.iter_mut().zip(&z[l]).for_each(|(x, z)| *x += y * z);
            }
            return (x, g[k + 1].abs() / beta, k + 1);
        }
        v.push(w.iter().map(|x| x / nw).collect());
    }
    unreachable!()
}

/// Converged model.
pub struct Atmosphere {
    pub spec: ModelSpec,
    pub mesh: Mesh,
    pub m: Vec<f64>,
    pub theta: Vec<f64>,
    pub temperature: Vec<f64>,
    pub density: Vec<f64>,
    pub report: Report,
    pub lines: AnyLines,
    pub conversion: Conversion,
}

impl<'a> Problem<'a> {
    pub fn new(medium: &'a dyn Medium, base: Option<&'a dyn LowerBoundary>, spec: &ModelSpec, cfg: &SolverConfig) -> Result<Self, AtmError> {
        assert_cpu();
        let bad = |s: String| Err(AtmError::Domain(s));
        if !(spec.teff > 1e4 && spec.teff < 1e8) {
            return bad(format!("T_eff = {} K outside (1e4, 1e8)", spec.teff));
        }
        if !(spec.gravity > 1e12 && spec.gravity < 1e16) {
            return bad(format!("gravity = {} cm/s^2 outside (1e12, 1e16)", spec.gravity));
        }
        if !(spec.theta_bn >= 0.0 && spec.theta_bn <= PI / 2.0 + 1e-12) {
            return bad(format!("theta_Bn = {} outside [0, pi/2]", spec.theta_bn));
        }
        let m_bot = match (spec.column, base) {
            (Extent::SemiInfinite, None) => cfg.m_bot,
            (Extent::Finite(y), Some(_)) => {
                if !(y > 10.0 * cfg.m_top && y <= 1e6) {
                    return bad(format!("column {y} g/cm^2 outside (10 m_top, 1e6)"));
                }
                y
            }
            _ => return bad("a finite column needs a LowerBoundary and a semi-infinite one must not have it".into()),
        };
        let ne = if m_bot == cfg.m_bot {
            cfg.elements
        } else {
            ((cfg.elements as f64 * (m_bot / cfg.m_top).ln() / (cfg.m_bot / cfg.m_top).ln()).ceil() as usize).max(4)
        };
        let kt = KB * spec.teff / KEV;
        // the deep layers are several times hotter than T_eff
        let tr = (1.0 + m_bot).powf(0.27).clamp(1.5, 14.0);
        // Compton scattering is treated as coherent; above 100 keV (0.2 m_e c^2) that has no meaning
        let nus = frequency_grid(3e-3 * kt, (32.0 * kt * tr).min(100.0), medium.field(), cfg.nu_order, cfg.nu_panels, (cfg.dense.0 * kt, cfg.dense.1 * kt));
        Ok(Problem {
            medium,
            base,
            spec: *spec,
            mesh: Mesh::uniform(cfg.m_top, m_bot, ne),
            nus,
            lines: AnyLines::new(medium.field() > 0.0, spec.theta_bn, cfg.rings, cfg.azimuths, cfg.double_gauss),
            conversion: cfg.conversion,
            parallel: cfg.parallel,
        })
    }

    /// Grey start: T^4 = 3/4 T_eff^4 (tau_R + 2/3) with the two-mode Rosseland mean of the medium itself.
    pub fn grey_start(&self) -> Vec<f64> {
        let xs = self.mesh.nodes();
        let vac = self.medium.vacuum();
        let mag = self.medium.field() > 0.0;
        let (cs, ws) = gauss_legendre(3, 0.0, 1.0);
        let rosseland = |x: f64, lnt: f64| -> f64 {
            let t = lnt.exp();
            let rho = self.medium.density(self.spec.gravity * x.exp(), t);
            let (mut a, mut b) = (0.0, 0.0);
            for &(nu, w) in &self.nus {
                let r = self.medium.response(nu, rho, t);
                let ms = crate::medium::ModeState::new(&r, &vac, mag);
                let d = planck(nu, t).1 * w;
                for (c, wc) in cs.iter().zip(&ws) {
                    for e2 in ms.squares(*c, 0.0) {
                        let k: f64 = (0..3).map(|i| e2[i] * (r.abs[i] + r.scat[i])).sum();
                        a += d * wc * 0.5 / k;
                    }
                    b += d * wc;
                }
            }
            b / a
        };
        let te = self.spec.teff.ln();
        let mut th = vec![0.0; xs.len()];
        let mut t4: f64 = 0.5;
        let mut k_prev = rosseland(xs[0], te + 0.25 * t4.ln());
        th[0] = te + 0.25 * t4.ln();
        for i in 1..xs.len() {
            let (m0, m1) = (xs[i - 1].exp(), xs[i].exp());
            let mut k = k_prev;
            for _ in 0..2 {
                let t = t4 + 0.75 * 0.5 * (k_prev + k) * (m1 - m0);
                k = rosseland(xs[i], te + 0.25 * t.ln());
            }
            t4 += 0.75 * 0.5 * (k_prev + k) * (m1 - m0);
            k_prev = k;
            th[i] = te + 0.25 * t4.ln();
        }
        th
    }

    /// First profile. Magnetised models: the grey one, with layers above 1 g/cm^2 no hotter than T_eff f m^0.2. The
    /// solutions follow such a law from T_eff/20 at the top to T_eff at 0.1 g/cm^2; from the grey start, 0.8 T_eff at the
    /// top, Newton's method needs half a dozen steps of limited length to get there. Of several factors f the one
    /// closest to balance is taken.
    fn cold_start(&self) -> Vec<f64> {
        let grey = self.grey_start();
        if self.medium.field() == 0.0 {
            return grey;
        }
        let (xs, te) = (self.mesh.nodes(), self.spec.teff.ln());
        let mut best = (f64::INFINITY, vec![]);
        for f in [1.0, 1.5, 2.25, f64::INFINITY] {
            let th: Vec<f64> = grey.iter().zip(&xs).map(|(t, x)| if *x < 0.0 { t.min(te + f.ln() + 0.2 * x) } else { *t }).collect();
            let eq = self.balance(&th, &self.systems(&th, None, 1e-3, true)).eq;
            let norm = eq.iter().map(|e| e * e).sum::<f64>();
            assert!(norm.is_finite(), "cold start: balance {eq:?}");
            if norm < best.0 {
                best = (norm, th);
            }
        }
        best.1
    }

    /// Explicit approximate Jacobian of the balanced equations (preconditioner, on a coarse problem).
    pub fn jacobian(&self, theta: &[f64], sys: &[AnySystem], t0: &Totals, sweeps: usize) -> Vec<f64> {
        self.jacobian_and_slope(theta, sys, t0, sweeps).0
    }
    /// The same, and per node the slope of its net heating, in units of H_0, for a bump of ln T centred there and one
    /// e-fold of m wide.
    fn jacobian_and_slope(&self, theta: &[f64], sys: &[AnySystem], t0: &Totals, sweeps: usize) -> (Vec<f64>, Vec<f64>) {
        let n = theta.len();
        let new = || [vec![0.0; n * n], vec![0.0; n * n], vec![0.0; n * n]];
        let one = |mut a: [Vec<f64>; 3], i: usize| {
            let [c, r, e] = &mut a;
            each!(&sys[i], s => s.jacobian(&self.mesh, self.nus[i].1, n, sweeps, c, r, e));
            a
        };
        let add = |mut a: [Vec<f64>; 3], b: [Vec<f64>; 3]| {
            for (a, b) in a.iter_mut().zip(&b) {
                a.iter_mut().zip(b).for_each(|(a, b)| *a += b);
            }
            a
        };
        let [mut jc, mut jr, je] = if self.parallel {
            (0..self.nus.len()).into_par_iter().fold(new, one).reduce(new, add)
        } else {
            (0..self.nus.len()).fold(new(), one)
        };
        // conduction: local, one element at a time
        for k in 0..n {
            let mut d = vec![0.0; n];
            d[k] = 1.0;
            let mut t = Totals::new(n);
            self.conduction(theta, Some(&d), &mut t);
            for i in 0..n - 1 {
                jc[k * n + i] += t.c[i];
                jr[k * n + i] += t.rd[i];
            }
        }
        let h0 = self.h0();
        let mut a = vec![0.0; n * n];
        for k in 0..n {
            a[k] = jc[k * n + n - 1] / h0;
            for i in 0..n - 1 {
                let (r, e) = (jr[k * n + i], je[k * n + i]);
                a[(i + 1) * n + k] = if t0.em[i].abs() < h0 { (r + e) / (t0.rd[i] + t0.em[i]) - e / t0.em[i] } else { jc[k * n + i] / h0 };
            }
        }
        let x = self.mesh.nodes();
        let slope = (0..n).map(|i| if i + 1 == n { 0.0 } else { (0..n).map(|k| jr[k * n + i] * (-(x[k] - x[i]).powi(2)).exp()).sum::<f64>() / h0 }).collect();
        (a, slope)
    }

    /// Variation of the rows by a sink `sink[k] * d[k]` (units of H_0) of the net heating of node k.
    fn sink_rows(&self, t0: &Totals, sink: &[f64], d: &[f64]) -> Vec<f64> {
        let n = d.len();
        let (h0, mut sum) = (self.h0(), 0.0);
        let mut eq = vec![0.0; n];
        for k in 0..n - 1 {
            sum += sink[k] * d[k];
            eq[k + 1] = if t0.em[k].abs() < h0 { h0 * sink[k] * d[k] / (t0.rd[k] + t0.em[k]) } else { sum };
        }
        eq
    }

    /// Newton-Krylov iteration on `theta`; `coarse` supplies the preconditioner `pre`, which may come from an
    /// earlier iteration on a similar profile. Returns the last error; `theta` holds the best iterate.
    pub fn newton(&self, theta: &mut Vec<f64>, coarse: &Problem, pre: &mut Option<Preconditioner>, tol: f64, max: usize, rep: &mut Report) -> Result<(), AtmError> {
        let trace = std::env::var_os("NS_ATM_TRACE").is_some();
        let mut clock = std::time::Instant::now();
        let mut lap = |what: &str| {
            if trace {
                eprintln!("    {what}: {:.1} ms", clock.elapsed().as_secs_f64() * 1e3);
            }
            clock = std::time::Instant::now();
        };
        let mut sys = self.systems(theta, None, 1e-9, true);
        lap("first systems");
        let mut bal = self.balance(theta, &sys);
        let n = theta.len();
        let mut stuck = 0;
        let mut stale = false;
        let mut nearest = (f64::INFINITY, [0.0; 2], vec![]);
        for _it in 0..max {
            let err = bal.flux_error.max(bal.equilibrium_error);
            if err < nearest.0 {
                nearest = (err, [bal.flux_error, bal.equilibrium_error], theta.clone());
            }
            if err <= tol {
                rep.history.push((bal.flux_error, bal.equilibrium_error, 0.0));
                rep.flux_error = bal.flux_error;
                rep.equilibrium_error = bal.equilibrium_error;
                return Ok(());
            }
            let b: Vec<f64> = bal.eq.iter().map(|e| -e).collect();
            let fresh = pre.is_none() || stale;
            if fresh {
                let cs = coarse.systems(theta, None, 1e-3, true);
                lap("coarse systems");
                let t = coarse.balance(theta, &cs).totals;
                let (a, slope) = coarse.jacobian_and_slope(theta, &cs, &t, 0);
                // Where the net heating rises with T, Newton's step points away from the solution: a layer on the
                // cold side of its equilibrium, with little heating left, would be cooled further. A sink that
                // reverses the slope and keeps its size turns the step round.
                let turned = slope.iter().any(|s| *s > 0.0).then(|| {
                    let sink: Vec<f64> = slope.iter().map(|s| if *s > 0.0 { -2.0 * s } else { 0.0 }).collect();
                    let (mut a, mut d) = (a.clone(), vec![0.0; n]);
                    for k in 0..n {
                        d[k] = 1.0;
                        for (i, e) in coarse.sink_rows(&t, &sink, &d).into_iter().enumerate() {
                            a[i * n + k] += e;
                        }
                        d[k] = 0.0;
                    }
                    (Lu::new(a, n), sink)
                });
                lap("coarse jacobian");
                if let (true, Some((_, sink))) = (trace, &turned) {
                    eprintln!("    heating rises with T at nodes {:?}", sink.iter().enumerate().filter(|s| *s.1 != 0.0).map(|(k, s)| format!("{k}: {:.1e}", -0.5 * s)).collect::<Vec<_>>());
                }
                *pre = Some(Preconditioner { lu: Lu::new(a, n), turned });
            }
            // Close to the solution the plain step converges, also where a layer whose heating rises with T is held
            // in place by the light of its surroundings; the sink would drive the profile away from it.
            let pre = pre.as_ref().unwrap();
            let (lu, sink) = match &pre.turned {
                Some((lu, sink)) if err > TURN => (lu, Some(sink)),
                _ => (&pre.lu, None),
            };
            // forcing term: quadratic convergence needs a linear residual ~ err, the last step no more than tol
            let eta = (0.1 * err).max(0.05 * tol / err).clamp(1e-9, 1e-2);
            let (mut d, _lr, its) = gmres(
                |v| {
                    let mut e = self.jvp(theta, &sys, &bal.totals, v, (0.1 * eta).max(1e-11));
                    if let Some(sink) = sink {
                        e.iter_mut().zip(self.sink_rows(&bal.totals, sink, v)).for_each(|(e, s)| *e += s);
                    }
                    e
                },
                lu,
                &b,
                eta,
                40,
            );
            lap("gmres");
            let step = d.iter().fold(0.0, |a: f64, b| a.max(b.abs()));
            assert!(step.is_finite(), "Newton step not finite; history {:?}", rep.history);
            rep.history.push((bal.flux_error, bal.equilibrium_error, step));
            if trace {
                let (k, _) = d.iter().enumerate().fold((0, 0.0), |a, (i, v)| if v.abs() > a.1 { (i, v.abs()) } else { a });
                eprintln!(
                    "newton {_it}: flux {:.2e} equilibrium {:.2e} step {step:.2e} at node {k} (T = {:.4e} K) gmres {its} its {_lr:.1e} T {:.3e}..{:.3e}",
                    bal.flux_error, bal.equilibrium_error, theta[k].exp(), theta[0].exp(), theta[theta.len() - 1].exp()
                );
            }
            // trust region in ln T
            let lim: f64 = 0.5;
            // a long step from a state close to balance: look at the slopes before taking it
            if step > lim && err < 1e-2 && !fresh {
                rep.history.pop();
                stale = true;
                continue;
            }
            stale = its > 8 && err > 1e-3 || sink.is_some();
            if step > lim {
                d.iter_mut().for_each(|d| *d = d.clamp(-lim, lim));
            }
            // Backtracking on the norm of the balance rows, their form frozen at the present state. Close to the
            // solution the full step is taken as it is.
            let norm = |t: &Totals| self.rows(t, &bal.totals.em).iter().map(|e| e * e).sum::<f64>().sqrt();
            let old = norm(&bal.totals);
            let mut best: Option<(f64, Vec<f64>, Vec<AnySystem>)> = None;
            for cut in 0..6 {
                let th: Vec<f64> = theta.iter().zip(&d).map(|(t, d)| t + d).collect();
                let warm = best.as_ref().map_or(&sys, |b| &b.2);
                let s = self.systems(&th, Some(warm), (1e-3 * err * err).clamp(1e-13, 1e-5), true);
                let new = norm(&self.totals(&th, &s));
                if trace && cut > 0 {
                    eprintln!("    step cut {cut}: norm {old:.3e} -> {new:.3e}");
                }
                if best.as_ref().is_none_or(|b| new < b.0) {
                    best = Some((new, th, s));
                }
                if best.as_ref().unwrap().0 < (1.0 - 1e-3) * old || err < 1e-3 {
                    break;
                }
                d.iter_mut().for_each(|d| *d *= 0.35);
            }
            let (new, th, s) = best.unwrap();
            *theta = th;
            sys = s;
            // twice in a row no useful descent: this discrete system has no solution nearby
            stuck = if err >= 1e-3 && new > 0.97 * old { stuck + 1 } else { 0 };
            if stuck == 2 {
                bal = self.balance(theta, &sys);
                break;
            }
            lap("systems");
            if trace {
                let st: Vec<(usize, usize)> = sys.iter().map(|s| each!(s, s => (s.iterations, s.n.nq))).collect();
                eprintln!("    formal solutions {} (max {}), mean nodes {}", st.iter().map(|s| s.0).sum::<usize>(), st.iter().map(|s| s.0).max().unwrap(), st.iter().map(|s| s.1).sum::<usize>() / st.len());
            }
            bal = self.balance(theta, &sys);
            lap("balance");
        }
        rep.history.push((bal.flux_error, bal.equilibrium_error, 0.0));
        if nearest.0 > bal.flux_error.max(bal.equilibrium_error) {
            nearest = (0.0, [bal.flux_error, bal.equilibrium_error], theta.clone());
        }
        [rep.flux_error, rep.equilibrium_error] = nearest.1;
        *theta = nearest.2;
        Err(AtmError::NotConverged { report: Box::new(rep.clone()) })
    }
}

/// Solve one model from a cold start.
pub fn solve(medium: &dyn Medium, base: Option<&dyn LowerBoundary>, spec: &ModelSpec, cfg: &SolverConfig) -> Result<Atmosphere, AtmError> {
    solve_from(medium, base, spec, cfg, None)
}

/// Solve one model, optionally from a given ln T profile on the same mesh.
pub fn solve_from(medium: &dyn Medium, base: Option<&dyn LowerBoundary>, spec: &ModelSpec, cfg: &SolverConfig, start: Option<&[f64]>) -> Result<Atmosphere, AtmError> {
    let t0 = std::time::Instant::now();
    let mut rep = Report::default();
    let mut cfg = cfg.clone();
    // Frequencies that sample the vacuum resonance too sparsely put its heat on single nodes. The balance can
    // then have no solution at all; the remedy is a denser grid and a fresh start (the last iterate is rough).
    const REFINE: usize = 5;
    let coarse = |cfg: &SolverConfig| {
        let c = SolverConfig { rings: 4, azimuths: 4, nu_order: cfg.coarse_nu.0, nu_panels: cfg.coarse_nu.1, double_gauss: true, ..cfg.clone() };
        Problem::new(medium, base, spec, &c)
    };
    let mut start = start.map(|t| t.to_vec());
    let (theta, p) = loop {
        let last = rep.refinements == REFINE;
        let c = coarse(&cfg)?;
        let mut pre = None;
        let mut th = match start.take() {
            Some(t) => t,
            // nested iteration: the long way of the surface temperature is travelled on the coarse problem
            None => {
                let mut th = c.cold_start();
                let mut r = Report::default();
                let done = c.newton(&mut th, &c, &mut pre, 2e-3, cfg.max_newton, &mut r);
                rep.coarse_history = r.history;
                match done {
                    Err(e) if last => return Err(e),
                    Err(_) => {
                        cfg.coarse_nu.1 *= 2.0;
                        rep.refinements += 1;
                        continue;
                    }
                    Ok(()) => th,
                }
            }
        };
        let p = Problem::new(medium, base, spec, &cfg)?;
        rep.history.clear();
        match p.newton(&mut th, &c, &mut pre, cfg.tol, cfg.max_newton, &mut rep) {
            Ok(()) => break (th, p),
            Err(_) if rep.refinements > 0 && rep.flux_error.max(rep.equilibrium_error) <= cfg.accept => break (th, p),
            Err(e) if last => return Err(e),
            Err(_) => {
                // a profile close to balance is a better start than none
                start = (rep.flux_error.max(rep.equilibrium_error) < 2e-2).then_some(th);
                cfg.nu_panels *= 2.0;
                cfg.coarse_nu.1 *= 2.0;
                rep.refinements += 1;
            }
        }
    };
    rep.label = medium.label();
    rep.frequencies = p.nus.len();
    rep.lines = p.lines.count();
    if let Some(b) = base {
        rep.label += &format!("; base: {}", b.label());
    }
    rep.seconds = t0.elapsed().as_secs_f64();
    let xs = p.mesh.nodes();
    let m: Vec<f64> = xs.iter().map(|x| x.exp()).collect();
    let temperature: Vec<f64> = theta.iter().map(|t| t.exp()).collect();
    let density = m.iter().zip(&temperature).map(|(m, t)| medium.density(spec.gravity * m, *t)).collect();
    Ok(Atmosphere { spec: *spec, mesh: p.mesh, m, theta, temperature, density, report: rep, lines: p.lines, conversion: cfg.conversion })
}

impl Atmosphere {
    /// Emergent flux F_nu of both modes, erg s^-1 cm^-2 Hz^-1, integrated over angle with the model's own lines.
    pub fn flux(&self, medium: &dyn Medium, base: Option<&dyn LowerBoundary>, nu: f64) -> f64 {
        let col = Column::new(medium, self.spec.gravity, &self.mesh, &self.theta);
        let o = MeshOptions { conversion: self.conversion, wien_step: 2.0, derivatives: false, ..MeshOptions::default() };
        let mut s = self.lines.system(&col, nu, base, self.spec.theta_bn, o);
        let mut t = Totals::new(self.m.len());
        each!(&mut s, s => {
            s.solve(1e-9);
            s.accumulate(1.0, &mut t)
        });
        4.0 * PI * t.h_top
    }
    /// The transfer solution at one frequency, converged at every depth.
    fn system<'c>(&'c self, medium: &'c dyn Medium, base: Option<&dyn LowerBoundary>, nu: f64) -> Result<(AnySystem, Column<'c>), AtmError> {
        if !(nu.is_finite() && nu > 0.0) {
            return Err(AtmError::Domain(format!("nu = {nu} Hz")));
        }
        let col = Column::new(medium, self.spec.gravity, &self.mesh, &self.theta);
        let o = MeshOptions { conversion: self.conversion, wien_step: 2.0, derivatives: false, ..MeshOptions::default() };
        let mut s = self.lines.system(&col, nu, base, self.spec.theta_bn, o);
        s.solve(1e-9);
        Ok((s, col))
    }
    /// Emergent [X, O] intensities at one frequency along rays (mu, phi): exact formal solution.
    pub fn emergent(&self, medium: &dyn Medium, base: Option<&dyn LowerBoundary>, nu: f64, dirs: &[(f64, f64)]) -> Result<Vec<[f64; 2]>, AtmError> {
        let (s, col) = self.system(medium, base, nu)?;
        Ok(s.emergent(&col, dirs, self.spec.theta_bn, base))
    }
    /// Azimuthal parts of the emergent field at one frequency, see `parts`.
    pub fn parts(&self, medium: &dyn Medium, base: Option<&dyn LowerBoundary>, nu: f64, cs: &[f64], mus: &[f64]) -> Result<crate::parts::Parts, AtmError> {
        let (s, col) = self.system(medium, base, nu)?;
        Ok(s.parts(&col, cs, mus))
    }
}
