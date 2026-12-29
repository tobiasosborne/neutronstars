//! Even-parity (second-order) transport of both normal modes at one frequency.
//!
//! With u = (I(k)+I(-k))/2, h = (I(k)-I(-k))/2, x = ln m (m column mass):
//!   mu du/dtau = h,  mu dh/dtau = u - S,  dtau = chi dm
//! (rt.two-mode-transfer-spw09, rt.feautrier-second-order-mcphac). The weak form
//!   int [mu^2/(chi m) u' v' + chi m u v] dx + mu u v|top - mu h v|bottom = int m (chi S) v dx
//! is discretised with order-P Lobatto elements. Opacities and the magnetised scattering source
//! are even under k -> -k for ANY field inclination, so no first-order pair is needed.
//!
//! Partial mode conversion (rt.pjump-val) couples the two modes and the two faces of the
//! resonance: with i = upward intensity below, j = downward intensity above,
//!   I_up(above) = M i,  I_down(below) = M j,  M = [[P, 1-P], [1-P, P]]  (rt.resonance-interface).
//! Each half column is eliminated towards the resonance, which leaves one scalar per mode and
//! face; the interface is then a 2x2 solve that is regular for every P in [0, 1].
use crate::consts::*;
use crate::diffuse::Diffusion;
use crate::linalg::Lu;
use crate::lines::{Chunk, LineSet};
use crate::medium::{Medium, ModeState, Response, Vacuum};
use crate::quad::{Basis, NP, P};
use crate::simd::{Num, L, V};
use std::f64::consts::PI;
use std::sync::OnceLock;

/// Global depth mesh: element vertices in x = ln m.
#[derive(Clone, Debug)]
pub struct Mesh {
    pub v: Vec<f64>,
}
impl Mesh {
    pub fn uniform(m_top: f64, m_bot: f64, ne: usize) -> Mesh {
        assert!(m_top > 0.0 && m_bot > m_top && ne >= 2, "Mesh::uniform({m_top}, {m_bot}, {ne})");
        let (a, b) = (m_top.ln(), m_bot.ln());
        Mesh { v: (0..=ne).map(|i| a + (b - a) * i as f64 / ne as f64).collect() }
    }
    pub fn n_elem(&self) -> usize {
        self.v.len() - 1
    }
    pub fn n_nodes(&self) -> usize {
        self.n_elem() * P + 1
    }
    pub fn nodes(&self) -> Vec<f64> {
        let b = Basis::get();
        let mut x = vec![];
        for e in 0..self.n_elem() {
            for i in 0..P {
                x.push(self.v[e] + 0.5 * (self.v[e + 1] - self.v[e]) * (b.x[i] + 1.0));
            }
        }
        x.push(self.v[self.n_elem()]);
        x
    }
    pub fn locate(&self, x: f64) -> (usize, f64) {
        let n = self.n_elem();
        assert!(x >= self.v[0] - 1e-12 && x <= self.v[n] + 1e-12, "Mesh::locate: x = {x} outside [{}, {}]", self.v[0], self.v[n]);
        let e = self.v.partition_point(|&v| v <= x).clamp(1, n) - 1;
        (e, 2.0 * (x - self.v[e]) / (self.v[e + 1] - self.v[e]) - 1.0)
    }
    pub fn interp(&self, f: &[f64], x: f64) -> f64 {
        let (e, xi) = self.locate(x);
        let p = Basis::get().eval(xi);
        (0..NP).map(|i| p[i] * f[e * P + i]).sum()
    }
    pub fn interp_dx(&self, f: &[f64], x: f64) -> f64 {
        let (e, xi) = self.locate(x);
        let p = Basis::get().deriv(xi);
        (0..NP).map(|i| p[i] * f[e * P + i]).sum::<f64>() * 2.0 / (self.v[e + 1] - self.v[e])
    }
}

/// One element of the frequency-dependent mesh, contained in global element `g`.
#[derive(Clone, Debug)]
pub struct Elem {
    pub i0: usize,
    pub h: f64,
    pub g: usize,
    /// global basis functions and their x-derivatives at the local nodes, [node][k]
    pub phi: [[f64; NP]; NP],
    pub dphi: [[f64; NP]; NP],
    /// V_k = sum_{i <= k} Phi_i, k < P, and derivatives
    pub vphi: [[f64; P]; NP],
    pub dv: [[f64; P]; NP],
    pub d2v: [[f64; P]; NP],
    /// displacement of the upper and lower end per displacement of the resonance (1 or 0)
    pub mv: [f64; 2],
}

/// Plasma column: everything the opacities depend on.
pub struct Column<'a> {
    pub medium: &'a dyn Medium,
    pub vac: Vacuum,
    pub magnetised: bool,
    pub gravity: f64,
    pub mesh: &'a Mesh,
    pub theta: &'a [f64],
}
impl<'a> Column<'a> {
    pub fn new(medium: &'a dyn Medium, gravity: f64, mesh: &'a Mesh, theta: &'a [f64]) -> Self {
        assert_eq!(theta.len(), mesh.n_nodes(), "temperature profile length");
        Column { medium, vac: medium.vacuum(), magnetised: medium.field() > 0.0, gravity, mesh, theta }
    }
    fn resp(&self, nu: f64, x: f64, lnt: f64) -> Response {
        let t = lnt.exp();
        let r = self.medium.response(nu, self.medium.density(self.gravity * x.exp(), t), t);
        debug_assert!(r.abs.iter().all(|a| *a >= 0.0 && a.is_finite()), "response {r:?} at nu={nu:e} x={x} T={t:e}");
        r
    }
    fn mode_state(&self, nu: f64, x: f64) -> ModeState {
        ModeState::new(&self.resp(nu, x, self.mesh.interp(self.theta, x)), &self.vac, self.magnetised)
    }
}

/// How the vacuum resonance is treated.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Conversion {
    /// Landau-Zener probability from the local wave operator (rt.pjump-val)
    Partial,
    /// P_jump = 1 everywhere ("no conversion")
    None,
    /// P_jump = 0 everywhere ("complete conversion")
    Complete,
}

#[derive(Clone, Copy, Debug)]
pub struct MeshOptions {
    pub conversion: Conversion,
    /// split elements so that h nu / kT changes by less than this per element (0 = never) where the emission of the
    /// element is not smaller than e^-wien_range times what leaves the visible layers; so that the light of deeper
    /// layers decays by less than this exponent elsewhere
    pub wien_step: f64,
    pub wien_range: f64,
    pub derivatives: bool,
}
impl Default for MeshOptions {
    fn default() -> Self {
        MeshOptions { conversion: Conversion::Partial, wien_step: 0.0, wien_range: 25.0, derivatives: true }
    }
}

/// Streaming floor: mu du/dx = (chi m + FLOOR) h, so that the conductance 1/(chi m) of an empty layer stays
/// finite. It acts as an even (k <-> -k) scattering depth FLOOR per e-fold of column: a relative error of
/// ~ 25 FLOOR / mu in the intensity.
pub const FLOOR: f64 = 1e-12;
/// Up to this optical depth the flux of a line is summed from the top of the layer (no cancellation there);
/// below, it is the gradient mu^2 u'/(chi m).
const TAU_MARCH: f64 = 3.0;

const NL: usize = NP * (NP - 1) / 2;
type ElemFac = [V; P + NL];
#[inline(always)]
const fn li(i: usize, k: usize) -> usize {
    // strictly lower entry (i, k), i > k
    P + i * (i - 1) / 2 + k
}

fn dd() -> &'static [[[f64; NP]; NP]; NP] {
    static D: OnceLock<[[[f64; NP]; NP]; NP]> = OnceLock::new();
    D.get_or_init(|| {
        let b = Basis::get();
        let mut t = [[[0.0; NP]; NP]; NP];
        for q in 0..NP {
            for i in 0..NP {
                for j in 0..NP {
                    t[i][j][q] = b.d[q][i] * b.d[q][j] * b.w[q];
                }
            }
        }
        t
    })
}

/// Opacities, mode vectors and factorised line operators of one direction set.
pub struct LineSys<S> {
    pub lines: LineSet<S>,
    /// index [(col*2+j)*nq + q]
    pub chi: Vec<S>,
    pub kap: Vec<S>,
    pub e: Vec<[S; 3]>,
    /// derivatives with respect to ln T at fixed depth
    pub dchi: Vec<S>,
    pub dkap: Vec<S>,
    pub de: Vec<[S; 3]>,
    /// the same along the motion of the resonance (empty without one)
    mchi: Vec<S>,
    mkap: Vec<S>,
    me: Vec<[S; 3]>,
    fac: Vec<ElemFac>,
    /// Schur complements [chunk][r_X, r_O, d_X, d_O] (r unused without interface)
    term: Vec<[V; 4]>,
    /// jump probability per chunk
    pub pj: Vec<V>,
}

/// Node data shared by all lines at one frequency.
pub struct Nodes {
    pub nu: f64,
    pub elems: Vec<Elem>,
    /// number of elements above the resonance interface
    pub split: Option<usize>,
    pub nq: usize,
    pub x: Vec<f64>,
    pub m: Vec<f64>,
    /// assembled quadrature weight times m
    pub mass: Vec<f64>,
    /// B/2, (dB/dlnT)/2, (d2B/dlnT2)/2
    pub bh: Vec<f64>,
    pub db: Vec<f64>,
    pub d2b: Vec<f64>,
    /// scattering couplings [q][comp], cross terms already doubled
    pub sc: Vec<[f64; 6]>,
    side: Vec<f64>,
    /// correction to the computed detuning at the two interface nodes, 0 elsewhere
    a0: Vec<f64>,
    /// dlnT/dx and displacement per displacement of the resonance; slope dlnT/dx of constant detuning
    slope: Vec<f64>,
    w: Vec<f64>,
    inv_d: f64,
    /// beta = b0 sin^2/cos : d b0/dx at the resonance and the wave data needed by P_jump
    res: Option<Resonance>,
    /// resonance above the top of the mesh: conversion acts on the emergent rays
    pub res_above: Option<Resonance>,
    pub opts: MeshOptions,
}

#[derive(Clone, Copy, Debug)]
pub struct Resonance {
    pub x: f64,
    pub dbeta_dx: f64,
    /// (omega/c) |g| eta'/(a eps_zz) m/rho, factor of |cos|/(|mu| dbeta/dx) in gamma_res
    pub k: f64,
    pub r1: f64,
    /// response to a change of ln T by a + b (x - x_res): dx/da, d ln(k/|dbeta/dx|)/d(a, b), d r1/d(a, b)
    pub dx: f64,
    pub dlnk: [f64; 2],
    pub dr1: [f64; 2],
}

impl Resonance {
    /// P_jump = exp(-pi gamma/2), gamma = |dk/(2 theta_m')| = (omega/c)(n_+ - n_-)/|dbeta/ds|
    /// (truth/analysis/vacuum_resonance.md sect. 4.1-4.2; rt.pjump-val).
    #[inline(always)]
    fn pjump(&self, c: f64, mu: f64, conv: Conversion) -> f64 {
        (-0.5 * PI * self.gamma_mu(c, conv) / mu).exp()
    }
    /// mu gamma_res of a ray at |cos theta_kB| = c
    #[inline(always)]
    pub(crate) fn gamma_mu(&self, c: f64, conv: Conversion) -> f64 {
        match conv {
            Conversion::None => 0.0,
            Conversion::Complete => f64::INFINITY,
            Conversion::Partial => {
                let s2 = 1.0 - c * c;
                let r = 1.0 + self.r1 * s2;
                let gamma = self.k * c / r.sqrt() / (self.dbeta_dx * s2 / c).abs();
                debug_assert!(gamma >= 0.0, "mu gamma_res = {gamma} from {self:?} at c = {c}");
                gamma
            }
        }
    }
    /// dP_jump for a change of ln T by d[0] + d[1] (x - x_res)
    #[inline(always)]
    fn dpjump(&self, c: f64, pj: f64, conv: Conversion, d: [f64; 2]) -> f64 {
        if conv != Conversion::Partial || pj <= 0.0 {
            return 0.0;
        }
        let s2 = 1.0 - c * c;
        let dr1 = self.dr1[0] * d[0] + self.dr1[1] * d[1];
        let dln = self.dlnk[0] * d[0] + self.dlnk[1] * d[1] - 0.5 * s2 * dr1 / (1.0 + self.r1 * s2);
        pj * pj.ln() * dln
    }
    /// Landau-Zener mixing of the (X, O) intensities of a ray that crosses the resonance.
    pub fn mix(&self, c: f64, mu: f64, conv: Conversion, i: [f64; 2]) -> [f64; 2] {
        let p = self.pjump(c, mu, conv);
        [p * i[0] + (1.0 - p) * i[1], (1.0 - p) * i[0] + p * i[1]]
    }

    /// Root of the detuning a0 near [a, b] (a on the vacuum side) and the local wave data, for the
    /// temperature profile lnt(x).
    fn find(col: &Column, nu: f64, lnt: &dyn Fn(f64) -> f64, mut a: f64, mut b: f64, lim: (f64, f64)) -> Option<(f64, f64, f64, f64)> {
        let st = |x: f64| ModeState::new(&col.resp(nu, x, lnt(x)), &col.vac, true);
        let (mut fa, mut fb) = (st(a).a0, st(b).a0);
        assert!(fa > 0.0 && fb <= 0.0, "Resonance::find: a0 = {fa:e}, {fb:e} at x = {a}, {b}, nu = {nu:e}");
        // bracketed secant (Illinois)
        for _ in 0..80 {
            let c = (a * fb - b * fa) / (fb - fa);
            let c = if c > a && c < b { c } else { 0.5 * (a + b) };
            let fc = st(c).a0;
            if fc > 0.0 {
                a = c;
                fa = fc;
                fb *= 0.5;
            } else {
                b = c;
                fb = fc;
                fa *= 0.5;
            }
            if b - a < 1e-13 * (1.0 + b.abs()) || fc == 0.0 {
                break;
            }
        }
        // the secant converges from one side; the tight end is the root
        let xv = if fa.abs() < fb.abs() { a } else { b };
        let (dbeta, k, r1, r) = Self::wave(col, nu, lnt, xv, lim);
        // Inside the core of the cyclotron line the plasma polarisability is of order one and the
        // detuning also changes sign where eps' does. Both modes are thermalised there and the
        // Landau-Zener picture (|n_+ - n_-| << 1) does not apply, so no interface is placed.
        (r.eps_m1.abs() < 0.1 && r.g.abs() < 0.1 && k >= 0.0).then_some((xv, dbeta, k, r1))
    }

    /// (d b0/dx, k, r1) and the response at x.
    fn wave(col: &Column, nu: f64, lnt: &dyn Fn(f64) -> f64, x: f64, lim: (f64, f64)) -> (f64, f64, f64, Response) {
        let b0 = |x: f64| {
            let s = ModeState::new(&col.resp(nu, x, lnt(x)), &col.vac, true);
            s.a0 / s.b0
        };
        let d = 1e-4;
        let (xa, xb) = ((x - d).max(lim.0), (x + d).min(lim.1));
        let dbeta = (b0(xb) - b0(xa)) / (xb - xa);
        let r = col.resp(nu, x, lnt(x));
        let ms = ModeState::new(&r, &col.vac, true);
        let (m, t) = (x.exp(), lnt(x).exp());
        let rho = col.medium.density(col.gravity * m, t);
        (dbeta, 2.0 * PI * nu / C * r.g.abs() * ms.e2 / ((1.0 + col.vac.a_hat) * ms.e1) * m / rho, ms.r1, r)
    }

    fn new(col: &Column, nu: f64, lnt: &dyn Fn(f64) -> f64, a: f64, b: f64, lim: (f64, f64), derivatives: bool) -> Option<Resonance> {
        let (x, dbeta_dx, k, r1) = Self::find(col, nu, lnt, a, b, lim)?;
        let mut r = Resonance { x, dbeta_dx, k, r1, dx: 0.0, dlnk: [0.0; 2], dr1: [0.0; 2] };
        if derivatives {
            let h = 1e-5;
            let t = lnt(x);
            let a0 = |x: f64, t: f64| ModeState::new(&col.resp(nu, x, t), &col.vac, true).a0;
            // a0(x + dx, ln T(x + dx) + 1) = 0 to first order
            r.dx = -(a0(x, t + h) - a0(x, t - h)) / (a0(x + h, lnt(x + h)) - a0(x - h, lnt(x - h)));
            let h = 1e-4;
            for i in 0..2 {
                let at = |s: f64| {
                    // displaced root of the perturbed profile; the slope perturbation leaves it in place
                    let (y, f): (f64, &dyn Fn(f64) -> f64) = if i == 0 { (x + r.dx * s, &|z| lnt(z) + s) } else { (x, &|z| lnt(z) + s * (z - x)) };
                    Self::wave(col, nu, f, y, (y - 1.0, y + 1.0))
                };
                let (p, m) = (at(h), at(-h));
                r.dlnk[i] = (p.1 / p.0 * m.0 / m.1).abs().ln() / (2.0 * h);
                r.dr1[i] = (p.2 - m.2) / (2.0 * h);
            }
        }
        Some(r)
    }
}

const DT: f64 = 1e-6;

/// Responses at the nodes; at ln T + dt (fixed depth); and at (x + DT w, ln T + DT w / d) with w the node
/// motion, i.e. along the line of constant detuning. The nodes around the resonance move with it, so
/// opacity variations are smooth although the resonance may be 1e-7 wide in ln m.
pub(crate) struct Responses {
    r0: Vec<Response>,
    r1: Vec<Response>,
    r2: Vec<Response>,
    dt: f64,
}
/// Intensities at the two faces of the resonance: upward below, downward above, and h on either side.
#[derive(Clone, Copy, Default)]
pub(crate) struct Face {
    i: [V; 2],
    j: [V; 2],
    hr: [V; 2],
    hd: [V; 2],
}
impl Face {
    fn plus(&self, o: &Face) -> Face {
        let a = |x: [V; 2], y: [V; 2]| [x[0] + y[0], x[1] + y[1]];
        Face { i: a(self.i, o.i), j: a(self.j, o.j), hr: a(self.hr, o.hr), hd: a(self.hd, o.hd) }
    }
}
/// Solution of all lines: intensities, collision terms rho = mass chi (u - S) and interface values.
#[derive(Clone, Default)]
struct Field {
    u: Vec<V>,
    rho: Vec<V>,
    face: Vec<Face>,
}
/// Variation of everything a line system depends on, for one temperature perturbation.
struct Delta<S> {
    chi: Vec<S>,
    kap: Vec<S>,
    e: Vec<[S; 3]>,
}
/// Node variations shared by all lines.
struct NodeDelta {
    /// d ln T at the (moving) node
    t: Vec<f64>,
    /// part of it off the line of constant detuning
    z: Vec<f64>,
    /// node displacement
    x: Vec<f64>,
    /// mass_q variation, d ln h of each element
    mass: Vec<f64>,
    lnh: Vec<f64>,
    /// value and slope of the perturbation at the resonance
    res: [f64; 2],
}

impl Nodes {
    pub fn resonance(&self) -> Option<Resonance> {
        self.res
    }
    /// Responses at the nodes without derivatives.
    pub(crate) fn responses(&self, col: &Column) -> Responses {
        let r0 = self.x.iter().map(|&x| col.resp(self.nu, x, col.mesh.interp(col.theta, x))).collect();
        Responses { r0, r1: vec![], r2: vec![], dt: DT }
    }
    /// Add breaks at distances 0.4/4^k >= dmin on both sides of xv (itself a break), except where a break that
    /// must stay (flag) is closer than a third of that distance. The distances do not vary with temperature:
    /// the discrete system stays differentiable.
    fn graded(mut breaks: Vec<(f64, bool)>, xv: f64, dmin: f64) -> Vec<(f64, bool)> {
        let mut d = 0.4;
        while d >= dmin {
            breaks.push((xv - d, false));
            breaks.push((xv + d, false));
            d *= 0.25;
        }
        breaks.sort_by(|a, b| a.0.total_cmp(&b.0));
        let (x0, x1) = breaks.iter().filter(|b| b.1).fold((f64::INFINITY, f64::NEG_INFINITY), |s, b| (s.0.min(b.0), s.1.max(b.0)));
        let near = |b: f64| move |o: &&(f64, bool)| o.1 && (o.0 - xv).abs() > 0.0 && (o.0 - b).abs() < 0.35 * (b - xv).abs();
        let ok = |i: usize, b: &(f64, bool)| b.1 || (b.0 > x0 && b.0 < x1 && !breaks[..i].iter().rev().take(3).any(|o| near(b.0)(&o)) && !breaks[i + 1..].iter().take(3).any(|o| near(b.0)(&o)));
        breaks.iter().enumerate().filter(|(i, b)| ok(*i, b)).map(|(_, b)| *b).collect()
    }
    /// h nu / kT of the layer that dominates the emergent radiation, from the optical depth of the most
    /// transparent ray: smallest value of h nu / kT + tau - ln(min(tau, 1)) over the column; and that optical
    /// depth at the element boundaries.
    fn visible_wien(col: &Column, nu: f64) -> (f64, Vec<f64>) {
        let v = &col.mesh.v;
        let mut tau = 0.0;
        let mut taus = vec![];
        let mut best = f64::INFINITY;
        let mut last = 0.0;
        for (i, &x) in v.iter().enumerate() {
            let t = col.mesh.interp(col.theta, x).exp();
            let r = col.resp(nu, x, t.ln());
            let ms = ModeState::new(&r, &col.vac, col.magnetised);
            let mut k = f64::INFINITY;
            for c in [0.02, 0.5, 0.9999] {
                for e2 in ms.squares(c, 0.0) {
                    k = k.min((0..3).map(|a| e2[a] * (r.abs[a] + r.scat[a])).sum());
                }
            }
            let g = k * x.exp();
            tau += if i == 0 { g } else { 0.5 * (g + last) * (x - v[i - 1]) };
            last = g;
            taus.push(tau);
            best = best.min(H * nu / (KB * t) + tau - tau.clamp(1e-300, 1.0).ln());
        }
        (best, taus)
    }
    /// Build the frequency-dependent mesh: global elements, a double node at the vacuum resonance
    /// with geometric refinement of the opacity spike, optional Wien refinement.
    fn build(col: &Column, nu: f64, opts: MeshOptions) -> (Nodes, Responses) {
        let mesh = col.mesh;
        let (x0, x1) = (mesh.v[0], mesh.v[mesh.n_elem()]);
        let mut res = None;
        let mut res_above = None;
        let mut breaks: Vec<(f64, bool)> = mesh.v.iter().map(|&x| (x, true)).collect();
        if col.magnetised && col.vac.q + col.vac.m > 0.0 {
            // the detuning a0 changes sign once: vacuum dominated at the top, plasma dominated below
            let xs = mesh.nodes();
            let vals: Vec<f64> = xs.iter().step_by(P).map(|&x| col.mode_state(nu, x).a0).collect();
            // vacuum side has the sign of q + m
            if vals[0] < 0.0 {
                // the layer above the mesh is transparent; its temperature is that of the top node
                let t0 = col.theta[0];
                let mut a = x0;
                while a > x0 - 60.0 && ModeState::new(&col.resp(nu, a, t0), &col.vac, true).a0 <= 0.0 {
                    a -= 1.0;
                }
                assert!(a > x0 - 60.0, "no vacuum resonance above the mesh top at nu = {nu:e}");
                res_above = Resonance::new(col, nu, &|_| t0, a, a + 1.0, (a - 1.0, a + 2.0), false);
            } else if let Some(k) = vals.windows(2).position(|w| w[0] > 0.0 && w[1] <= 0.0) {
                let lnt = |x: f64| {
                    // continue the end elements linearly over the tiny brackets of the derivative
                    let y = x.clamp(x0, x1);
                    mesh.interp(col.theta, y) + if y == x { 0.0 } else { mesh.interp_dx(col.theta, y) * (x - y) }
                };
                res = Resonance::new(col, nu, &lnt, xs[k * P], xs[(k + 1) * P], (x0, x1), opts.derivatives);
                let xv = res.map_or(x0, |r| r.x);
                if res.is_some() && xv - x0 > 1e-6 && x1 - xv > 1e-6 {
                    breaks.push((xv, true));
                    // width of the spike for a line at c: |x - xv| ~ c/(|dbeta/dx| s^2); depth it can add ~ tau
                    let r = col.resp(nu, xv, lnt(xv));
                    let (tau, dbeta_dx) = ((r.abs[2] + r.scat[2]) * xv.exp(), res.unwrap().dbeta_dx);
                    let dmin = (0.02 / dbeta_dx.abs()).max((1e-6 / tau).min(1e-3));
                    breaks = Self::graded(breaks, xv, dmin);
                }
            }
        }
        if opts.wien_step > 0.0 && col.magnetised {
            // Near B the O mode turns longitudinal where Re eta' = 0 (photon energy = plasma energy), in a layer
            // as wide as Im eta' (a few per cent). Emergent rays only: the beam carries hardly any energy.
            let zz = |x: f64| col.mode_state(nu, x).e2;
            let v = &mesh.v;
            if let Some(k) = (0..v.len() - 1).find(|&k| zz(v[k]) > 0.0 && zz(v[k + 1]) <= 0.0) {
                let (mut a, mut b) = (v[k], v[k + 1]);
                while b - a > 1e-9 {
                    let c = 0.5 * (a + b);
                    if zz(c) > 0.0 { a = c } else { b = c }
                }
                if a - x0 > 1e-6 && x1 - a > 1e-6 && breaks.iter().all(|b| (b.0 - a).abs() > 1e-6) {
                    breaks.iter_mut().for_each(|b| b.1 = true);
                    breaks.push((a, true));
                    breaks = Self::graded(breaks, a, 1e-2);
                }
            }
        }
        if opts.wien_step > 0.0 {
            let xi = H * nu / KB;
            let (visible, taus) = Self::visible_wien(col, nu);
            let limit = visible + opts.wien_range;
            let mut out = vec![breaks[0]];
            for w in breaks.windows(2) {
                let (a, b) = (w[0].0, w[1].0);
                let (ya, yb) = (xi * (-mesh.interp(col.theta, a)).exp(), xi * (-mesh.interp(col.theta, b)).exp());
                // Above the visible layers the light of deeper ones dominates. It falls outwards by no more than
                // e^(-sqrt(3) tau) of the most transparent ray, and an element must resolve that decay instead.
                let dy = (ya - yb).abs();
                let step = if ya.min(yb) > limit {
                    let (g, _) = mesh.locate(0.5 * (a + b));
                    let (ga, gb) = (mesh.v[g].exp(), mesh.v[g + 1].exp());
                    dy.min(3f64.sqrt() * (taus[g + 1] - taus[g]) * (b.exp() - a.exp()) / (gb - ga))
                } else {
                    dy
                };
                let n = ((step / opts.wien_step).ceil() as usize).clamp(1, 64);
                for k in 1..n {
                    out.push((a + (b - a) * k as f64 / n as f64, false));
                }
                out.push(w[1]);
            }
            breaks = out;
        }
        let bas = Basis::get();
        let interior = res.filter(|r| r.x - x0 > 1e-6 && x1 - r.x > 1e-6);
        let mut elems = vec![];
        let mut split = None;
        let mut i0 = 0;
        for w in breaks.windows(2) {
            let (a, b) = (w[0].0, w[1].0);
            if let Some(r) = interior {
                if a == r.x {
                    split = Some(elems.len());
                    i0 += 1;
                }
            }
            let (g, _) = mesh.locate(0.5 * (a + b));
            let (ga, gb) = (mesh.v[g], mesh.v[g + 1]);
            let (mut phi, mut dphi, mut d2phi) = ([[0.0; NP]; NP], [[0.0; NP]; NP], [[0.0; NP]; NP]);
            for q in 0..NP {
                let xq = 0.5 * (a + b) + 0.5 * (b - a) * bas.x[q];
                let xi = (2.0 * (xq - ga) / (gb - ga) - 1.0).clamp(-1.0, 1.0);
                phi[q] = bas.eval(xi);
                dphi[q] = bas.deriv(xi).map(|d| d * 2.0 / (gb - ga));
                // the basis is its own interpolant: Phi'' = sum_l Phi'_k(x_l) Phi'_l
                for k in 0..NP {
                    d2phi[q][k] = (0..NP).map(|l| bas.d[l][k] * 2.0 / (gb - ga) * dphi[q][l]).sum();
                }
            }
            let mv = [w[0], w[1]].map(|v| if interior.is_some_and(|r| v.0 == r.x) || !v.1 { 1.0 } else { 0.0 });
            let cum = |f: &[[f64; NP]; NP]| f.map(|r| [0, 1, 2, 3].map(|k| r[..=k].iter().sum::<f64>()));
            elems.push(Elem { i0, h: b - a, g, vphi: cum(&phi), dv: cum(&dphi), d2v: cum(&d2phi), phi, dphi, mv });
            i0 += P;
        }
        let nq = i0 + 1;
        let mut n = Nodes {
            nu,
            split,
            nq,
            x: vec![0.0; nq],
            m: vec![0.0; nq],
            mass: vec![0.0; nq],
            bh: vec![0.0; nq],
            db: vec![0.0; nq],
            d2b: vec![0.0; nq],
            sc: vec![[0.0; 6]; nq],
            side: vec![0.0; nq],
            a0: vec![0.0; nq],
            slope: vec![],
            w: vec![],
            inv_d: 0.0,
            res,
            res_above,
            opts,
            elems,
        };
        let mut r0 = vec![Response::default(); nq];
        let mut r1 = vec![Response::default(); if opts.derivatives { nq } else { 0 }];
        let moving = opts.derivatives && n.split.is_some();
        let mut r2 = vec![Response::default(); if moving { nq } else { 0 }];
        let dt = n.res.map_or(DT, |r| (1e-3 / r.dbeta_dx.abs()).clamp(1e-10, DT));
        n.slope = vec![0.0; nq];
        n.w = vec![0.0; nq];
        if let (true, Some(r)) = (moving, n.res) {
            n.inv_d = 1.0 / r.dx + mesh.interp_dx(col.theta, r.x);
        }
        let mut done = vec![false; nq];
        for (ie, e) in n.elems.iter().enumerate() {
            let xa = breaks[ie].0;
            for q in 0..NP {
                let i = e.i0 + q;
                let x = xa + 0.5 * e.h * (bas.x[q] + 1.0);
                n.mass[i] += 0.5 * e.h * bas.w[q] * x.exp();
                if done[i] {
                    continue;
                }
                done[i] = true;
                let lnt: f64 = (0..NP).map(|k| e.phi[q][k] * col.theta[e.g * P + k]).sum();
                n.x[i] = x;
                n.m[i] = x.exp();
                let t = lnt.exp();
                let (b, db) = planck(nu, t);
                n.bh[i] = 0.5 * b;
                n.db[i] = 0.5 * db;
                let y = H * nu / (KB * t);
                let em = (-y).exp();
                n.d2b[i] = 0.5 * db * (y * (1.0 + em) / -(-y).exp_m1() - 1.0);
                r0[i] = col.resp(nu, x, lnt);
                if opts.derivatives {
                    r1[i] = col.resp(nu, x, lnt + dt);
                }
                if moving {
                    let w = e.mv[0] + 0.5 * (bas.x[q] + 1.0) * (e.mv[1] - e.mv[0]);
                    n.w[i] = w;
                    n.slope[i] = (0..NP).map(|k| e.dphi[q][k] * col.theta[e.g * P + k]).sum();
                    r2[i] = col.resp(nu, x + DT * w, lnt + DT * w * n.inv_d);
                }
                let s = r0[i].scat;
                n.sc[i] = [s[0], s[1], s[2], 2.0 * s[3], 2.0 * s[4], 2.0 * s[5]];
            }
        }
        if let Some(k) = n.split {
            let ir = k * P;
            n.side[ir] = 1.0;
            n.side[ir + 1] = -1.0;
            for (i, h, s) in [(ir, n.elems[k - 1].h, 1.0), (ir + 1, n.elems[k].h, -1.0)] {
                let ms = ModeState::new(&r0[i], &col.vac, true);
                // Where the element next to the interface is y >> 1 spike widths wide, the spike (area ~ 1/y of the
                // element) must not be given the weight of a quadrature node: take the opacity a little off resonance.
                let y = h * n.res.unwrap().dbeta_dx.abs();
                n.a0[i] = ms.a0 - s * 0.1 * (y - 1.0).max(0.0) * ms.b0.abs();
            }
        }
        (n, Responses { r0, r1, r2, dt })
    }

    /// Node variations for a change dth of ln T at the global nodes.
    fn delta(&self, mesh: &Mesh, dth: &[f64]) -> NodeDelta {
        let bas = Basis::get();
        let nq = self.nq;
        let mut d = NodeDelta { t: vec![0.0; nq], z: vec![0.0; nq], x: vec![0.0; nq], mass: vec![0.0; nq], lnh: vec![0.0; self.elems.len()], res: [0.0; 2] };
        let mut s = 0.0;
        if let (Some(_), Some(r)) = (self.split, self.res) {
            d.res = [mesh.interp(dth, r.x), mesh.interp_dx(dth, r.x)];
            s = r.dx * d.res[0];
        }
        for (ie, e) in self.elems.iter().enumerate() {
            let dh = (e.mv[1] - e.mv[0]) * s;
            d.lnh[ie] = dh / e.h;
            for q in 0..NP {
                let i = e.i0 + q;
                let dq: f64 = (0..NP).map(|k| e.phi[q][k] * dth[e.g * P + k]).sum();
                d.x[i] = self.w[i] * s;
                d.t[i] = dq + self.slope[i] * d.x[i];
                d.z[i] = dq + (self.slope[i] - self.inv_d) * d.x[i];
                d.mass[i] += 0.5 * bas.w[q] * self.m[i] * (dh + e.h * d.x[i]);
            }
        }
        d
    }

    /// (chi, kappa, mode vectors, angle integrals of |e_alpha|^2) for all columns.
    fn opacities<S: Num>(&self, r: &[Response], col: &Column, lines: &LineSet<S>, x1: Option<&[[f64; 3]]>) -> (Vec<S>, Vec<S>, Vec<[S; 3]>, Vec<[f64; 3]>) {
        let nq = self.nq;
        let nc = lines.cols.len();
        let mut e = vec![[S::set(0.0); 3]; 2 * nc * nq];
        let mut kap = vec![S::set(0.0); 2 * nc * nq];
        for q in 0..nq {
            let mut ms = ModeState::new(&r[q], &col.vac, col.magnetised);
            let side = self.side[q];
            // The detuning vanishes at the interface by construction; its rounding would be amplified by up to 1e9.
            ms.a0 -= self.a0[q];
            for (ic, &c) in lines.cols.iter().enumerate() {
                let (v, d) = ms.damped_vectors(c, side);
                for j in 0..2 {
                    let (i, v, d) = ((2 * ic + j) * nq + q, v[j], d[j]);
                    e[i] = v;
                    // the out-of-phase parts matter at the plasma resonance, where scattering is negligible: they
                    // absorb only, so that scattering still conserves energy exactly
                    kap[i] = (v[0] * v[0] + d[0]) * S::set(r[q].abs[0]) + (v[1] * v[1] + d[0]) * S::set(r[q].abs[1]) + (v[2] * v[2] + d[1]) * S::set(r[q].abs[2]);
                }
            }
        }
        // discrete completeness integrals: scattering conserves energy on this quadrature
        let own: Vec<[f64; 3]>;
        let x1: &[[f64; 3]] = match x1 {
            Some(x) => x,
            None => {
                let mut t = vec![[0.0; 3]; nq];
                let mut wc = vec![[0.0; L]; nc];
                for ch in &lines.chunks {
                    for i in 0..L {
                        wc[ch.col][if S::LANES == 1 { 0 } else { i }] += ch.w.0[i];
                    }
                }
                for ic in 0..nc {
                    for j in 0..2 {
                        for q in 0..nq {
                            let ev = &e[(2 * ic + j) * nq + q];
                            for k in 0..3 {
                                for i in 0..S::LANES {
                                    t[q][k] += 1.5 * wc[ic][i] * ev[k].lane(i) * ev[k].lane(i);
                                }
                            }
                        }
                    }
                }
                own = t;
                &own
            }
        };
        let mut chi = kap.clone();
        for i in 0..2 * nc {
            for q in 0..nq {
                let ev = &e[i * nq + q];
                for al in 0..3 {
                    chi[i * nq + q] += ev[al] * ev[al] * S::set(r[q].scat[al] * x1[q][al]);
                }
            }
        }
        (chi, kap, e, x1.to_vec())
    }
}

impl<S: Num> LineSys<S> {
    /// `x1`: completeness integrals of the main quadrature for each response set (None: this is the main set).
    pub(crate) fn new(nodes: &Nodes, r: &Responses, col: &Column, lines: LineSet<S>, x1: Option<&[Vec<[f64; 3]>; 3]>) -> (Self, [Vec<[f64; 3]>; 3]) {
        let (chi, kap, e, a) = nodes.opacities(&r.r0, col, &lines, x1.map(|x| &x[0][..]));
        let mut own = [a, vec![], vec![]];
        let mut diff = |i: usize, r: &[Response], h: f64| {
            if r.is_empty() {
                return (vec![], vec![], vec![]);
            }
            let (c1, k1, e1, a1) = nodes.opacities(r, col, &lines, x1.map(|x| &x[i][..]));
            own[i] = a1;
            let f = S::set(1.0 / h);
            (
                c1.iter().zip(&chi).map(|(a, b)| (*a - *b) * f).collect(),
                k1.iter().zip(&kap).map(|(a, b)| (*a - *b) * f).collect(),
                e1.iter().zip(&e).map(|(a, b)| [(a[0] - b[0]) * f, (a[1] - b[1]) * f, (a[2] - b[2]) * f]).collect(),
            )
        };
        let (dchi, dkap, de) = diff(1, &r.r1, r.dt);
        let (mchi, mkap, me) = diff(2, &r.r2, DT);
        let nch = lines.chunks.len();
        let pj = match nodes.res {
            Some(r) => lines
                .chunks
                .iter()
                .map(|ch| {
                    let mut p = V::default();
                    for i in 0..L {
                        p.0[i] = r.pjump(lines.cols[ch.col].lane(i), ch.mu.0[i], nodes.opts.conversion);
                    }
                    p
                })
                .collect(),
            None => vec![V::set(1.0); nch],
        };
        let mut s = LineSys {
            chi,
            kap,
            e,
            dchi,
            dkap,
            de,
            mchi,
            mkap,
            me,
            fac: vec![[V::default(); P + NL]; nch * 2 * nodes.elems.len()],
            term: vec![[V::default(); 4]; nch],
            pj,
            lines,
        };
        unsafe { s.factor(nodes) };
        (s, own)
    }

    /// L D L^T of every line operator, eliminated from both ends towards the resonance.
    #[target_feature(enable = "avx2,fma")]
    fn factor(&mut self, n: &Nodes) {
        let ne = n.elems.len();
        let bas = Basis::get();
        let dd = dd();
        let nq = n.nq;
        for (ic, ch) in self.lines.chunks.iter().enumerate() {
            let mu2 = ch.mu * ch.mu;
            for j in 0..2 {
                let chi = &self.chi[(2 * ch.col + j) * nq..][..nq];
                let fac = &mut self.fac[(2 * ic + j) * ne..][..ne];
                let ka = n.split.unwrap_or(ne);
                let mut carry = ch.mu;
                for ie in 0..ka {
                    carry = factor_elem(&n.elems[ie], false, chi, &n.m, mu2, carry, bas, dd, &mut fac[ie]);
                }
                self.term[ic][if n.split.is_some() { j } else { 2 + j }] = carry;
                if n.split.is_some() {
                    let mut carry = ch.mu;
                    for ie in (ka..ne).rev() {
                        carry = factor_elem(&n.elems[ie], true, chi, &n.m, mu2, carry, bas, dd, &mut fac[ie]);
                    }
                    self.term[ic][2 + j] = carry;
                }
            }
        }
    }

    /// Solve both modes of one chunk in place. rhs holds the assembled right-hand sides [j*nq + q]
    /// without boundary terms; `ib` is the upward intensity at the base. `jump` = (s_up, s_dn) adds
    /// I_up(above) = M i + s_up, I_down(below) = M j + s_dn. Returns the interface values.
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    pub(crate) fn solve(&self, n: &Nodes, ic: usize, rhs: &mut [V], ib: [V; 2], jump: Option<&[V; 4]>) -> Face {
        let ne = n.elems.len();
        let nq = n.nq;
        let mu = self.lines.chunks[ic].mu;
        let ka = n.split.unwrap_or(ne);
        let (f0, f1) = self.fac[2 * ic * ne..][..2 * ne].split_at(ne);
        {
            // both modes in step: two independent dependency chains
            let (b0, b1) = rhs[..2 * nq].split_at_mut(nq);
            b0[nq - 1] = b0[nq - 1].fma(mu, ib[0]);
            b1[nq - 1] = b1[nq - 1].fma(mu, ib[1]);
            for ie in 0..ka {
                fwd(&f0[ie], &f1[ie], n.elems[ie].i0, false, b0, b1);
            }
            for ie in (ka..ne).rev() {
                fwd(&f0[ie], &f1[ie], n.elems[ie].i0, true, b0, b1);
            }
        }
        let t = &self.term[ic];
        let mut face = Face::default();
        if n.split.is_some() {
            let js = jump.copied().unwrap_or_default();
            let (ir, id) = (ka * P, ka * P + 1);
            let two = V::set(2.0);
            let p = self.pj[ic];
            let o = V::set(1.0) - p;
            let (br, bd) = ([rhs[ir], rhs[nq + ir]], [rhs[id], rhs[nq + id]]);
            // reflection coefficients of the two half columns seen from the interface
            let mut rr = [V::default(); 2];
            let mut rd = rr;
            let mut tr = rr;
            let mut td = rr;
            for j in 0..2 {
                let (ar, ad) = (V::set(1.0) / (t[j] + mu), V::set(1.0) / (t[2 + j] + mu));
                rr[j] = (t[j] - mu) * ar;
                rd[j] = (t[2 + j] - mu) * ad;
                tr[j] = two * br[j] * ar;
                td[j] = two * bd[j] * ad;
            }
            // i = td - rd M (tr - rr M i)
            for j in 0..2 {
                tr[j] = tr[j] - rr[j] * js[j];
            }
            let mt = [p * tr[0] + o * tr[1] + js[2], o * tr[0] + p * tr[1] + js[3]];
            let f = [td[0] - rd[0] * mt[0], td[1] - rd[1] * mt[1]];
            let m00 = p * rr[0] * p + o * rr[1] * o;
            let m01 = p * rr[0] * o + o * rr[1] * p;
            let m11 = o * rr[0] * o + p * rr[1] * p;
            let (a, b, c, d) = (V::set(1.0) - rd[0] * m00, -(rd[0] * m01), -(rd[1] * m01), V::set(1.0) - rd[1] * m11);
            let det = V::set(1.0) / (a * d - b * c);
            let i = [(d * f[0] - b * f[1]) * det, (a * f[1] - c * f[0]) * det];
            let mi = [p * i[0] + o * i[1], o * i[0] + p * i[1]];
            let jj = [tr[0] - rr[0] * mi[0], tr[1] - rr[1] * mi[1]];
            let mj = [p * jj[0] + o * jj[1] + js[2], o * jj[0] + p * jj[1] + js[3]];
            let mi = [mi[0] + js[0], mi[1] + js[1]];
            face = Face { i, j: jj, hr: [V::set(0.5) * (mi[0] - jj[0]), V::set(0.5) * (mi[1] - jj[1])], hd: [V::set(0.5) * (i[0] - mj[0]), V::set(0.5) * (i[1] - mj[1])] };
            let half = V::set(0.5);
            for j in 0..2 {
                rhs[j * nq + ir] = half * (mi[j] + jj[j]);
                rhs[j * nq + id] = half * (i[j] + mj[j]);
            }
        } else {
            for j in 0..2 {
                rhs[j * nq + nq - 1] = rhs[j * nq + nq - 1] / (t[2 + j] + mu);
            }
        }
        let (b0, b1) = rhs[..2 * nq].split_at_mut(nq);
        for ie in (0..ka).rev() {
            bwd(&f0[ie], &f1[ie], n.elems[ie].i0, false, b0, b1);
        }
        for ie in ka..ne {
            bwd(&f0[ie], &f1[ie], n.elems[ie].i0, true, b0, b1);
        }
        face
    }

    /// Interface inhomogeneity (s_up, s_dn) = dM (i, j) of the linearised problem; d: value and slope of
    /// the change of ln T at the resonance. The nodes move with the resonance, so there is no other term.
    fn interface_change(&self, n: &Nodes, ic: usize, face: &Face, d: [f64; 2]) -> [V; 4] {
        let (Some(_), Some(r)) = (n.split, n.res) else { return [V::default(); 4] };
        let ch = &self.lines.chunks[ic];
        let mut o = [V::default(); 4];
        for i in 0..L {
            let dp = r.dpjump(self.lines.cols[ch.col].lane(i), self.pj[ic].0[i], n.opts.conversion, d);
            let (a, b) = (dp * (face.i[0].0[i] - face.i[1].0[i]), dp * (face.j[0].0[i] - face.j[1].0[i]));
            o[0].0[i] = a;
            o[1].0[i] = -a;
            o[2].0[i] = b;
            o[3].0[i] = -b;
        }
        o
    }

    /// Opacity and mode-vector variations for the node variations d.
    #[target_feature(enable = "avx2,fma")]
    fn delta(&self, n: &Nodes, d: &NodeDelta) -> Delta<S> {
        let nq = n.nq;
        let mut o = Delta { chi: self.dchi.clone(), kap: self.dkap.clone(), e: self.de.clone() };
        for (i0, _) in self.lines.cols.iter().enumerate().flat_map(|(c, v)| [(2 * c * nq, v), ((2 * c + 1) * nq, v)]) {
            for q in 0..nq {
                let (z, i) = (S::set(d.z[q]), i0 + q);
                o.chi[i] = o.chi[i] * z;
                o.kap[i] = o.kap[i] * z;
                for k in 0..3 {
                    o.e[i][k] = o.e[i][k] * z;
                }
            }
        }
        if !self.mchi.is_empty() {
            // the moving set was displaced by w DT, i.e. it is the derivative per displacement of the resonance
            let s = n.res.map_or(0.0, |r| r.dx * d.res[0]);
            let s = S::set(s);
            for i in 0..o.chi.len() {
                o.chi[i] += self.mchi[i] * s;
                o.kap[i] += self.mkap[i] * s;
                for k in 0..3 {
                    o.e[i][k] += self.me[i][k] * s;
                }
            }
        }
        o
    }

    /// rho = mass chi u - rho
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    fn collision(&self, n: &Nodes, ic: usize, u: &[V], rho: &mut [V]) {
        let k = 2 * self.lines.chunks[ic].col * n.nq;
        for q in 0..2 * n.nq {
            rho[q] = self.chi[k + q].v() * V::set(n.mass[q % n.nq]) * u[q] - rho[q];
        }
    }

    /// rhs = mass (thermal kappa B/2 + scattering source from the coupled moments cx)
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    pub(crate) fn load(&self, n: &Nodes, ic: usize, cx: &[[f64; 6]], thermal: bool, rhs: &mut [V]) {
        let nq = n.nq;
        let ch = &self.lines.chunks[ic];
        let six = self.lines.ncomp == 6;
        for j in 0..2 {
            let k = (2 * ch.col + j) * nq;
            let (e, kap) = (&self.e[k..k + nq], &self.kap[k..k + nq]);
            let b = &mut rhs[j * nq..(j + 1) * nq];
            for q in 0..nq {
                let [p, m, z] = e[q];
                let c = &cx[q];
                let mut s = p * p * S::set(c[0]) + m * m * S::set(c[1]) + z * z * S::set(c[2]);
                if thermal {
                    s += kap[q] * S::set(n.bh[q]);
                }
                let mut v = s.v();
                if six {
                    v = v.fma(ch.y2, (p * m * S::set(c[3])).v());
                    v = v.fma(ch.y1, (z * (p * S::set(c[4]) + m * S::set(c[5]))).v());
                }
                b[q] = v * V::set(n.mass[q]);
            }
        }
    }

    /// Add 3/2 sum_l w_l u_l e_a e_b cos((a-b) phi) of one chunk to the moments (summed over lanes later).
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    fn moments(&self, n: &Nodes, ic: usize, u: &[V], x: &mut [V]) {
        let nq = n.nq;
        let nc = self.lines.ncomp;
        let ch = &self.lines.chunks[ic];
        let w = ch.w * V::set(1.5);
        for j in 0..2 {
            let ev = &self.e[(2 * ch.col + j) * nq..][..nq];
            let uj = &u[j * nq..(j + 1) * nq];
            for q in 0..nq {
                let [p, m, z] = ev[q];
                let t = w * uj[q];
                let o = &mut x[q * nc..(q + 1) * nc];
                o[0] = o[0].fma(t, (p * p).v());
                o[1] = o[1].fma(t, (m * m).v());
                o[2] = o[2].fma(t, (z * z).v());
                if nc == 6 {
                    o[3] = o[3].fma(t * ch.y2, (p * m).v());
                    let t1 = t * ch.y1;
                    o[4] = o[4].fma(t1, (p * z).v());
                    o[5] = o[5].fma(t1, (m * z).v());
                }
            }
        }
    }

    /// d ln(chi m + FLOOR) at node q of the opacity column starting at k
    #[inline(always)]
    fn dln_stream(&self, n: &Nodes, d: &NodeDelta, dl: &Delta<S>, k: usize, q: usize) -> V {
        (dl.chi[k + q].v() + self.chi[k + q].v() * V::set(d.x[q])) / (self.chi[k + q].v() + V::set(FLOOR / n.m[q]))
    }

    /// h = mu (2/h_e) D u / (chi m) at the local nodes of one element
    #[inline(always)]
    fn elem_flux(&self, n: &Nodes, ch: &Chunk, j: usize, e: &Elem, u: &[V], bas: &Basis) -> [V; NP] {
        let k = (2 * ch.col + j) * n.nq + e.i0;
        let mut f = [V::default(); NP];
        for q in 0..NP {
            let mut d = V::default();
            for i in 0..NP {
                d = d.fma(V::set(bas.d[q][i]), u[j * n.nq + e.i0 + i]);
            }
            f[q] = d * ch.mu * V::set(2.0 / e.h) / (self.chi[k + q].v() * V::set(n.m[e.i0 + q]) + V::set(FLOOR));
        }
        f
    }
}

#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn factor_elem<S: Num>(e: &Elem, rev: bool, chi: &[S], m: &[f64], mu2: V, carry: V, bas: &Basis, dd: &[[[f64; NP]; NP]; NP], f: &mut ElemFac) -> V {
    let node = |i: usize| if rev { e.i0 + P - i } else { e.i0 + i };
    let mut g = [V::default(); NP];
    let mut a = [[V::default(); NP]; NP];
    let s = V::set(2.0 / e.h);
    for q in 0..NP {
        let k = node(q);
        let cm = chi[k].v() * V::set(m[k]);
        g[q] = s * mu2 / (cm + V::set(FLOOR));
        a[q][q] = cm * V::set(0.5 * e.h * bas.w[q]);
    }
    // The stiffness has zero row sums, so the Schur complement is propagated through the row sums of the rest
    // (mass and boundary terms): exact also when the stiffness is 1e12 times larger.
    let mut sum = [0, 1, 2, 3, 4].map(|i: usize| a[i][i]);
    sum[0] += carry;
    a[0][0] += carry;
    for i in 0..NP {
        for j in 0..=i {
            let mut t = a[i][j];
            for q in 0..NP {
                t = t.fma(V::set(dd[i][j][q]), g[q]);
            }
            a[i][j] = t;
        }
    }
    for k in 0..P {
        let d = V::set(1.0) / a[k][k];
        f[k] = d;
        for i in k + 1..NP {
            let l = a[i][k] * d;
            f[li(i, k)] = l;
            sum[i] = sum[i].fnma(l, sum[k]);
            for j in k + 1..=i {
                a[i][j] = a[i][j].fnma(l, a[j][k]);
            }
        }
    }
    sum[P]
}

#[inline(always)]
fn fwd(f: &ElemFac, g: &ElemFac, i0: usize, rev: bool, b: &mut [V], c: &mut [V]) {
    let w: &mut [V; NP] = (&mut b[i0..i0 + NP]).try_into().unwrap();
    let z: &mut [V; NP] = (&mut c[i0..i0 + NP]).try_into().unwrap();
    let node = |i: usize| if rev { P - i } else { i };
    for k in 0..P {
        let (y, x) = (w[node(k)], z[node(k)]);
        for i in k + 1..NP {
            w[node(i)] = w[node(i)].fnma(f[li(i, k)], y);
            z[node(i)] = z[node(i)].fnma(g[li(i, k)], x);
        }
        w[node(k)] = y * f[k];
        z[node(k)] = x * g[k];
    }
}

#[inline(always)]
fn bwd(f: &ElemFac, g: &ElemFac, i0: usize, rev: bool, b: &mut [V], c: &mut [V]) {
    let w: &mut [V; NP] = (&mut b[i0..i0 + NP]).try_into().unwrap();
    let z: &mut [V; NP] = (&mut c[i0..i0 + NP]).try_into().unwrap();
    let node = |i: usize| if rev { P - i } else { i };
    for k in (0..P).rev() {
        let (mut y, mut x) = (w[node(k)], z[node(k)]);
        // from the far end: the entry just computed enters last, which shortens the dependency chain
        for i in (k + 1..NP).rev() {
            y = y.fnma(f[li(i, k)], w[node(i)]);
            x = x.fnma(g[li(i, k)], z[node(i)]);
        }
        w[node(k)] = y;
        z[node(k)] = x;
    }
}

/// Lower boundary seen by the transfer: diffusion into a semi-infinite medium, or an interface.
pub trait LowerBoundary: Sync {
    fn label(&self) -> String;
    /// r[j][j'] = R_{jj'}: incident mode j' -> reflected mode j, for the reflected ray (mu, phi).
    fn optics(&self, nu: f64, t: f64, mu: f64, phi: f64, theta_bn: f64) -> SurfaceOptics;
    /// true if R vanishes identically (saves the specular solution)
    fn black(&self) -> bool {
        false
    }
}
#[derive(Clone, Copy, Debug, Default)]
pub struct SurfaceOptics {
    pub r: [[f64; 2]; 2],
}
/// Perfectly absorbing base at the temperature of the lowest node.
pub struct BlackBase;
impl LowerBoundary for BlackBase {
    fn label(&self) -> String {
        "black base (R = 0)".into()
    }
    fn optics(&self, _: f64, _: f64, _: f64, _: f64, _: f64) -> SurfaceOptics {
        SurfaceOptics::default()
    }
    fn black(&self) -> bool {
        true
    }
}

struct Reflection {
    partner: LineSys<V>,
    /// per chunk r[j][j'], emissivity
    r: Vec<[[V; 2]; 2]>,
    em: Vec<[V; 2]>,
}

/// The complete linear problem at one frequency.
pub struct NuSystem<S> {
    pub n: Nodes,
    pub main: LineSys<S>,
    refl: Option<Reflection>,
    pub(crate) diffusive: bool,
    /// h nu / kT at the base
    y_base: f64,
    /// dlnT/dx at the base
    grad_base: f64,
    base_elem_d: [f64; NP],
    /// solution: scattering moments [q*ncomp + c], then downward base intensities of the partners
    pub x: Vec<f64>,
    pub(crate) x1: Vec<[f64; 3]>,
    pub iterations: usize,
    /// LU of 1 - Lambda (scaled) for frequencies where the iteration is slow
    dense: OnceLock<Lu>,
    diffuse: OnceLock<Diffusion>,
    /// even-parity intensities etc. [(chunk*2+j)*nq + q]
    f: Field,
}

/// Frequency-integrated quantities accumulated over the systems.
#[derive(Clone, Debug, Default)]
pub struct Totals {
    /// flux below node k: -int V_k' H dx, V_k = sum_{i <= k} Phi_i; k = 0 .. N-2
    pub c: Vec<f64>,
    /// net heating of basis function k, int m kappa (J - B/2) Phi_k dx (= c[k] - c[k-1])
    pub rd: Vec<f64>,
    /// emission int m kappa B/2 Phi_k dx
    pub em: Vec<f64>,
    /// emergent and base Eddington flux
    pub h_top: f64,
    pub h_bot: f64,
}
impl Totals {
    pub fn new(n: usize) -> Self {
        Totals { c: vec![0.0; n - 1], rd: vec![0.0; n], em: vec![0.0; n], h_top: 0.0, h_bot: 0.0 }
    }
    pub fn add(&mut self, o: &Totals) {
        for (a, b) in [(&mut self.c, &o.c), (&mut self.rd, &o.rd), (&mut self.em, &o.em)] {
            a.iter_mut().zip(b).for_each(|(a, b)| *a += b);
        }
        self.h_top += o.h_top;
        self.h_bot += o.h_bot;
    }
}

/// Krylov steps after which the scattering matrix is factored instead: at least this many, and one per `SLOW_N`
/// unknowns (the assembly costs one formal solution per unknown).
const SLOW: usize = 90;
const SLOW_N: usize = 6;

/// Restarted GMRES for x = A x + b given `apply(v, out)` = A v and the preconditioner `pre(v, out)` ~ (1 - A)^-1 v;
/// weights `sc` scale the norm.
/// Returns (iterations, relative residual, rounding floor of that residual). In a conservative column x is ~ tau^2
/// times b, so |b + A x - x| / |b| cannot fall below ~ eps |x| / |b|; the iteration stops there.
pub fn gmres_fixed_point(
    mut apply: impl FnMut(&[f64], &mut [f64]),
    mut pre: impl FnMut(&[f64], &mut [f64]),
    b: &[f64],
    x: &mut [f64],
    sc: &[f64],
    tol: f64,
    maxit: usize,
) -> (usize, f64, f64) {
    let n = x.len();
    let mut r = vec![0.0; n];
    let dot = |a: &[f64], b: &[f64]| -> f64 { a.iter().zip(b).map(|(x, y)| x * y).sum() };
    let bn = b.iter().zip(sc).map(|(b, s)| (b * s).powi(2)).sum::<f64>().sqrt();
    if bn == 0.0 {
        x.fill(0.0);
        return (0, 0.0, 0.0);
    }
    let mut its = 0;
    let mut last = f64::INFINITY;
    // the vectors are short (3 or 6 moments per node): long recurrences are cheaper than restarts
    let m = 400;
    loop {
        apply(x, &mut r);
        for i in 0..n {
            r[i] = (b[i] + r[i] - x[i]) * sc[i];
        }
        let beta = dot(&r, &r).sqrt();
        let xn = x.iter().zip(sc).map(|(b, s)| (b * s).powi(2)).sum::<f64>().sqrt();
        let floor = 32.0 * f64::EPSILON * xn;
        let tol_abs = (tol * bn).max(floor);
        let stuck = beta > 0.5 * last;
        last = beta;
        if beta <= tol_abs || its >= maxit || stuck {
            return (its, beta / bn, floor / bn);
        }
        let mut v: Vec<Vec<f64>> = vec![r.iter().map(|a| a / beta).collect()];
        let mut z: Vec<Vec<f64>> = vec![];
        let mut h: Vec<Vec<f64>> = vec![];
        let mut g = vec![beta];
        let mut rot: Vec<(f64, f64)> = vec![];
        let mut t = vec![0.0; n];
        let mut w = vec![0.0; n];
        for k in 0..m {
            for i in 0..n {
                t[i] = v[k][i] / sc[i];
            }
            let mut zk = vec![0.0; n];
            pre(&t, &mut zk);
            apply(&zk, &mut w);
            its += 1;
            for i in 0..n {
                w[i] = (zk[i] - w[i]) * sc[i];
            }
            z.push(zk);
            let mut hk = vec![];
            for vi in &v {
                let c = dot(vi, &w);
                for i in 0..n {
                    w[i] -= c * vi[i];
                }
                hk.push(c);
            }
            let nw = dot(&w, &w).sqrt();
            for (i, &(c, s)) in rot.iter().enumerate() {
                let (a, b) = (hk[i], hk[i + 1]);
                hk[i] = c * a + s * b;
                hk[i + 1] = -s * a + c * b;
            }
            let d = hk[k].hypot(nw);
            let (c, s) = (hk[k] / d, nw / d);
            rot.push((c, s));
            hk[k] = d;
            h.push(hk);
            let gk = g[k];
            g[k] = c * gk;
            g.push(-s * gk);
            let done = g[k + 1].abs() <= 0.5 * tol_abs || its >= maxit || nw < 1e-300;
            if done || k + 1 == m {
                let mut y = vec![0.0; k + 1];
                for i in (0..=k).rev() {
                    let mut s = g[i];
                    for j in i + 1..=k {
                        s -= h[j][i] * y[j];
                    }
                    y[i] = s / h[i][i];
                }
                for (j, yj) in y.iter().enumerate() {
                    for i in 0..n {
                        x[i] += yj * z[j][i];
                    }
                }
                break;
            }
            v.push(w.iter().map(|a| a / nw).collect());
        }
    }
}

impl<S: Num> NuSystem<S> {
    pub fn new(col: &Column, nu: f64, lines: &LineSet<S>, base: Option<&dyn LowerBoundary>, theta_bn: f64, opts: MeshOptions) -> Self {
        let (n, resp) = Nodes::build(col, nu, opts);
        let (main, x1) = LineSys::new(&n, &resp, col, lines.clone(), None);
        let mesh = col.mesh;
        let refl = base.filter(|b| !b.black()).map(|b| {
            let p = main.lines.partners(theta_bn);
            let partner = LineSys::new(&n, &resp, col, LineSet::<V>::rays(&p, theta_bn, main.lines.ncomp), Some(&x1)).0;
            let t = col.theta[mesh.n_nodes() - 1].exp();
            let mut r = vec![];
            let mut em = vec![];
            for c in p.chunks(L) {
                let mut a = [[V::default(); 2]; 2];
                let mut s = [V::default(); 2];
                for (i, &(mu, phi)) in c.iter().enumerate() {
                    let o = b.optics(nu, t, mu, phi - PI, theta_bn);
                    for j in 0..2 {
                        let e = 1.0 - o.r[j][0] - o.r[j][1];
                        assert!(o.r[j][0] >= 0.0 && o.r[j][1] >= 0.0 && e >= -1e-12, "LowerBoundary {}: R = {:?} at nu={nu:e} mu={mu}", b.label(), o.r);
                        a[j][0].0[i] = o.r[j][0];
                        a[j][1].0[i] = o.r[j][1];
                        s[j].0[i] = e.max(0.0);
                    }
                }
                r.push(a);
                em.push(s);
            }
            Reflection { partner, r, em }
        });
        let nx = n.nq * main.lines.ncomp + if refl.is_some() { 2 * L * main.lines.chunks.len() } else { 0 };
        let last = mesh.n_elem() - 1;
        let d = Basis::get().deriv(1.0).map(|d| d * 2.0 / (mesh.v[last + 1] - mesh.v[last]));
        NuSystem {
            grad_base: (0..NP).map(|k| d[k] * col.theta[last * P + k]).sum(),
            base_elem_d: d,
            y_base: H * nu / (KB * col.theta[mesh.n_nodes() - 1].exp()),
            diffusive: base.is_none(),
            n,
            main,
            refl,
            x: vec![0.0; nx],
            x1: { let [a, _, _] = x1; a },
            iterations: 0,
            dense: OnceLock::new(),
            diffuse: OnceLock::new(),
            f: Field::default(),
        }
    }

    pub(crate) fn coupled(&self, x: &[f64]) -> Vec<[f64; 6]> {
        let nc = self.main.lines.ncomp;
        let mut c = vec![[0.0; 6]; self.n.nq];
        for q in 0..self.n.nq {
            for k in 0..nc {
                c[q][k] = self.n.sc[q][k] * x[q * nc + k];
            }
        }
        c
    }

    /// Upward intensity at the base of a semi-infinite column, I+ = B/2 + (mu/chi) d(B/2)/dm.
    #[inline(always)]
    pub(crate) fn diffusion(&self, chi: V, mu: V) -> V {
        let q = self.n.nq - 1;
        V::set(self.n.bh[q]) + mu / chi * V::set(self.n.db[q] * self.grad_base / self.n.m[q])
    }

    /// Upward intensity at the base for chunk ic of the main set.
    #[inline(always)]
    fn base_up(&self, ic: usize, x: &[f64], thermal: bool) -> [V; 2] {
        let q = self.n.nq - 1;
        let th = if thermal { 1.0 } else { 0.0 };
        if self.diffusive {
            let ch = &self.main.lines.chunks[ic];
            return [0, 1].map(|j| self.diffusion(self.main.chi[(2 * ch.col + j) * self.n.nq + q].v(), ch.mu) * V::set(th));
        }
        match &self.refl {
            None => [V::set(th * self.n.bh[q]); 2],
            Some(r) => {
                let y = &x[self.n.nq * self.main.lines.ncomp + 2 * L * ic..][..2 * L];
                let (a, b) = (V::from_lanes(&y[..L]), V::from_lanes(&y[L..]));
                [0, 1].map(|j| r.r[ic][j][0] * a + r.r[ic][j][1] * b + r.em[ic][j] * V::set(th * self.n.bh[q]))
            }
        }
    }

    /// out = Lambda x (+ thermal part): one formal solution of all lines.
    #[target_feature(enable = "avx2,fma")]
    fn formal(&self, x: &[f64], thermal: bool, out: &mut [f64], mut keep: Option<&mut Field>) {
        let nq = self.n.nq;
        let cx = self.coupled(x);
        out.fill(0.0);
        let mut b = vec![V::default(); 2 * nq];
        let nm = nq * self.main.lines.ncomp;
        let mut acc = vec![V::default(); nm];
        for ic in 0..self.main.lines.chunks.len() {
            self.main.load(&self.n, ic, &cx, thermal, &mut b);
            if let Some(k) = keep.as_mut() {
                k.rho.extend_from_slice(&b);
            }
            let fc = self.main.solve(&self.n, ic, &mut b, self.base_up(ic, x, thermal), None);
            self.main.moments(&self.n, ic, &b, &mut acc);
            if let Some(k) = keep.as_mut() {
                k.u.extend_from_slice(&b);
                k.face.push(fc);
                self.main.collision(&self.n, ic, &b, &mut k.rho[2 * nq * ic..]);
            }
            if let Some(r) = &self.refl {
                let ib = V::set(if thermal { self.n.bh[nq - 1] } else { 0.0 });
                r.partner.load(&self.n, ic, &cx, thermal, &mut b);
                r.partner.solve(&self.n, ic, &mut b, [ib; 2], None);
                for j in 0..2 {
                    let d = V::set(2.0) * b[j * nq + nq - 1] - ib;
                    out[nm + (2 * ic + j) * L..][..L].copy_from_slice(&d.0);
                }
            }
        }
        for i in 0..nm {
            out[i] = acc[i].hsum();
        }
    }

    /// Frequencies far in the Wien tail of the hottest layer carry a fraction ~ y^3 e^-y of the energy.
    fn tolerance(&self, tol: f64) -> f64 {
        let y = self.y_base;
        if y > 3.0 { (tol / (y.powi(3) * (-y).exp() / 1.35)).min(1e-3f64.max(tol)) } else { tol }
    }

    /// Converge the scattering (and reflection) coupling to `tol` at every depth; stores the intensities.
    pub fn solve(&mut self, tol: f64) {
        self.converge(tol, true)
    }
    /// The same to the accuracy the energy balance needs: loose where the frequency carries no energy.
    pub fn solve_for_balance(&mut self, tol: f64) {
        self.converge(self.tolerance(tol), false)
    }
    fn converge(&mut self, tol: f64, everywhere: bool) {
        let n = self.x.len();
        let mut b = vec![0.0; n];
        let zero = vec![0.0; n];
        unsafe { self.formal(&zero, true, &mut b, None) };
        let mut sc = vec![0.0; n];
        let warm = self.x.iter().any(|x| *x != 0.0);
        if !warm {
            let nc = self.main.lines.ncomp;
            let nm = self.n.nq * nc;
            self.x.copy_from_slice(&b);
            let mut x = vec![0.0; nm];
            self.diffusion_operator().estimate(self.n.bh[self.n.nq - 1], nc, &mut x);
            self.x[..nm].copy_from_slice(&x);
        }
        unsafe { self.formal(&self.x, false, &mut sc, None) };
        sc.iter_mut().zip(&b).for_each(|(s, b)| *s += b);
        let mut sc = self.scale(&sc);
        let mut x = std::mem::take(&mut self.x);
        self.iterations = 0;
        loop {
            let (its, res, floor) = self.couple(&b, &mut x, &sc, tol);
            assert!(res <= tol.max(1e3 * floor) * 1.01, "scattering solve stalled: nu = {:e}, residual {res:e} (rounding floor {floor:e}) after {its}", self.n.nu);
            self.iterations += its;
            // in the Wien tail the photons of deeper, hotter layers can exceed the first estimate of the
            // field at the top by many orders; the residual is then measured again on the true scale
            let new = self.scale(&x);
            let ok = new.iter().zip(&sc).all(|(a, b)| a / b < 1.5 && b / a < 1.5);
            if ok || !everywhere {
                break;
            }
            sc = new;
        }
        let mut f = self.field();
        unsafe { self.formal(&x, true, &mut b, Some(&mut f)) };
        self.x = b; // one more Lambda step for free
        self.f = f;
    }

    /// Solve x = Lambda x + b. Returns (formal solutions, relative residual, rounding floor).
    ///
    /// Krylov iteration while it is fast. In a nearly conservative column of depth tau it needs ~ tau steps;
    /// the matrix is then assembled from unit moments (one formal solution each) and factored, which also
    /// serves the Jacobian products that follow.
    fn couple(&self, b: &[f64], x: &mut [f64], sc: &[f64], tol: f64) -> (usize, f64, f64) {
        let mut done = 0;
        if self.dense.get().is_none() {
            let d = self.diffusion_operator();
            let nm = self.n.nq * self.main.lines.ncomp;
            let pre = |v: &[f64], o: &mut [f64]| {
                o[nm..].copy_from_slice(&v[nm..]);
                d.apply(&v[..nm], self.main.lines.ncomp, &mut o[..nm]);
            };
            let r = gmres_fixed_point(|v, o| unsafe { self.formal(v, false, o, None) }, pre, b, x, sc, tol, SLOW.max(b.len() / SLOW_N));
            if r.1 <= tol.max(r.2) {
                return r;
            }
            done = r.0;
        }
        let lu = self.dense.get_or_init(|| self.assemble());
        let n = x.len();
        let mut r = vec![0.0; n];
        let mut last = f64::INFINITY;
        x.fill(0.0);
        loop {
            unsafe { self.formal(x, false, &mut r, None) };
            for i in 0..n {
                r[i] = b[i] + r[i] - x[i];
            }
            done += 1;
            let d = lu.solve(&r);
            let mut big = 0.0f64;
            for i in 0..n {
                x[i] += d[i];
                big = big.max((x[i] * sc[i]).abs());
            }
            // the correction itself estimates the error, relative to the largest value on the scale `sc`
            let e = d.iter().zip(sc).map(|(d, s)| (d * s).abs()).fold(0.0, f64::max) / big;
            if e <= tol.min(1e-10) || (last < 1.0 && e > 0.1 * last) {
                return (done, e, 1e-10);
            }
            last = e;
        }
    }
    fn diffusion_operator(&self) -> &Diffusion {
        self.diffuse.get_or_init(|| Diffusion::new(&self.n, &self.main))
    }
    /// 1/size of the moments at each depth.
    fn scale(&self, x: &[f64]) -> Vec<f64> {
        let nc = self.main.lines.ncomp;
        let nm = self.n.nq * nc;
        let mut sc = vec![0.0; x.len()];
        for q in 0..self.n.nq {
            let s = (0..3).map(|k| x[q * nc + k].abs()).fold(0.0, f64::max);
            sc[q * nc..][..nc].fill(1.0 / s.max(1e-290));
        }
        for i in nm..x.len() {
            sc[i] = 1.0 / x[i].abs().max(1e-290);
        }
        sc
    }
    fn assemble(&self) -> Lu {
        let n = self.unknowns();
        let mut a = vec![0.0; n * n];
        let (mut e, mut o) = (vec![0.0; n], vec![0.0; n]);
        for k in 0..n {
            e[k] = 1.0;
            unsafe { self.formal(&e, false, &mut o, None) };
            e[k] = 0.0;
            for i in 0..n {
                a[i * n + k] = -o[i];
            }
            a[k * n + k] += 1.0;
        }
        // row equilibration is left to the pivoting: moments at one depth are of comparable size
        Lu::new(a, n)
    }
    fn unknowns(&self) -> usize {
        self.n.nq * self.main.lines.ncomp + if self.refl.is_some() { 2 * L * self.main.lines.chunks.len() } else { 0 }
    }
    /// Force the direct solution (tests, and warm starts from a frequency known to be hard).
    pub fn make_dense(&mut self) {
        self.dense = OnceLock::from(self.assemble());
    }
    pub fn dense(&self) -> bool {
        self.dense.get().is_some()
    }
    /// Even-parity intensities u = (I(k) + I(-k))/2 of the solution, [(2 chunk + mode) nq + node], lanes = lines.
    pub fn even_parity(&self) -> &[V] {
        &self.f.u
    }
    /// Largest |Lambda x + b - x| of the stored solution relative to the moments at the same depth.
    pub fn residual(&self) -> f64 {
        let mut r = vec![0.0; self.x.len()];
        unsafe { self.formal(&self.x, true, &mut r, None) };
        let sc = self.scale(&self.x);
        (0..r.len()).map(|i| ((r[i] - self.x[i]) * sc[i]).abs()).fold(0.0, f64::max)
    }

    fn field(&self) -> Field {
        let n = self.main.lines.chunks.len();
        let k = 2 * self.n.nq * n;
        Field { u: Vec::with_capacity(k), rho: Vec::with_capacity(k), face: Vec::with_capacity(n) }
    }

    /// Add this frequency (weight wnu) to the energy balance.
    pub fn accumulate(&self, wnu: f64, t: &mut Totals) {
        unsafe { self.balance(wnu, &self.f, None, t) }
    }

    /// Energy balance of the solution `f` (dq = None), or its variation for the solution variation `f`.
    ///
    /// c[k] = - int V_k' H dx with V_k = sum_{i <= k} Phi_i is the flux below node k. Since the weak form of
    /// the transfer equation holds for the test function V_k, on a segment [a, b] it equals
    ///   mu h(a) V(a) - mu h(b) V(b) + sum_q rho_q V(x_q),  rho = mass chi (u - S),
    /// identically in the discrete system. The second form is used where the line is transparent.
    ///
    /// The basis functions do not depend on the ray: everything is first summed over the rays, node by node.
    #[target_feature(enable = "avx2,fma")]
    fn balance(&self, wnu: f64, f: &Field, dq: Option<(&NodeDelta, &Delta<S>)>, t: &mut Totals) {
        let bas = Basis::get();
        let n = &self.n;
        let nq = n.nq;
        let ne = n.elems.len();
        let ng = t.c.len() / P;
        let zero = V::default();
        // transparent parts of the rays: w rho and w rho_0 at the nodes that belong to the element beginning there or
        // containing them, w mu h at the beginning of each global element
        let mut rho_t = vec![[zero; 2]; nq];
        let mut begin = vec![zero; ng];
        // the ends of the two half columns at the resonance: w rho - w mu h and what moves with it
        let (mut above, mut below) = ([zero; 2], [zero; 2]);
        // opaque parts: w mu h and w mu h_0 at the nodes of each element
        let mut h_o = vec![[zero; 2]; ne * NP];
        // w kappa (u - S), w dkappa (u_0 - S_0), w kappa (u_0 - S_0), w kappa, w dkappa
        let mut col = vec![[zero; 5]; nq];
        for (ic, ch) in self.main.lines.chunks.iter().enumerate() {
            let k2 = 2 * ic * nq;
            let (uc, u0) = (&f.u[k2..][..2 * nq], &self.f.u[k2..][..2 * nq]);
            let (w, wm) = (ch.w, ch.w * ch.mu);
            for j in 0..2 {
                let k0 = (2 * ch.col + j) * nq;
                let (rho, rho0) = (&f.rho[k2 + j * nq..][..nq], &self.f.rho[k2 + j * nq..][..nq]);
                let chi = &self.main.chi[k0..][..nq];
                let ka = n.split.unwrap_or(ne);
                let segs = [(0, ka, uc[j * nq], f.face[ic].hr[j]), (ka, ne, f.face[ic].hd[j], zero)];
                for (a, b, start, end) in segs {
                    let mut acc = start * wm;
                    let mut tau = 0.0f64;
                    let mut lo = a;
                    while lo < b {
                        // the local elements inside one global element
                        let g = n.elems[lo].g;
                        let mut hi = lo + 1;
                        while hi < b && n.elems[hi].g == g {
                            hi += 1;
                        }
                        if tau < TAU_MARCH {
                            if lo == a && a > 0 {
                                below[0] += acc;
                                below[1] += wm * self.f.face[ic].hd[j];
                            } else {
                                begin[g] += acc;
                            }
                            for i in n.elems[lo].i0..n.elems[hi - 1].i0 + P {
                                let r = w * rho[i];
                                rho_t[i][0] += r;
                                rho_t[i][1] = rho_t[i][1].fma(w, rho0[i]);
                                acc += r;
                                let x = chi[i].v();
                                tau += x.0[0].max(x.0[1]).max(x.0[2].max(x.0[3])) * n.mass[i];
                            }
                            if hi == b && b < ne {
                                // the segment ends at the resonance, inside this global element
                                let i = n.elems[hi - 1].i0 + P;
                                above[0] += w * rho[i] - wm * end;
                                above[1] += w * rho0[i] - wm * self.f.face[ic].hr[j];
                            }
                        } else {
                            for (ie, e) in n.elems[lo..hi].iter().enumerate() {
                                let o = &mut h_o[(lo + ie) * NP..][..NP];
                                let h = self.main.elem_flux(n, ch, j, e, uc, bas);
                                if let Some((d, dl)) = dq {
                                    let h0 = self.main.elem_flux(n, ch, j, e, u0, bas);
                                    for q in 0..NP {
                                        let h = h[q].fnma(h0[q], self.main.dln_stream(n, d, dl, k0, e.i0 + q));
                                        o[q][0] = o[q][0].fma(wm, h);
                                        o[q][1] = o[q][1].fma(wm, h0[q]);
                                    }
                                } else {
                                    for q in 0..NP {
                                        o[q][0] = o[q][0].fma(wm, h[q]);
                                    }
                                }
                            }
                        }
                        lo = hi;
                    }
                }
                let kap = &self.main.kap[k0..][..nq];
                let (uj, u0j) = (&uc[j * nq..][..nq], &u0[j * nq..][..nq]);
                if let Some((d, dl)) = dq {
                    let dkap = &dl.kap[k0..][..nq];
                    for i in 0..nq {
                        let (k, dk) = (w * kap[i].v(), w * dkap[i].v());
                        let u0 = u0j[i] - V::set(n.bh[i]);
                        let c = &mut col[i];
                        c[0] = c[0].fma(k, uj[i] - V::set(n.db[i] * d.t[i]));
                        c[1] = c[1].fma(dk, u0);
                        c[2] = c[2].fma(k, u0);
                        c[3] += k;
                        c[4] += dk;
                    }
                } else {
                    for i in 0..nq {
                        let k = w * kap[i].v();
                        let c = &mut col[i];
                        c[0] = c[0].fma(k, uj[i] - V::set(n.bh[i]));
                        c[3] += k;
                    }
                }
                t.h_top += wnu * (wm * uc[j * nq]).hsum();
            }
            if dq.is_none() {
                let ib = self.base_up(ic, &self.x, true);
                for j in 0..2 {
                    t.h_bot += wnu * (wm * (ib[j] - uc[j * nq + nq - 1])).hsum();
                }
            }
        }

        for (g, s) in begin.iter().enumerate() {
            let s = wnu * s.hsum();
            for k in 0..P {
                t.c[g * P + k] += s;
            }
        }
        // displacement of node i, 0 without a variation
        let shift = |i: usize| dq.map_or(0.0, |(d, _)| d.x[i]);
        for (ie, e) in n.elems.iter().enumerate() {
            let c: &mut [f64; P] = (&mut t.c[e.g * P..][..P]).try_into().unwrap();
            let mut end = |q: usize, s: [V; 2]| {
                let (s, x) = (wnu * s[0].hsum(), wnu * s[1].hsum() * shift(e.i0 + q));
                for k in 0..P {
                    c[k] += s * e.vphi[q][k] + x * e.dv[q][k];
                }
            };
            for q in 0..P {
                end(q, rho_t[e.i0 + q]);
            }
            if Some(ie) == n.split {
                end(0, below);
            }
            if Some(ie + 1) == n.split {
                end(P, above);
            }
            for q in 0..NP {
                let [h, h0] = h_o[ie * NP + q];
                let f = 0.5 * e.h * bas.w[q] * wnu;
                let (h, x) = (f * h.hsum(), f * h0.hsum() * shift(e.i0 + q));
                for k in 0..P {
                    c[k] -= h * e.dv[q][k] + x * e.d2v[q][k];
                }
            }
        }
        let col: Vec<[f64; 5]> = col.iter().map(|c| [c[0].hsum(), c[1].hsum(), c[2].hsum(), c[3].hsum(), c[4].hsum()]).collect();
        for (ie, e) in n.elems.iter().enumerate() {
            for q in 0..NP {
                let i = e.i0 + q;
                let s = wnu * 0.5 * e.h * bas.w[q] * n.m[i];
                let [a, da, k0, kap, dkap] = col[i];
                let (mut rd, mut em, mut rx, mut ex) = (a, kap * n.bh[i], 0.0, 0.0);
                if let Some((d, _)) = dq {
                    let y = d.lnh[ie] + d.x[i];
                    rd = a + da + y * k0;
                    em = kap * (n.db[i] * d.t[i] + n.bh[i] * y) + dkap * n.bh[i];
                    (rx, ex) = (k0 * d.x[i], kap * n.bh[i] * d.x[i]);
                }
                for k in 0..NP {
                    t.rd[e.g * P + k] += s * (e.phi[q][k] * rd + e.dphi[q][k] * rx);
                    t.em[e.g * P + k] += s * (e.phi[q][k] * em + e.dphi[q][k] * ex);
                }
            }
        }
    }

    /// Directional derivative of the energy balance for a temperature change dth (ln T at global nodes).
    pub fn jvp(&self, mesh: &Mesh, wnu: f64, dth: &[f64], tol: f64, t: &mut Totals) {
        unsafe { self.jvp_impl(mesh, wnu, dth, tol, t) }
    }

    #[target_feature(enable = "avx2,fma")]
    fn jvp_impl(&self, col_mesh: &Mesh, wnu: f64, dth: &[f64], tol: f64, t: &mut Totals) {
        let n = &self.n;
        let nq = n.nq;
        let nc = self.main.lines.ncomp;
        let dn = n.delta(col_mesh, dth);
        let dl = self.main.delta(n, &dn);
        let pl = self.refl.as_ref().map(|r| r.partner.delta(n, &dn));
        let dq = &dn.t;
        let dgrad: f64 = (0..NP).map(|k| self.base_elem_d[k] * dth[dth.len() - NP + k]).sum();
        let cx = self.coupled(&self.x);
        // constant part of the linearised system, kept per chunk
        let nch = self.main.lines.chunks.len();
        let mut b0 = vec![0.0; self.x.len()];
        let mut acc = vec![V::default(); nq * nc];
        let mut du = self.field();
        let mut b = vec![V::default(); 2 * nq];
        for ic in 0..nch {
            self.main.linear_rhs(n, ic, &cx, &dn, &dl, &mut b, &self.f.u[2 * ic * nq..][..2 * nq], Some(&mut du.rho));
            let ib = if self.diffusive {
                let ch = &self.main.lines.chunks[ic];
                let q = nq - 1;
                [0, 1].map(|j| {
                    let k = (2 * ch.col + j) * nq + q;
                    let chi = self.main.chi[k].v();
                    let g = self.grad_base;
                    let c = ch.mu / (chi * V::set(n.m[q]));
                    V::set(n.db[q] * dq[q])
                        + c * (V::set(n.d2b[q] * dq[q] * g + n.db[q] * dgrad)
                            - V::set(n.db[q] * g) * (dl.chi[k] / self.main.chi[k]).v())
                })
            } else if let Some(r) = &self.refl {
                [0, 1].map(|j| r.em[ic][j] * V::set(n.db[nq - 1] * dq[nq - 1]))
            } else {
                [V::set(n.db[nq - 1] * dq[nq - 1]); 2]
            };
            let js = self.main.interface_change(n, ic, &self.f.face[ic], dn.res);
            let fc = self.main.solve(n, ic, &mut b, ib, Some(&js));
            self.main.collision(n, ic, &b, &mut du.rho[2 * nq * ic..]);
            self.main.moments(n, ic, &b, &mut acc);
            // moments of the unperturbed field with perturbed mode vectors
            let ch = &self.main.lines.chunks[ic];
            let u0 = &self.f.u[2 * ic * nq..][..2 * nq];
            let w = ch.w * V::set(1.5);
            for j in 0..2 {
                let k = (2 * ch.col + j) * nq;
                for q in 0..nq {
                    let [p, m, z] = self.main.e[k + q];
                    let [dp, dm, dz] = dl.e[k + q];
                    let t = w * u0[j * nq + q];
                    let two = S::set(2.0);
                    let o = &mut acc[q * nc..(q + 1) * nc];
                    o[0] = o[0].fma(t, (two * p * dp).v());
                    o[1] = o[1].fma(t, (two * m * dm).v());
                    o[2] = o[2].fma(t, (two * z * dz).v());
                    if nc == 6 {
                        o[3] = o[3].fma(t * ch.y2, (p * dm + m * dp).v());
                        o[4] = o[4].fma(t * ch.y1, (p * dz + z * dp).v());
                        o[5] = o[5].fma(t * ch.y1, (m * dz + z * dm).v());
                    }
                }
            }
            du.u.extend_from_slice(&b);
            du.face.push(fc);
            if let Some(r) = &self.refl {
                // partner lines: only their source varies; intensities are not stored, so re-solve
                let mut pu = vec![V::default(); 2 * nq];
                let ib = V::set(n.bh[nq - 1]);
                r.partner.load(n, ic, &cx, true, &mut pu);
                let fc = r.partner.solve(n, ic, &mut pu, [ib; 2], None);
                let js = r.partner.interface_change(n, ic, &fc, dn.res);
                r.partner.linear_rhs(n, ic, &cx, &dn, pl.as_ref().unwrap(), &mut b, &pu, None);
                let dib = V::set(n.db[nq - 1] * dq[nq - 1]);
                r.partner.solve(n, ic, &mut b, [dib; 2], Some(&js));
                for j in 0..2 {
                    let d = V::set(2.0) * b[j * nq + nq - 1] - dib;
                    let o = &mut b0[nq * nc + (2 * ic + j) * L..][..L];
                    o.copy_from_slice(&d.0);
                }
            }
        }
        for i in 0..nq * nc {
            b0[i] = acc[i].hsum();
        }
        // couple through the scattering moments
        let mut dx = b0.clone();
        let sc = self.scale(&self.x);
        self.couple(&b0, &mut dx, &sc, self.tolerance(tol));
        let mut o = vec![0.0; dx.len()];
        let mut d2 = self.field();
        self.formal(&dx, false, &mut o, Some(&mut d2));
        du.u.iter_mut().zip(&d2.u).for_each(|(a, b)| *a += *b);
        du.rho.iter_mut().zip(&d2.rho).for_each(|(a, b)| *a += *b);
        du.face.iter_mut().zip(&d2.face).for_each(|(a, b)| *a = a.plus(b));
        self.balance(wnu, &du, Some((&dn, &dl)), t);
    }

    /// Explicit approximate Jacobian of (c, rd, em) of this frequency, used as a preconditioner: exact except for
    /// reflected partner lines and scattering feedback, which is truncated after `sweeps` Lambda steps.
    /// Column-major [column * n + row], n global nodes; `jc` for the fluxes c (row n - 1 is dH_top), `jr` for rd, `je` for em.
    #[allow(clippy::too_many_arguments)]
    pub fn jacobian(&self, mesh: &Mesh, wnu: f64, n_glob: usize, sweeps: usize, jc: &mut [f64], jr: &mut [f64], je: &mut [f64]) {
        assert!(jc.len() == n_glob * n_glob && jr.len() == n_glob * n_glob && je.len() == n_glob * n_glob, "jacobian: {} {} for n = {n_glob}", jc.len(), jr.len());
        unsafe { self.jacobian_impl(mesh, wnu, n_glob, sweeps, jc, jr, je) }
    }
    #[allow(clippy::too_many_arguments)]
    #[target_feature(enable = "avx2,fma")]
    fn jacobian_impl(&self, mesh: &Mesh, wnu: f64, ng: usize, sweeps: usize, jc: &mut [f64], jr: &mut [f64], je: &mut [f64]) {
        let bas = Basis::get();
        let n = &self.n;
        let nq = n.nq;
        let ne = n.elems.len();
        let nc = self.main.lines.ncomp;
        let nch = self.main.lines.chunks.len();
        let cx = self.coupled(&self.x);
        // per chunk, mode and node: source of a unit dlnT, flux term, row weights
        let mut a = vec![V::default(); 2 * nq * nch];
        let mut kw = a.clone();
        let mut fl = vec![[V::default(); NP]; 2 * ne * nch];
        let mut gw = fl.clone();
        let mut loc_r = vec![0.0; nq];
        let mut loc_e = vec![0.0; nq];
        let mut loc_c = vec![[0.0; NP]; ne];
        for ic in 0..nch {
            let ch = &self.main.lines.chunks[ic];
            for j in 0..2 {
                let k = (2 * ch.col + j) * nq;
                let k2 = (2 * ic + j) * nq;
                let u = &self.f.u[k2..k2 + nq];
                for q in 0..nq {
                    let [p, m, z] = self.main.e[k + q];
                    let [dp, dm, dz] = self.main.de[k + q];
                    let c = &cx[q];
                    let (kap, dkap) = (self.main.kap[k + q].v(), self.main.dkap[k + q].v());
                    let s = p * dp * S::set(2.0 * c[0]) + m * dm * S::set(2.0 * c[1]) + z * dz * S::set(2.0 * c[2]);
                    let mut v = s.v();
                    if nc == 6 {
                        v = v.fma(ch.y2, ((p * dm + m * dp) * S::set(c[3])).v());
                        v = v.fma(ch.y1, ((z * dp + p * dz) * S::set(c[4]) + (z * dm + m * dz) * S::set(c[5])).v());
                    }
                    v = v.fma(dkap, V::set(n.bh[q])).fma(kap, V::set(n.db[q])).fnma(self.main.dchi[k + q].v(), u[q]);
                    let ms = V::set(n.mass[q]);
                    a[k2 + q] = v * ms;
                    let w = ch.w * ms * V::set(wnu);
                    kw[k2 + q] = w * kap;
                    loc_r[q] += (w * (dkap * (u[q] - V::set(n.bh[q])) - kap * V::set(n.db[q]))).hsum();
                    loc_e[q] += (w * (dkap * V::set(n.bh[q]) + kap * V::set(n.db[q]))).hsum();
                }
                let k3 = (2 * ic + j) * ne;
                for (ie, e) in n.elems.iter().enumerate() {
                    let h = self.main.elem_flux(n, ch, j, e, &self.f.u[2 * ic * nq..][..2 * nq], bas);
                    for q in 0..NP {
                        let i = e.i0 + q;
                        let den = V::set(1.0) / (self.main.chi[k + i].v() * V::set(n.m[i]) + V::set(FLOOR));
                        let dln = self.main.dchi[k + i].v() * V::set(n.m[i]) * den;
                        fl[k3 + ie][q] = h[q] * ch.mu * dln * V::set(bas.w[q]);
                        // weight of (D u)_q in the frequency-integrated flux through node q
                        let w = ch.w * ch.mu * V::set(wnu * bas.w[q]);
                        gw[k3 + ie][q] = w * ch.mu * den;
                        loc_c[ie][q] += (w * h[q] * dln).hsum() * 0.5 * e.h;
                    }
                }
            }
        }
        // local elements of each global element
        let mut span = vec![(usize::MAX, 0usize); (ng - 1) / P];
        for (ie, e) in n.elems.iter().enumerate() {
            span[e.g].0 = span[e.g].0.min(ie);
            span[e.g].1 = ie + 1;
        }
        let ends = |ie: usize| ie + 1 == ne || Some(ie + 1) == n.split;
        let mut b = vec![V::default(); 2 * nq];
        let mut tot = vec![V::default(); 2 * nq * nch];
        let mut acc = vec![V::default(); nq * nc];
        let mut cs = vec![[0.0; 6]; nq];
        let q0 = nq - 1;
        for kc in 0..ng {
            if let (Some(_), Some(r)) = (n.split, n.res) {
                let (g, _) = mesh.locate(r.x);
                if kc >= g * P && kc <= g * P + P {
                    // columns that move the resonance: exact derivative
                    let mut d = vec![0.0; ng];
                    d[kc] = 1.0;
                    let mut t = Totals::new(ng);
                    self.jvp_impl(mesh, wnu, &d, 3e-2, &mut t);
                    for i in 0..ng {
                        jc[kc * ng + i] += if i + 1 < ng { t.c[i] } else { t.h_top };
                        jr[kc * ng + i] += t.rd[i];
                        je[kc * ng + i] += t.em[i];
                    }
                    continue;
                }
            }
            // support of Phi_kc: (global element, local index)
            let mut sup = [(usize::MAX, 0); 2];
            if kc / P < span.len() {
                sup[0] = (kc / P, kc % P);
            }
            if kc % P == 0 && kc > 0 {
                sup[1] = (kc / P - 1, P);
            }
            acc.fill(V::default());
            for ic in 0..nch {
                let ch = &self.main.lines.chunks[ic];
                b.fill(V::default());
                for &(g, kl) in &sup {
                    if g == usize::MAX {
                        continue;
                    }
                    for ie in span[g].0..span[g].1 {
                        let e = &n.elems[ie];
                        for j in 0..2 {
                            let o = j * nq + e.i0;
                            let k2 = (2 * ic + j) * nq + e.i0;
                            let f = &fl[(2 * ic + j) * ne + ie];
                            for q in 0..NP {
                                let dq = V::set(e.phi[q][kl]);
                                if q < P || ends(ie) {
                                    // a vertex between two global elements is met once with q = 0
                                    b[o + q] = b[o + q].fma(a[k2 + q], dq);
                                }
                                let t = f[q] * dq;
                                for r in 0..NP {
                                    b[o + r] = b[o + r].fma(V::set(bas.d[q][r]), t);
                                }
                            }
                        }
                    }
                }
                let mut ib = [V::default(); 2];
                if kc + NP >= ng {
                    let kl = kc + NP - ng;
                    let (dq, dgrad) = (if kl == P { 1.0 } else { 0.0 }, self.base_elem_d[kl]);
                    for j in 0..2 {
                        let k = (2 * ch.col + j) * nq + q0;
                        let mut v = V::set(n.db[q0] * dq);
                        if self.diffusive {
                            let chi = self.main.chi[k].v();
                            let g = self.grad_base;
                            let t = V::set((n.d2b[q0] * dq * g) + n.db[q0] * dgrad) - V::set(n.db[q0] * g * dq) * (self.main.dchi[k].v() / chi);
                            v = v.fma(ch.mu / (chi * V::set(n.m[q0])), t);
                        } else if let Some(r) = &self.refl {
                            v = v * r.em[ic][j];
                        }
                        ib[j] = v;
                    }
                }
                self.main.solve(n, ic, &mut b, ib, None);
                self.main.moments(n, ic, &b, &mut acc);
                tot[2 * nq * ic..2 * nq * (ic + 1)].copy_from_slice(&b);
            }
            for _ in 0..sweeps {
                for q in 0..nq {
                    for k in 0..nc {
                        cs[q][k] = n.sc[q][k] * acc[q * nc + k].hsum();
                    }
                }
                acc.fill(V::default());
                for ic in 0..nch {
                    self.main.load(n, ic, &cs, false, &mut b);
                    self.main.solve(n, ic, &mut b, [V::default(); 2], None);
                    self.main.moments(n, ic, &b, &mut acc);
                    let t = &mut tot[2 * nq * ic..2 * nq * (ic + 1)];
                    for i in 0..2 * nq {
                        t[i] += b[i];
                    }
                }
            }
            // rows
            let mut top = 0.0;
            for ic in 0..nch {
                let ch = &self.main.lines.chunks[ic];
                for j in 0..2 {
                    let u = &tot[(2 * ic + j) * nq..][..nq];
                    let kw = &kw[(2 * ic + j) * nq..][..nq];
                    top += (ch.w * ch.mu * u[0]).hsum() * wnu;
                    for ie in 0..ne {
                        let e = &n.elems[ie];
                        let gw = &gw[(2 * ic + j) * ne + ie];
                        let v = &u[e.i0..e.i0 + NP];
                        for q in 0..NP {
                            let mut d = V::default();
                            for i in 0..NP {
                                d = d.fma(V::set(bas.d[q][i]), v[i]);
                            }
                            let f = (d * gw[q]).hsum();
                            for r in 0..P {
                                jc[kc * ng + e.g * P + r] -= e.dv[q][r] * f;
                            }
                            if q < P || ends(ie) {
                                let f = (kw[e.i0 + q] * v[q]).hsum();
                                for r in 0..NP {
                                    jr[kc * ng + e.g * P + r] += e.phi[q][r] * f;
                                }
                            }
                        }
                    }
                }
            }
            jc[kc * ng + ng - 1] += top;
            for &(g, kl) in &sup {
                if g == usize::MAX {
                    continue;
                }
                for ie in span[g].0..span[g].1 {
                    let e = &n.elems[ie];
                    for q in 0..NP {
                        let dq = e.phi[q][kl];
                        for r in 0..P {
                            jc[kc * ng + e.g * P + r] += e.dv[q][r] * dq * loc_c[ie][q];
                        }
                        if q < P || ends(ie) {
                            for r in 0..NP {
                                jr[kc * ng + e.g * P + r] += e.phi[q][r] * dq * loc_r[e.i0 + q];
                                je[kc * ng + e.g * P + r] += e.phi[q][r] * dq * loc_e[e.i0 + q];
                            }
                        }
                    }
                }
            }
        }
    }

    /// Emergent [X, O] intensities along arbitrary rays (mu, phi) from the converged source.
    pub fn emergent(&self, col: &Column, dirs: &[(f64, f64)], theta_bn: f64, base: Option<&dyn LowerBoundary>) -> Vec<[f64; 2]> {
        assert!(dirs.iter().all(|d| d.0 > 0.0 && d.0 <= 1.0 && d.1.is_finite()), "emergent: directions must have 0 < mu <= 1: {dirs:?}");
        assert!(base.is_none() == self.diffusive, "emergent: the lower boundary is not the one the system was solved with");
        unsafe { self.emergent_impl(col, dirs, theta_bn, base) }
    }
    #[target_feature(enable = "avx2,fma")]
    fn emergent_impl(&self, col: &Column, dirs: &[(f64, f64)], theta_bn: f64, base: Option<&dyn LowerBoundary>) -> Vec<[f64; 2]> {
        let n = &self.n;
        let nq = n.nq;
        let resp = n.responses(col);
        let x1 = [self.x1.clone(), vec![], vec![]];
        let system = |dirs: &[(f64, f64)]| LineSys::new(n, &resp, col, LineSet::<V>::rays(dirs, theta_bn, self.main.lines.ncomp), Some(&x1)).0;
        let sys = system(dirs);
        let cx = self.coupled(&self.x);
        let mut out = vec![];
        let mut b = vec![V::default(); 2 * nq];
        let q = nq - 1;
        // downward base intensity along the specular partners
        let base = base.filter(|b| !b.black());
        let mut down: Vec<[f64; 2]> = vec![];
        if base.is_some() {
            let partners: Vec<(f64, f64)> = dirs.iter().map(|&(mu, phi)| (mu, phi + PI)).collect();
            let ps = system(&partners);
            let ib = V::set(n.bh[q]);
            for ic in 0..ps.lines.chunks.len() {
                ps.load(n, ic, &cx, true, &mut b);
                ps.solve(n, ic, &mut b, [ib; 2], None);
                let d = [0, 1].map(|j| V::set(2.0) * b[j * nq + q] - ib);
                down.extend((0..L).map(|i| [d[0].0[i], d[1].0[i]]));
            }
        }
        let t = col.theta[col.mesh.n_nodes() - 1].exp();
        for ic in 0..sys.lines.chunks.len() {
            let ch = &sys.lines.chunks[ic];
            let mut ib = [0, 1].map(|j| {
                let chi = sys.chi[(2 * ch.col + j) * nq + q];
                if self.diffusive { self.diffusion(chi, ch.mu) } else { V::set(n.bh[q]) }
            });
            if let Some(s) = base {
                for i in 0..L {
                    let k = (ic * L + i).min(dirs.len() - 1);
                    let r = s.optics(n.nu, t, dirs[k].0, dirs[k].1, theta_bn).r;
                    for j in 0..2 {
                        ib[j].0[i] = r[j][0] * down[k][0] + r[j][1] * down[k][1] + (1.0 - r[j][0] - r[j][1]) * n.bh[q];
                    }
                }
            }
            sys.load(n, ic, &cx, true, &mut b);
            sys.solve(n, ic, &mut b, ib, None);
            for i in 0..L {
                if out.len() < dirs.len() {
                    let y = [2.0 * b[0].0[i], 2.0 * b[nq].0[i]];
                    out.push(match &n.res_above {
                        Some(r) => r.mix(sys.lines.cols[ch.col].0[i], ch.mu.0[i], n.opts.conversion, y),
                        None => y,
                    });
                }
            }
        }
        out
    }
}

impl<S: Num> LineSys<S> {
    /// Right-hand side of the linearised transfer equation of one chunk for node changes dq of ln T.
    #[target_feature(enable = "avx2,fma")]
    #[allow(clippy::too_many_arguments)]
    fn linear_rhs(&self, n: &Nodes, ic: usize, cx: &[[f64; 6]], d: &NodeDelta, dl: &Delta<S>, b: &mut [V], u: &[V], mut keep: Option<&mut Vec<V>>) {
        let bas = Basis::get();
        let nq = n.nq;
        let ch = &self.lines.chunks[ic];
        let six = self.lines.ncomp == 6;
        for j in 0..2 {
            let k = (2 * ch.col + j) * nq;
            for q in 0..nq {
                let [p, m, z] = self.e[k + q];
                let [dp, dm, dz] = dl.e[k + q];
                let c = &cx[q];
                let two = S::set(2.0);
                let s = dl.kap[k + q] * S::set(n.bh[q])
                    + self.kap[k + q] * S::set(n.db[q] * d.t[q])
                    + two * (p * dp * S::set(c[0]) + m * dm * S::set(c[1]) + z * dz * S::set(c[2]));
                let mut v = s.v();
                if six {
                    v = v.fma(ch.y2, ((p * dm + m * dp) * S::set(c[3])).v());
                    v = v.fma(ch.y1, ((z * dp + p * dz) * S::set(c[4]) + (z * dm + m * dz) * S::set(c[5])).v());
                }
                let uq = u[j * nq + q];
                v = v.fnma(dl.chi[k + q].v(), uq) * V::set(n.mass[q]);
                if d.mass[q] != 0.0 {
                    let g = self.source(n, ic, j, q, c).fnma(self.chi[k + q].v(), uq);
                    v = v.fma(g, V::set(d.mass[q]));
                }
                b[j * nq + q] = v;
            }
            if let Some(k) = keep.as_mut() {
                k.extend_from_slice(&b[j * nq..(j + 1) * nq]);
            }
            // - delta K u : element fluxes scaled by d ln (chi m h)
            for (ie, e) in n.elems.iter().enumerate() {
                let h = self.elem_flux(n, ch, j, e, u, bas);
                for q in 0..NP {
                    let i = e.i0 + q;
                    let f = h[q] * ch.mu * (self.dln_stream(n, d, dl, k, i) + V::set(d.lnh[ie])) * V::set(bas.w[q]);
                    for r in 0..NP {
                        b[j * nq + e.i0 + r] = b[j * nq + e.i0 + r].fma(V::set(bas.d[q][r]), f);
                    }
                }
            }
        }
    }

    /// chi S of mode j at node q (S includes the thermal part)
    #[inline(always)]
    fn source(&self, n: &Nodes, ic: usize, j: usize, q: usize, c: &[f64; 6]) -> V {
        let ch = &self.lines.chunks[ic];
        let k = (2 * ch.col + j) * n.nq + q;
        let [p, m, z] = self.e[k];
        let s = p * p * S::set(c[0]) + m * m * S::set(c[1]) + z * z * S::set(c[2]) + self.kap[k] * S::set(n.bh[q]);
        let mut v = s.v();
        if self.lines.ncomp == 6 {
            v = v.fma(ch.y2, (p * m * S::set(c[3])).v());
            v = v.fma(ch.y1, (z * (p * S::set(c[4]) + m * S::set(c[5]))).v());
        }
        v
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::medium::IonisedStub;

    /// Our gamma_res comes from the local wave operator; VAL06 eqs. 3 and 4 (rt.adiabatic-energy-val, rt.pjump-val)
    /// give it for eps ~ 1 and |g| << 1. Points: refs/van_adelsberg_lai_2006_magnetic_atm.tex, caption of fig. 5, "For
    /// $E=0.35$ keV: $H_{\rho}=0.69$ cm, $E<E_{ad}$, and $P_{\rm jump}=1.0$" and so on, at 1e14 G and theta_kB =
    /// pi/4. An isothermal layer has the density scale height 2 k T/(m_p g mu) along the ray.
    /// The printed 0.65 at 0.65 keV does not follow from their eq. 3: the proton line is at 0.63 keV, and the factor
    /// |1 - (E_Bi/E)^2| = 0.06 makes P_jump 0.002. It is shown but not asserted.
    #[test]
    fn jump_probability_follows_val06() {
        let (b, g) = (1e14, 2.4e14);
        let med = IonisedStub::new(b, true);
        let v = med.vacuum();
        let c = std::f64::consts::FRAC_1_SQRT_2;
        for (e, h, printed) in [(0.35, 0.69, Some(1.0)), (0.65, 0.78, None), (2.72, 0.98, Some(0.15)), (1.2, 0.8, None), (2.0, 0.9, None), (4.0, 1.1, None)] {
            let t: f64 = h * c * MP * g / (2.0 * KB);
            let mesh = Mesh::uniform(1e-7, 1e4, 26);
            let th = vec![t.ln(); mesh.nodes().len()];
            let col = Column::new(&med, g, &mesh, &th);
            let (nodes, _) = Nodes::build(&col, e * KEV / H, MeshOptions::default());
            let r = nodes.res.expect("resonance inside the column");
            let got = r.pjump(c, c, Conversion::Partial);
            // f_B = [3 delta/(q + m)]^(1/2), refs/van_adelsberg_lai_2006_magnetic_atm.tex eq. 2
            let f_b = (3.0 * ALPHA_F / (45.0 * PI) * (b / B_Q).powi(2) / (v.q + v.m)).sqrt();
            let ebi = H / KEV * E * b / (2.0 * PI * MP * C);
            // coefficient of eq. 3 from the constants: truth/analysis/vacuum_resonance.md "2.5528429467"; printed 2.52
            let ead = 2.5528429467 * (f_b * (1.0 - (ebi / e) * (ebi / e)).abs()).powf(2.0 / 3.0) * h.powf(-1.0 / 3.0);
            let want = (-0.5 * PI * (e / ead).powi(3)).exp();
            println!("E {e} keV, H_rho {h} cm: P_jump expected {want:.4} (VAL06 eqs. 3-4 with the exact coefficient; printed {printed:?}), computed {got:.4}, tol 1e-3");
            assert!((got - want).abs() < 1e-3);
            assert!(printed.is_none_or(|p| (got - p).abs() < 0.02), "printed");
        }
    }
}
