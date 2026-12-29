//! Ionisation equilibrium and equation of state of hydrogen atoms, protons and
//! electrons in a quantising field.
//!
//! Truth: `eos.saha-moving-atoms`, `eos.occupation-probability`,
//! `eos.coulomb-linear-response`, `eos.ideal-landau-gas`.
//!
//! One free energy per volume, in kT:
//! `n_e (eta - P_e) + n_e (ln(n_e A lambda_p) - ln Z_p - 1) + n_H (ln(n_H lambda_H/Z_H) - 1) + n_e f_C(n_e, T)`
//! with `A = 2 pi a_m^2`. The atomic partition sum `Z_H(n_0, T)` runs over every
//! state at every pseudomomentum of [`Atoms`]. All else follows by differentiation.

use crate::atoms::{Atoms, KT_HIGH};
use crate::constants::*;
use crate::coulomb::{Excess, Fx, G_RANGE, KT_RANGE};
use crate::dual::{D2, Real};
use crate::eos::{Eos, SPIN_P, transverse};
use crate::special::gauss_legendre;
use std::f64::consts::PI;
use std::sync::OnceLock;

/// Ground-Landau-level electron gas of any degeneracy.
#[derive(Clone, Copy, Debug)]
pub struct Gas {
    /// `mu/kT`.
    pub eta: f64,
    /// `d eta/d ln n` at fixed T.
    pub deta: f64,
    /// `P/(n kT)`, twice the energy per particle.
    pub p: f64,
}
/// Solve `F(eta) = x = n lambda 2 pi a_m^2` for the one-dimensional Fermi gas.
pub fn electron_gas(x: f64) -> Gas {
    assert!(x > 0.0 && x < 50.0, "electron_gas: n lambda 2 pi a_m^2 = {x}");
    static GL: OnceLock<(Vec<f64>, Vec<f64>)> = OnceLock::new();
    let (gx, gw) = GL.get_or_init(|| gauss_legendre(24));
    // Integrals over y = p/sqrt(2 m kT) of f, f(1-f) and y^2 f.
    let int = |eta: f64| {
        let mut o = [0.0; 3];
        let mut seg = |a: f64, b: f64| {
            for (x, w) in gx.iter().zip(gw) {
                let y = 0.5 * (a + b) + 0.5 * (b - a) * x;
                let d = 1.0 / ((y * y - eta).exp() + 1.0);
                let w = w * (b - a) / PI.sqrt();
                o[0] += w * d;
                o[1] += w * d * (1.0 - d);
                o[2] += w * y * y * d;
            }
        };
        // Cuts at fixed distances in energy from the Fermi level.
        let cut = [-1e9, -40.0, -12.0, -4.0, 0.0, 4.0, 14.0, 42.0].map(|e| (eta.max(0.0) + e).max(0.0).sqrt());
        for c in cut.windows(2).filter(|c| c[1] > c[0]) {
            seg(c[0], c[1]);
        }
        o
    };
    let mut eta = if x < 1.0 { (x * (1.0 + x * 0.5f64.sqrt())).ln() } else { (0.5 * PI.sqrt() * x).powi(2) };
    let mut last = f64::INFINITY;
    for _ in 0..60 {
        let [f, df, _] = int(eta);
        // Newton on ln F, which is concave and nearly linear when dilute.
        let d = (x / f).ln() * f / df;
        eta += d.clamp(-3.0, 3.0);
        if d.abs() < 1e-14 * (1.0 + eta.abs()) || (d.abs() < 1e-9 && d.abs() >= last) {
            let [f, df, e] = int(eta);
            return Gas { eta, deta: f / df, p: 2.0 * e / f };
        }
        last = d.abs();
    }
    panic!("electron_gas: no convergence at x = {x}, eta = {eta}");
}

/// `(4 pi/3) R^3`, `R = 3/chi`: a proton at distance `R` lowers the potential
/// saddle to the shifted level, so a state survives if this volume is empty.
pub fn perturbed_volume(chi: f64) -> f64 {
    4.0 * PI / 3.0 * (3.0 / chi).powi(3)
}

/// One state of one cell in the partition sum.
#[derive(Clone, Copy, Debug)]
struct Term {
    /// Energy above the lowest state, half its variation across the cell.
    e: f64,
    dh: f64,
    chi: f64,
    vol: f64,
    /// `K dK/(2 pi)` at the four quadrature points.
    g: [f64; 4],
}
const GX: [f64; 4] = [-0.861_136_311_594_052_6, -0.339_981_043_584_856_3, 0.339_981_043_584_856_3, 0.861_136_311_594_052_6];
const GW: [f64; 4] = [0.347_854_845_137_453_8, 0.652_145_154_862_546_2, 0.652_145_154_862_546_2, 0.347_854_845_137_453_8];

/// Ionisation balance at one field strength.
#[derive(Clone, Debug)]
pub struct Saha {
    b: f64,
    /// `2 pi a_m^2`, a0^2.
    area: f64,
    e_ref: f64,
    terms: Vec<Term>,
    /// Highest temperature at which the tabulated proton levels suffice, K.
    pub t_max: f64,
}

/// Partition sum over the atoms of [`Saha`] and its moments, with derivatives.
struct Internal {
    z: D2,
    /// Mean of `E - E_ref - T d ln w/d T` in Hartree, mean perturbed volume in a0^3.
    e: D2,
    vol: D2,
}

/// Solution at one state.
#[derive(Clone, Debug)]
pub struct Balance {
    pub eos: Eos,
    /// Atoms, 1/cm^3.
    pub n_h: D2,
    /// Pairs per unit of the bare Boltzmann sum [`Saha::boltzmann`], 1/cm^3.
    pub activity: D2,
    /// Coulomb part of `ln(n_pair/(n_e n_p))`: the plasma screens the attraction and
    /// makes a close pair of a proton and an electron rarer, bound or not.
    pub ln_pair: D2,
}

fn hartree(t: f64) -> f64 {
    KB * t / (2.0 * RY)
}

impl Saha {
    pub fn new(a: &Atoms, b: f64) -> Saha {
        let e_ref = a.cells[0].levels.iter().map(|l| l.e).fold(f64::INFINITY, f64::min);
        let terms = a
            .cells
            .iter()
            .flat_map(|c| {
                let h = 0.5 * (c.k[1] - c.k[0]);
                let g: [f64; 4] = std::array::from_fn(|i| GW[i] * h * (c.mid + h * GX[i]) / (2.0 * PI));
                c.levels.iter().map(move |l| Term { e: l.e - e_ref, dh: l.de * h, chi: l.chi, vol: perturbed_volume(l.chi), g })
            })
            .collect();
        let t_max = a.pairs.kt[1] * 2.0 * RY / KB;
        assert!(a.pairs.kt[1] <= KT_HIGH);
        Saha { b, area: 2.0 * PI / a.gamma, e_ref, terms, t_max }
    }

    /// Share of every state among all atoms, in the order of the cells and levels of
    /// [`Atoms`]: Boltzmann factor, phase space and occupation probability.
    pub fn shares(&self, rho: f64, t: f64) -> Vec<f64> {
        let (beta, n0) = (1.0 / hartree(t), rho / MH * A0.powi(3));
        let w: Vec<f64> = self.terms.iter().map(|s| s.weight(beta, n0).0.v).collect();
        let z: f64 = w.iter().sum();
        w.iter().map(|w| w / z).collect()
    }
    /// `K dK/(2 pi) exp(-(E - E_0)/kT)` of every state: all electrons that move as this
    /// state prescribes. For a photon it does not matter which of them the
    /// thermodynamics counts as bound, nor whether a third particle has merged the
    /// state with its neighbours in energy.
    pub fn boltzmann(&self, t: f64) -> Vec<f64> {
        let beta = 1.0 / hartree(t);
        self.terms.iter().map(|s| (0..4).map(|i| s.g[i] * (-beta * (s.e + s.dh * GX[i])).exp()).sum()).collect()
    }
    pub fn len(&self) -> usize {
        self.terms.len()
    }
    pub fn is_empty(&self) -> bool {
        self.terms.is_empty()
    }

    fn internal(&self, beta: f64, n0: f64) -> Internal {
        let (mut z, mut e, mut vol) = (D2::default(), D2::default(), D2::default());
        for s in &self.terms {
            let (w, u) = s.weight(beta, n0);
            z = z + w;
            e = e + u;
            vol = vol + w.scale(s.vol);
        }
        Internal { z, e: e / z, vol: vol / z }
    }

    /// Equilibrium at `rho` (g/cm^3) and `t` (K). `Err` outside the domain of the
    /// theory: free electrons too strongly coupled, several equilibria, or an
    /// unstable gas.
    pub fn balance(&self, rho: f64, t: f64) -> Result<Balance, String> {
        let kt = hartree(t);
        if !(KT_RANGE[0]..=KT_RANGE[1]).contains(&kt) || t > self.t_max {
            return Err(format!("Saha: T = {t} K outside [{:.3e}, {:.3e}]", KT_RANGE[0] * 2.0 * RY / KB, self.t_max.min(KT_RANGE[1] * 2.0 * RY / KB)));
        }
        let at = format!("Saha: B = {} G, rho = {rho} g/cm^3, T = {t} K", self.b);
        let v0 = A0.powi(3);
        let n0 = rho / MH * v0;
        let (mp, mh) = (1.0 / ME_MP, 1.0 / ME_MP + 1.0);
        let lam = |m: f64| (2.0 * PI / (m * kt)).sqrt();
        let zp = HBAR * omega_cp(self.b) / (KB * t);
        let i = self.internal(1.0 / kt, n0);
        let ex = Excess::get();
        // ln T as a dual number and the logarithms that need it.
        let lt = |x: f64, p: f64| D2 { v: x, r: 0.0, t: p };
        let le = lt((lam(1.0) * self.area).ln(), -0.5);
        let lp = lt((lam(mp) * self.area).ln(), -0.5);
        let lh = lt(lam(mh).ln(), -0.5);
        // Protons: Landau levels and spin. Atoms: the Landau part is inside Z_H.
        let (sp, ep, dep) = transverse(zp, SPIN_P);
        let q = zp / zp.exp_m1();
        let ln_zp = D2 { v: sp, r: 0.0, t: ep };
        let ln_spin = D2 { v: sp + (-(-zp).exp_m1()).ln(), r: 0.0, t: ep - q };
        let e_zp = D2 { v: ep, r: 0.0, t: dep };
        // d/dlnT of zeta/(e^zeta - 1) = -zeta d/dzeta
        let e_spin = D2 { v: ep - q, r: 0.0, t: dep + q - q * q * zp.exp() };
        let e_ref = D2 { v: self.e_ref / kt, r: 0.0, t: -self.e_ref / kt };
        // n_H = n_e exp(eta + l0 + f + f_n)
        let l0 = lp + i.z.ln() + ln_spin - ln_zp - lh - e_ref;
        let atoms = |l: f64| -> (f64, Gas, Fx) {
            let g = electron_gas((l + le.v).exp());
            let f = ex.eval(l.exp(), kt);
            ((l + g.eta + l0.v + f.f + f.n).exp(), g, f)
        };
        let r = |l: f64| ((l.exp() + atoms(l).0) / n0).ln();
        let top = (3.0 / (4.0 * PI) * (G_RANGE[1] * 0.999_999 * kt).powi(3)).min(45.0 / le.v.exp());
        let floor = 3.0 / (4.0 * PI) * (G_RANGE[0] * 1.000_001 * kt).powi(3);
        let (lo, hi) = (floor.ln(), top.min(n0).ln());
        if lo >= hi || r(lo) > 0.0 {
            return Err(format!("{at}: free density below {:.1e} cm^-3, the edge of the Coulomb table", floor / v0));
        }
        // Scan for sign changes: more than one is a phase transition.
        const STEPS: usize = 24;
        let (mut a, mut ra, mut found) = (lo, r(lo), None);
        for k in 1..=STEPS {
            let b = lo + (hi - lo) * k as f64 / STEPS as f64;
            let rb = r(b);
            if (ra <= 0.0) != (rb <= 0.0) {
                if found.is_some() {
                    return Err(format!("{at}: several ionisation equilibria, a plasma phase transition"));
                }
                found = Some([(a, ra), (b, rb)]);
            }
            (a, ra) = (b, rb);
        }
        let Some([(mut a, mut ra), (mut b, mut rb)]) = found else {
            return Err(format!("{at}: free electrons beyond coupling {}, the edge of the Coulomb table", G_RANGE[1]));
        };
        // Illinois false position.
        let mut l = 0.5 * (a + b);
        for _ in 0..100 {
            l = (a * rb - b * ra) / (rb - ra);
            let y = r(l);
            if y.abs() < 1e-14 || (b - a).abs() < 4e-16 * l.abs() {
                break;
            }
            if (y > 0.0) == (rb > 0.0) {
                (b, rb) = (l, y);
                ra *= 0.5;
            } else {
                (a, ra) = (l, y);
                rb *= 0.5;
            }
        }
        let (nh, g, f) = atoms(l);
        let ne = l.exp();
        if (ne + nh - n0).abs() > 1e-11 * n0 {
            return Err(format!("{at}: root finder left a residual {:.1e}", (ne + nh) / n0 - 1.0));
        }
        // ln n_e(rho, T): differentiate n_e + n_H = n_0 implicitly.
        let slope = 1.0 + g.deta + f.n + f.nn;
        let part = [l0.r, l0.t + g.deta * le.t + f.t + f.nt];
        let ln_ne = D2 { v: l, r: (n0 - nh * part[0]) / (ne + nh * slope), t: -nh * part[1] / (ne + nh * slope) };
        let ne = ln_ne.exp();
        let x = ln_ne + le;
        let along = |v: f64, n: f64, t: f64| D2 { v, r: n * ln_ne.r, t: n * ln_ne.t + t };
        let eta = D2 { v: g.eta, r: g.deta * x.r, t: g.deta * x.t };
        let pe = D2 { v: g.p, r: (g.deta - g.p) * x.r, t: (g.deta - g.p) * x.t };
        let (fc, fn_, ft) = (along(f.f, f.n, f.t), along(f.n, f.nn, f.nt), along(f.t, f.nt, f.tt));
        let nh = (ln_ne + eta + l0 + fc + fn_).exp();
        let n0 = D2 { v: n0, r: n0, t: 0.0 };
        let ei = i.e.scale(1.0 / kt);
        let ei = D2 { t: ei.t - ei.v, ..ei } + e_ref;
        // In kT per a0^3.
        let p = ne * (pe + fn_).shift(1.0) + nh * (n0 * i.vol).shift(1.0);
        let u = ne * (pe.scale(0.5) + e_zp - ft).shift(0.5) + nh * (e_spin + ei).shift(0.5);
        let free = ne * (eta - pe + ln_ne + lp - ln_zp + fc).shift(-1.0)
            + nh * (nh.ln() + lh - i.z.ln() + e_ref - ln_spin).shift(-1.0);
        let kt_v = D2 { v: KB * t / v0, r: 0.0, t: KB * t / v0 };
        let per_g = D2 { v: 1.0 / rho, r: -1.0 / rho, t: 0.0 };
        let eos = Eos {
            p: p * kt_v,
            n_e: ne.scale(1.0 / v0),
            x_ion: ne / n0,
            u: u * kt_v * per_g,
            s: (u - free) * per_g.scale(KB / v0),
        };
        if !(eos.p.v > 0.0 && eos.p.r > 0.0 && eos.u.t > 0.0) {
            return Err(format!("{at}: unstable, P = {:.3e}, dP/dln rho = {:.3e}, du/dln T = {:.3e}", eos.p.v, eos.p.r, eos.u.t));
        }
        Ok(Balance { eos, n_h: nh.scale(1.0 / v0), activity: (nh / i.z).scale(1.0 / v0), ln_pair: fc + fn_ })
    }
}

impl Term {
    /// Weight and weight times energy (`-d ln/d beta`), Hartree.
    #[inline]
    fn weight(&self, beta: f64, n0: f64) -> (D2, D2) {
        let x = beta * self.chi;
        let ex = (-x).exp();
        // Planck-Larkin factor, its logarithmic slope in beta and the slope of that.
        let bound = -(-x).exp_m1() - x * ex;
        let d = x * x * ex / bound;
        let dd = d * (2.0 - x - d);
        let occ = (-n0 * self.vol).exp();
        let (mut m0, mut m1, mut m2) = (0.0, 0.0, 0.0);
        for i in 0..4 {
            let e = self.e + self.dh * GX[i];
            let f = self.g[i] * (-beta * e).exp();
            m0 += f;
            m1 += f * e;
            m2 += f * e * e;
        }
        let (w, r) = (bound * occ, -n0 * self.vol);
        let v = w * m0;
        // u = -dv/dbeta
        let u = w * (m1 - m0 * d / beta);
        let du = -w * (m2 - 2.0 * m1 * d / beta + m0 * (d * d - d + dd) / (beta * beta));
        (D2 { v, r: r * v, t: beta * u }, D2 { v: u, r: r * u, t: -beta * du })
    }
}
