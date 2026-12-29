//! Partially ionised hydrogen (lane micro, `Matter::Partial`) as the medium of
//! lane atm's transfer code. Free particles come from `IonisedMicro` at the
//! electron density of the ionisation equilibrium; bound absorption, Rayleigh
//! scattering and the bound electrons' share of the dielectric tensor come from
//! `ns_micro::Line` (opacity.two-fluid-response, pipeline.mode-opacities).
//!
//! One equilibrium costs lane micro a millisecond and the transfer asks for new
//! depths at every frequency, so the equilibrium is solved once on a grid in
//! (ln rho, ln T), every photon frequency is evaluated on that grid, and both are
//! interpolated with cubic splines (error: `table_equals_the_exact_equilibrium`).
//! They must be splines: a kink in the slope of the opacity stops Newton's method
//! in the energy balance of the transparent layers.
//!
//! Lane micro computes the equilibrium for 1.8e5 K <= T <= t_max(B). The outermost
//! layers of an atmosphere are cooler, and at a few 1e12 G its base can be
//! hotter. Below the range the composition is frozen at its edge: the gas is
//! already neutral there except at the lowest densities. Above it the neutral
//! fraction follows Saha's law from the edge, ln(x_H/x_ion^2) being linear in 1/T
//! at fixed density; the mix of atomic states, hence the shape of the cross
//! section, stays that of the edge. Free-free opacity, stimulated emission and
//! pressure use the true temperature everywhere. Both edges can be moved to
//! measure what the extensions do (`with_edges`).
use crate::consts::*;
use ns_atm::ionised::IonisedMicro;
use ns_atm::medium::{Medium, Response, Vacuum};
use ns_atm::solver::{SolverConfig, frequency_grid};
use ns_micro::bound::{RHO_LOW, T_LOW};
use ns_micro::constants::ME_MP;
use ns_micro::hydrogen::{Mesh, at_rest, gamma_of};
use ns_micro::{Config, Line, Matter, Micro, NonBorn, Point};
use rayon::prelude::*;
use std::collections::HashMap;
use std::path::Path;
use std::sync::{Arc, OnceLock, RwLock};

/// Bound electrons at one frequency on the grid of states, per gram: absorption
/// without stimulated emission, chi and scattering, each for alpha = +1, -1, 0.
/// Empty above the atomic continuum computed by lane micro (1.63 keV at 1e13 G)
/// and below 1e13 Hz: there only the free particles count.
#[derive(Debug, Default)]
struct Table {
    /// at the states; NaN where there is none
    raw: Vec<[f32; 9]>,
    /// spline coefficients, [T][rho] with one more on every side
    coef: Vec<[f32; 9]>,
}

/// Equidistant axis with four-point interpolation.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Axis {
    lo: f64,
    step: f64,
    n: usize,
}
impl Axis {
    fn new(lo: f64, hi: f64, step: f64) -> Axis {
        let n = ((hi - lo) / step).ceil() as usize;
        Axis { lo, step: (hi - lo) / n as f64, n: n + 1 }
    }
    fn at(&self, i: usize) -> f64 {
        self.lo + self.step * i as f64
    }
    /// First coefficient and weights of the cubic B-splines around `x`.
    fn stencil(&self, x: f64, what: &str) -> (usize, [f64; 4]) {
        let y = (x - self.lo) / self.step;
        assert!(y > -1e-9 && y < self.n as f64 - 1.0 + 1e-9, "PartialMicro: ln {what} = {x} outside {}..{}", self.lo, self.at(self.n - 1));
        let i = (y as usize).min(self.n - 2);
        let y = y - i as f64;
        let z = 1.0 - y;
        (i, [z * z * z / 6.0, (4.0 - 6.0 * y * y + 3.0 * y * y * y) / 6.0, (4.0 - 6.0 * z * z + 3.0 * z * z * z) / 6.0, y * y * y / 6.0])
    }
}

/// Coefficients of the C2 cubic spline through equidistant values, end slopes from
/// the cubic through the four outer points: (c[i] + 4 c[i+1] + c[i+2])/6 = f[i].
fn spline(f: &[f64]) -> Vec<f64> {
    let n = f.len();
    assert!(n >= 4, "spline: {n} points");
    // h f' at both ends
    let d0 = (-11.0 * f[0] + 18.0 * f[1] - 9.0 * f[2] + 2.0 * f[3]) / 6.0;
    let d1 = (11.0 * f[n - 1] - 18.0 * f[n - 2] + 9.0 * f[n - 3] - 2.0 * f[n - 4]) / 6.0;
    // eliminate the outer coefficients: c[0] = c[2] - 2 d0, c[n+1] = c[n-1] + 2 d1
    let mut a = vec![0.0; n]; // superdiagonal after elimination
    let mut b = vec![0.0; n];
    for i in 0..n {
        let (rhs, up) = match i {
            0 => (6.0 * f[0] + 2.0 * d0, 2.0),
            _ if i == n - 1 => (6.0 * f[i] - 2.0 * d1, 0.0),
            _ => (6.0 * f[i], 1.0),
        };
        let lo = if i == 0 { 0.0 } else if i == n - 1 { 2.0 } else { 1.0 };
        let m = 4.0 - lo * if i > 0 { a[i - 1] } else { 0.0 };
        a[i] = up / m;
        b[i] = (rhs - lo * if i > 0 { b[i - 1] } else { 0.0 }) / m;
    }
    let mut c = vec![0.0; n + 2];
    c[n] = b[n - 1];
    for i in (0..n - 1).rev() {
        c[i + 1] = b[i] - a[i] * c[i + 2];
    }
    c[0] = c[2] - 2.0 * d0;
    c[n + 1] = c[n - 1] + 2.0 * d1;
    c
}

/// Largest distance in ln nu of two prepared frequencies between which the bound
/// electrons are interpolated.
const GAP: f64 = 0.08;

pub struct PartialMicro {
    free: IonisedMicro,
    micro: Micro,
    rho: Axis,
    t: Axis,
    /// [T][rho]; `None` where the gas is unstable (cold and dense)
    states: Vec<Option<Point>>,
    /// spline coefficients of ln P and ln x_ion
    eos: Vec<[f64; 2]>,
    /// cells [T][rho] that touch a missing state
    bad: Vec<bool>,
    lines: RwLock<HashMap<u64, Arc<OnceLock<Table>>>>,
    /// prepared frequencies, ascending
    nodes: RwLock<Vec<f64>>,
    /// tables read from a file, used when their frequency is asked for
    kept: RwLock<HashMap<u64, Vec<[f32; 9]>>>,
    floor: f64,
    ceiling: f64,
}

const RHO_TOP: f64 = 9e2;

/// Energy, Hartree, of the lowest even state m = -s of the atom at rest without
/// the proton cyclotron term, on the mesh `ns_micro::atoms` uses.
fn at_rest_state(b: f64, s: usize) -> f64 {
    let gamma = gamma_of(b);
    at_rest(gamma, s, false, 1, Mesh { w: 42.0 + 2.0 * s as f64, k: 9, p: 8, ..Default::default() })[0] - s as f64 * gamma * ME_MP
}
/// States checked: more than `ns_micro::atoms` takes at 2e12 G, the lowest field.
const AT_REST: usize = 42;

/// The field, within 2 parts in a million of `b`, at which the atomic tables are built.
/// Lane micro's search for the atom at rest breaks down at isolated fields, by
/// rounding in its nearly dependent basis (s = 23 at 2.92378e12 G gives -42 Ha,
/// 1e-7 beside it -2.4). The binding falls from s to s + 1, so a wrong energy
/// shows as a step up in the ladder.
pub fn sound_field(b: f64) -> f64 {
    for i in 0..20 {
        let x = b * (1.0 + 1e-7 * i as f64);
        let e: Vec<f64> = (0..AT_REST).into_par_iter().map(|s| at_rest_state(x, s)).collect();
        if e.iter().all(|e| *e < 0.0) && e.windows(2).all(|w| w[1] > w[0]) {
            return x;
        }
    }
    panic!("PartialMicro: no field within 2e-6 of {b:e} G gives a sound ladder of atomic states");
}

impl PartialMicro {
    /// `dir` keeps the atomic tables (27 MB per field).
    pub fn new(b: f64, vacuum: bool, dir: &Path) -> PartialMicro {
        std::fs::create_dir_all(dir).unwrap_or_else(|e| panic!("PartialMicro: {}: {e}", dir.display()));
        let b = sound_field(b);
        PartialMicro::from_micro(Micro::cached(Config { b, matter: Matter::Partial, non_born: NonBorn::default() }, dir).unwrap_or_else(|e| panic!("PartialMicro: {e}")), vacuum)
    }
    /// The same from a prepared `Micro` with atoms.
    pub fn from_micro(micro: Micro, vacuum: bool) -> PartialMicro {
        // lane micro's Saha tables end at 3.316e6 K whatever the field
        let t_max = micro.partial().expect("PartialMicro: matter without atoms").t_max().min(3.3e6);
        let rho = Axis::new(RHO_LOW.ln() + 1e-12, RHO_TOP.ln(), 0.35);
        let t = Axis::new(T_LOW.ln() + 1e-12, t_max.ln() - 1e-12, 0.055);
        let states: Vec<Option<Point>> = (0..t.n * rho.n).into_par_iter().map(|k| micro.point(rho.at(k % rho.n).exp().max(RHO_LOW), t.at(k / rho.n).exp().clamp(T_LOW, t_max)).ok()).collect();
        let raw: Vec<[f64; 2]> = states.iter().map(|s| s.as_ref().map_or([f64::NAN; 2], |s| [s.eos.p.v.ln(), s.eos.x_ion.v.ln()])).collect();
        let eos = coefficients(&t, &rho, &raw);
        assert!((0..t.n).all(|j| states[j * rho.n].is_some()), "PartialMicro: no equilibrium in thin gas at B = {} G", micro.b);
        let missing = |j: usize, i: usize| j < t.n && i < rho.n && states[j * rho.n + i].is_none();
        let bad = (0..t.n * rho.n).map(|k| (0..16).any(|q| missing((k / rho.n + q / 4).wrapping_sub(1), (k % rho.n + q % 4).wrapping_sub(1)))).collect();
        PartialMicro { free: IonisedMicro::new(micro.b, vacuum), micro, rho, t, states, eos, bad, lines: Default::default(), nodes: Default::default(), kept: Default::default(), floor: T_LOW, ceiling: t.at(t.n - 1).exp() }
    }
    /// Use the equilibrium between `floor` and `ceiling` only.
    pub fn with_edges(mut self, floor: f64, ceiling: f64) -> PartialMicro {
        assert!(floor >= T_LOW && floor < 0.7 * ceiling && ceiling <= self.t_max(), "PartialMicro: edges {floor}, {ceiling} K");
        (self.floor, self.ceiling) = (floor, ceiling);
        self
    }
    /// Upper edge of the ionisation equilibrium.
    pub fn t_max(&self) -> f64 {
        self.t.at(self.t.n - 1).exp()
    }
    /// Temperature whose equilibrium stands for `t`.
    fn state_t(&self, t: f64) -> f64 {
        assert!(t > 0.0 && t.is_finite(), "PartialMicro: T = {t}");
        t.clamp(self.floor * (1.0 + 1e-11), self.ceiling)
    }
    /// Interpolation points and weights at (ln rho, T of the state).
    fn stencil(&self, lr: f64, ts: f64) -> [(usize, f64); 16] {
        let ((i, wr), (j, wt)) = (self.rho.stencil(lr, "rho"), self.t.stencil(ts.ln(), "T"));
        assert!(!self.bad[j * self.rho.n + i], "PartialMicro: rho = {:.4e} g/cm^3, T = {ts:.4e} K is next to the plasma phase transition", lr.exp());
        std::array::from_fn(|k| ((j + k / 4) * (self.rho.n + 2) + i + k % 4, wt[k / 4] * wr[k % 4]))
    }
    /// ln P of the state, its slope in ln rho, and ln x_ion.
    fn equation(&self, lr: f64, ts: f64) -> [f64; 3] {
        let f = |x: f64| self.stencil(x, ts).iter().fold([0.0; 2], |s, (k, w)| [s[0] + w * self.eos[*k][0], s[1] + w * self.eos[*k][1]]);
        let h = 1e-4;
        // one-sided at the edges
        let (l, r) = ((lr - h).max(self.rho.lo), (lr + h).min(self.rho.at(self.rho.n - 1)));
        let (a, m, b) = (f(l), f(lr), f(r));
        [m[0], (b[0] - a[0]) / (r - l), m[1]]
    }
    /// Ionised fraction at (ln rho, T), and the number of atoms relative to the
    /// state that stands for T.
    fn composition(&self, lr: f64, t: f64) -> (f64, f64) {
        let ts = self.state_t(t);
        let x = self.equation(lr, ts)[2].exp();
        if t <= self.ceiling {
            return (x, 1.0);
        }
        // Saha: ln K = ln(x_H/x^2) = a + b/T, from the edge and 15 % below it
        let k = |x: f64| ((1.0 - x).max(1e-300) / (x * x)).ln();
        let (t0, k0, k1) = (0.85 * ts, k(self.equation(lr, 0.85 * ts)[2].exp()), k(x));
        let kk = (k1 + (k1 - k0) * (1.0 / t - 1.0 / ts) / (1.0 / ts - 1.0 / t0)).exp();
        // K x^2 + x - 1 = 0
        let y = 2.0 / (1.0 + (1.0 + 4.0 * kk).sqrt());
        (y, kk * y * y / (1.0 - x).max(1e-300))
    }
    /// Ionised fraction.
    pub fn ionised(&self, rho: f64, t: f64) -> f64 {
        self.composition(rho.max(RHO_LOW).ln(), t).0
    }
    fn cell(&self, nu: f64) -> Arc<OnceLock<Table>> {
        if let Some(l) = self.lines.read().unwrap().get(&nu.to_bits()) {
            return l.clone();
        }
        self.lines.write().unwrap().entry(nu.to_bits()).or_default().clone()
    }
    /// Bound electrons at any frequency: exact at the prepared ones and where these
    /// are sparse, between two close ones linear in ln nu. The solver doubles its
    /// grid up to five times when Newton's method fails, and a frequency costs a second.
    fn at(&self, nu: f64) -> Arc<OnceLock<Table>> {
        let c = self.cell(nu);
        c.get_or_init(|| {
            let near = {
                let n = self.nodes.read().unwrap();
                let i = n.partition_point(|x| *x < nu);
                (i > 0 && i < n.len() && n[i] != nu && (n[i] / n[i - 1]).ln() < GAP).then(|| (n[i - 1], n[i]))
            };
            let Some((a, b)) = near else { return self.table(nu) };
            let (ca, cb) = (self.cell(a), self.cell(b));
            let (ta, tb) = (ca.get_or_init(|| self.table(a)), cb.get_or_init(|| self.table(b)));
            let w = ((nu / a).ln() / (b / a).ln()) as f32;
            Table { raw: vec![], coef: ta.coef.iter().zip(&tb.coef).map(|(x, y)| std::array::from_fn(|k| (1.0 - w) * x[k] + w * y[k])).collect() }
        });
        c
    }
    /// End of lane micro's atomic continuum, erg.
    fn top(&self) -> f64 {
        2.0 * ns_micro::constants::RY * self.micro.partial().expect("atoms").w_max()
    }
    /// Evaluate one photon frequency on all states: a second of CPU time.
    fn table(&self, nu: f64) -> Table {
        let top = self.top();
        // 1e13 Hz (30 um) is the lower edge of lane micro; a layer of this star
        // emits 1e-6 of its flux below it
        if H_PLANCK * nu >= top || nu < 1e13 {
            return Table::default();
        }
        if let Some(raw) = self.kept.read().unwrap().get(&nu.to_bits()) {
            return self.fill(raw.clone());
        }
        let full = self.micro.line(nu).unwrap_or_else(|e| panic!("PartialMicro: {e}"));
        let free = full.free_only();
        self.fill(self.states.iter().map(|s| s.as_ref().map_or([f32::NAN; 9], |s| self.bound(&full, &free, s).map(|x| x as f32))).collect())
    }
    fn fill(&self, raw: Vec<[f32; 9]>) -> Table {
        let coef = coefficients(&self.t, &self.rho, &raw.iter().map(|r| r.map(f64::from)).collect::<Vec<_>>());
        Table { raw, coef: coef.into_iter().map(|c| c.map(|x| x as f32)).collect() }
    }
    fn bound(&self, full: &Line, free: &Line, s: &Point) -> [f64; 9] {
        let (a, b) = (full.slab(s), free.slab(s));
        let (ca, cb) = (tensor(full, s, &self.micro), tensor(free, s, &self.micro));
        let u = -(-H_PLANCK * full.nu / (K_B * s.t)).exp_m1();
        // alpha = +1, -1, 0 here; -1, 0, +1 in lane micro
        let o = [2usize, 0, 1];
        std::array::from_fn(|k| {
            let m = o[k % 3];
            match k / 3 {
                0 => (a.kappa_abs_a[m] - b.kappa_abs_a[m]) / u,
                1 => (ca[m] - cb[m]) / s.rho,
                _ => a.sigma_sca[m] - b.sigma_sca[m],
            }
        })
    }
    /// Evaluate many frequencies in parallel; later ones between them are interpolated.
    pub fn prepare(&self, nu: &[f64]) {
        nu.par_iter().for_each(|n| {
            self.cell(*n).get_or_init(|| self.table(*n));
        });
        let mut nodes = self.nodes.write().unwrap();
        // an interval that ends beyond the continuum has nothing to interpolate
        nodes.extend(nu.iter().filter(|n| **n >= 1e13 && H_PLANCK * **n < self.top()));
        nodes.sort_by(f64::total_cmp);
        nodes.dedup();
    }
    /// Frequencies evaluated by lane micro.
    pub fn tabulated(&self) -> usize {
        self.lines.read().unwrap().values().filter(|l| l.get().is_some_and(|t| !t.raw.is_empty())).count()
    }
    fn key(&self) -> Vec<u8> {
        format!("ns-surf bound v1 {:?} {:?} {:?} {:?}\n", self.micro.b, self.rho, self.t, self.micro.vac).into_bytes()
    }
    /// Keep the evaluated frequencies in a file for later runs at this field.
    pub fn save(&self, path: &Path) {
        let mut o = self.key();
        let (lines, kept) = (self.lines.read().unwrap(), self.kept.read().unwrap());
        let new = lines.iter().filter(|(nu, _)| !kept.contains_key(nu)).filter_map(|(nu, l)| Some((nu, &l.get()?.raw)));
        for (nu, raw) in kept.iter().chain(new).filter(|(_, raw)| !raw.is_empty()) {
            o.extend(nu.to_le_bytes());
            o.extend((raw.len() as u64).to_le_bytes());
            raw.iter().flatten().for_each(|x| o.extend(x.to_le_bytes()));
        }
        let tmp = path.with_extension(format!("{}.tmp", std::process::id()));
        std::fs::write(&tmp, o).and_then(|_| std::fs::rename(&tmp, path)).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    }
    /// Read what `save` wrote; 0 if the file is missing or belongs to other tables.
    pub fn load(&self, path: &Path) -> usize {
        let (Ok(raw), key) = (std::fs::read(path), self.key()) else { return 0 };
        let Some(mut r) = raw.strip_prefix(&key[..]) else { return 0 };
        let mut lines = self.kept.write().unwrap();
        let mut n = 0;
        while !r.is_empty() {
            let word = |r: &[u8], i: usize| u64::from_le_bytes(r[8 * i..8 * i + 8].try_into().unwrap());
            let (nu, len) = (word(r, 0), word(r, 1) as usize);
            assert!(len == 0 || len == self.states.len(), "{}: damaged", path.display());
            let (t, rest) = r[16..].split_at(36 * len);
            let t: Vec<[f32; 9]> = t.chunks_exact(36).map(|c| std::array::from_fn(|k| f32::from_le_bytes(c[4 * k..4 * k + 4].try_into().unwrap()))).collect();
            r = rest;
            // written when a state was missing that is not now, or the reverse
            if t.iter().zip(&self.states).any(|(t, s)| t[0].is_nan() != s.is_none()) {
                continue;
            }
            if len > 0 {
                lines.insert(nu, t);
            }
            n += 1;
        }
        n
    }
}

/// Spline coefficients in both directions. A missing (cold, dense) state takes
/// its neighbour's value at lower density: only cells marked bad ever see it.
fn coefficients<const N: usize>(t: &Axis, rho: &Axis, raw: &[[f64; N]]) -> Vec<[f64; N]> {
    let (nr, nt) = (rho.n, t.n);
    let mut half = vec![[0.0; N]; nt * (nr + 2)];
    for j in 0..nt {
        for q in 0..N {
            let mut row: Vec<f64> = raw[j * nr..(j + 1) * nr].iter().map(|r| r[q]).collect();
            assert!(row[0].is_finite(), "PartialMicro: no equilibrium in thin gas");
            for i in 1..nr {
                if row[i].is_nan() {
                    row[i] = row[i - 1];
                }
            }
            spline(&row).into_iter().enumerate().for_each(|(i, c)| half[j * (nr + 2) + i][q] = c);
        }
    }
    let mut out = vec![[0.0; N]; (nt + 2) * (nr + 2)];
    for i in 0..nr + 2 {
        for q in 0..N {
            let col: Vec<f64> = (0..nt).map(|j| half[j * (nr + 2) + i][q]).collect();
            spline(&col).into_iter().enumerate().for_each(|(j, c)| out[j * (nr + 2) + i][q] = c);
        }
    }
    out
}

/// The photon frequencies lane atm's solver starts with for a layer of column `y`,
/// its fine grid and the grid of the coarse problem, and those after `doublings`
/// refinements.
pub fn solver_frequencies(b: f64, teff: f64, y: f64, cfg: &SolverConfig, doublings: u32) -> Vec<f64> {
    let kt = K_B * teff / (1e3 * EV);
    let top = (32.0 * kt * (1.0 + y).powf(0.27).clamp(1.5, 14.0)).min(100.0);
    let dense = (cfg.dense.0 * kt, cfg.dense.1 * kt);
    let grid = |k: u32| [(cfg.nu_order, cfg.nu_panels), cfg.coarse_nu].into_iter().flat_map(move |(n, p)| frequency_grid(3e-3 * kt, top, b, n, p * f64::from(1u32 << k), dense)).map(|f| f.0);
    (0..=doublings).flat_map(grid).collect()
}

/// eps_alpha - 1 of the plasma for alpha = -1, 0, +1 (lane micro's order), read off
/// the refractive indices along and across B (`ns_micro::modes::modes` at mu_b = 1 and 0).
fn tensor(l: &Line, p: &Point, m: &Micro) -> [f64; 3] {
    let s = l.slab(p);
    let (along, across) = (s.at(1.0), s.at(0.0));
    let n = 1.0 + m.vac.a_hat;
    let e = 0.5 * (along.n2[0] + along.n2[1]) * n;
    // n_X^2 = (e + g K_X)/n with K_X = -+1 along B
    let g = (along.n2[0] * n - e) / along.k[0];
    [e - g - n, across.n2[1] * n - n - m.vac.q, e + g - n]
}

impl Medium for PartialMicro {
    fn label(&self) -> String {
        format!("ns-micro: partially ionised H, B = {:.4e} G, equilibrium computed for {:.2e}..{:.2e} K", self.free.field(), self.floor, self.ceiling)
    }
    fn field(&self) -> f64 {
        self.free.field()
    }
    fn vacuum(&self) -> Vacuum {
        self.free.vacuum()
    }
    fn density(&self, p: f64, t: f64) -> f64 {
        // P(rho, T) = P(rho, T_state) T/T_state times the ratio of particle numbers;
        // Newton in ln rho from the ionised gas
        let ts = self.state_t(t);
        let equation = |x: f64| {
            let [lp, slope, lx] = self.equation(x, ts);
            let more = if t > ts { ((1.0 + self.composition(x, t).0) / (1.0 + lx.exp())).ln() } else { 0.0 };
            (lp + more, slope)
        };
        let want = (p * ts / t).ln();
        let low = equation(self.rho.lo).0;
        if want <= low {
            // below 1e-8 g/cm^3: the composition of 1e-8, an ideal gas
            return (self.rho.lo + want - low).exp();
        }
        let mut x = self.free.density(p, t).ln().clamp(self.rho.lo, self.rho.at(self.rho.n - 1));
        for _ in 0..80 {
            let (lp, slope) = equation(x);
            assert!(slope > 0.0, "PartialMicro: no stable density at P = {p:e}, T = {t:e}: dlnP/dlnrho = {slope} at rho = {:e}", x.exp());
            let d = ((want - lp) / slope).clamp(-1.0, 1.0);
            x = (x + d).max(self.rho.lo);
            if d.abs() < 1e-12 {
                return x.exp();
            }
        }
        panic!("PartialMicro: density does not converge at P = {p:e}, T = {t:e}")
    }
    fn response(&self, nu: f64, rho: f64, t: f64) -> Response {
        assert!(rho > 0.0 && rho.is_finite(), "PartialMicro: rho = {rho}");
        let lr = rho.max(RHO_LOW).ln();
        let st = self.stencil(lr, self.state_t(t));
        let (x, atoms) = self.composition(lr, t);
        // free particles at the true temperature: per gram of all matter
        let mut r = self.free.response(nu, x * rho, t);
        r.abs.iter_mut().chain(r.scat.iter_mut()).for_each(|v| *v *= x);
        let cell = self.at(nu);
        let table = cell.get().expect("PartialMicro::at fills the cell");
        if !table.coef.is_empty() {
            let mut q = [0.0f64; 9];
            for (k, w) in st {
                q.iter_mut().zip(&table.coef[k]).for_each(|(q, v)| *q += atoms * w * *v as f64);
            }
            let u = -(-H_PLANCK * nu / (K_B * t)).exp_m1();
            for i in 0..3 {
                r.abs[i] += u * q[i];
                r.scat[i] += q[6 + i];
            }
            r.eps_m1 += 0.5 * rho * (q[3] + q[4]);
            r.g += 0.5 * rho * (q[3] - q[4]);
            r.eta_m1 += rho * q[5];
            r.eta_im += (u * q[2] + q[8]) * rho * C_LIGHT / (2.0 * std::f64::consts::PI * nu);
        }
        assert!(r.abs.iter().all(|a| *a > 0.0), "PartialMicro: absorption {:?} at nu = {nu:e}, rho = {rho:e}, T = {t:e}", r.abs);
        r
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ns_atm::medium::ModeState;
    use ns_micro::atoms::{Atoms, Grid};

    /// A reduced atomic table: seconds instead of a minute, enough for every relation tested here.
    fn medium(b: f64) -> PartialMicro {
        let g = Grid { dk: 0.12, e_cut: 45.0, levels: 6, extra: 2, rc_max: 0.8, ..Default::default() };
        let atoms = Atoms::cached(b, &g, Path::new(env!("CARGO_MANIFEST_DIR")).join("../../target/tmp").as_path()).unwrap();
        PartialMicro::from_micro(Micro::new(Config { b, matter: Matter::Ionised, non_born: NonBorn::default() }).unwrap().with_atoms(atoms).unwrap(), true)
    }

    /// ns-micro cannot build its atoms at 3e12 G: s = 18 comes out at +203 Ha.
    #[test]
    fn the_field_moves_off_a_breakdown_of_the_atom() {
        let (b, x) = (3e12, sound_field(3e12));
        let e = |b: f64| [17, 18, 19].map(|s| at_rest_state(b, s));
        println!("E(s=17..19) at 3e12 G {:.4?} Ha, at B(1 + {:.1e}) {:.4?}; expected: a move below 2e-6 and a rising ladder", e(b), x / b - 1.0, e(x));
        assert!(e(b)[1] > 0.0 && x != b && (x / b - 1.0).abs() < 2e-6);
        assert!(e(x)[0] < e(x)[1] && e(x)[1] < e(x)[2] && e(x)[2] < 0.0);
    }

    /// Every field node of the layer table has a grid without gaps in thin gas.
    #[test]
    #[ignore = "one minute of atoms per field"]
    fn strong_fields_have_a_grid() {
        for b in [2e12, 2e13] {
            let m = medium(b);
            println!("B {b:.0e}: equilibrium up to {:.3e} K, {} of {} states", m.t_max(), m.states.iter().flatten().count(), m.states.len());
            assert!(m.t_max() > 1.9e5);
        }
    }

    /// The spline reproduces cubics, and its slope is continuous at the nodes.
    #[test]
    fn spline_reproduces_cubics() {
        let f = |x: f64| 1.0 - 2.0 * x + 0.5 * x * x - 0.125 * x * x * x;
        let a = Axis::new(0.0, 2.0, 0.25);
        let c = spline(&(0..a.n).map(|i| f(a.at(i))).collect::<Vec<_>>());
        let v = |x: f64| {
            let (i, w) = a.stencil(x, "x");
            (0..4).map(|k| w[k] * c[i + k]).sum::<f64>()
        };
        let worst = (0..=200).map(|i| (v(0.01 * i as f64) - f(0.01 * i as f64)).abs()).fold(0.0, f64::max);
        println!("spline of a cubic: worst error {worst:.1e}, tol 1e-13");
        assert!(worst < 1e-13);
    }

    /// Table and assembly for the transfer code against lane micro's own mode
    /// opacities, at states between the nodes.
    #[test]
    fn table_equals_the_exact_equilibrium() {
        let m = medium(1e13);
        let mut worst = 0.0f64;
        println!("      E keV      rho       T  mu_b | X expected, computed | O expected, computed | bound/free, X");
        for (e, rho, t) in [(0.0026, 0.01, 2.5e5), (0.05, 0.1, 3e5), (0.15, 1.0, 4e5), (0.3, 3.0, 5e5), (0.6, 0.3, 3e5), (0.9, 10.0, 7e5)] {
            let nu = kev_to_hz(e);
            let s = m.micro.point(rho, t).unwrap();
            let line = m.micro.line(nu).unwrap();
            let r = m.response(nu, rho, t);
            let ms = ModeState::new(&Response { eta_im: 0.0, ..r }, &m.vacuum(), true);
            for mu in [0.2, 0.7, 0.98] {
                let (want, none) = (line.eval(&s, mu), line.free_only().eval(&s, mu));
                let got = ms.squares(mu, 0.0).map(|v| (0..3).map(|k| v[k] * r.abs[k]).sum::<f64>());
                println!("   {e:8.4} {rho:8.3} {t:.1e} {mu:5.2} | {:.4e} {:.4e} | {:.4e} {:.4e} | {:.1e}", want.kappa_abs[0], got[0], want.kappa_abs[1], got[1], want.kappa_abs[0] / none.kappa_abs[0] - 1.0);
                for j in 0..2 {
                    worst = worst.max((got[j] / want.kappa_abs[j] - 1.0).abs());
                }
            }
        }
        println!("worst relative difference {worst:.2e}, tol 1e-2");
        assert!(worst < 1e-2);
    }

    /// Between two prepared frequencies the bound electrons are the mean of both
    /// ends, at the ends and far from any they are exact.
    #[test]
    fn frequencies_between_prepared_ones_are_interpolated() {
        let (m, exact) = (medium(1e13), medium(1e13));
        let (a, b) = (kev_to_hz(0.40), kev_to_hz(0.41));
        m.prepare(&[a, b]);
        let (rho, t) = (0.5f64, 3.3e5);
        let bound = |m: &PartialMicro, nu: f64| {
            let (x, _) = m.composition(rho.ln(), t);
            let f = m.free.response(nu, x * rho, t).abs;
            let r = m.response(nu, rho, t).abs;
            let u = -(-H_PLANCK * nu / (K_B * t)).exp_m1();
            [0, 1, 2].map(|i| (r[i] - x * f[i]) / u)
        };
        let mid = (a * b).sqrt();
        let (l, h, got) = (bound(&exact, a), bound(&exact, b), bound(&m, mid));
        for i in 0..3 {
            println!("bound absorption, component {i}: ends {:.5e} {:.5e}, expected mean {:.5e}, computed {:.5e}, tol 1e-5; exact {:.5e}", l[i], h[i], 0.5 * (l[i] + h[i]), got[i], bound(&exact, mid)[i]);
            assert!((got[i] / (0.5 * (l[i] + h[i])) - 1.0).abs() < 1e-5);
        }
        assert_eq!(m.tabulated(), 2);
        assert_eq!(m.response(a, rho, t).abs, exact.response(a, rho, t).abs);
        let far = kev_to_hz(0.2);
        assert_eq!(m.response(far, rho, t).abs, exact.response(far, rho, t).abs);
    }

    /// P(rho, T) = P at the returned density, on both sides of the frozen edges.
    #[test]
    fn density_inverts_the_equation_of_state() {
        let m = medium(1e13);
        let mut worst = 0.0f64;
        // dense and cold matter has a phase transition; the deep layers of an atmosphere are hot
        for (p, cold) in [(1e7, 3e4), (1e11, 3e4), (1e14, 1.79e5), (3e15, 4e5)] {
            for t in [3e4, 1.79e5, 1.81e5, 4e5, 9e5].into_iter().filter(|t| *t >= cold) {
                let rho = m.density(p, t);
                let ts = t.clamp(1.8e5 * (1.0 + 1e-9), 1.8e6);
                let s = m.micro.point(rho.max(RHO_LOW), ts).unwrap();
                let got = s.eos.p.v * (t / ts) * (rho / s.rho);
                let ratio = rho / IonisedMicro::new(1e13, true).density(p, t);
                println!("P {p:.0e} T {t:.2e}: rho {rho:.4e}, x_ion {:.3}, over the ionised ideal gas {ratio:.3}; P back {got:.6e}", s.eos.x_ion.v);
                worst = worst.max((got / p - 1.0).abs());
            }
        }
        println!("worst |P/P0 - 1| = {worst:.1e}, tol 2e-3");
        assert!(worst < 2e-3);
        // the file gives back the same numbers
        let nu = kev_to_hz(0.2);
        let a = m.response(nu, 0.5, 3.3e5);
        let f = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../target/tmp/partial-roundtrip.bin");
        m.save(&f);
        let n = medium(1e13);
        assert_eq!((n.load(&f), n.tabulated()), (1, 0));
        assert_eq!(n.response(nu, 0.5, 3.3e5).abs, a.abs);
        assert_eq!(n.tabulated(), 1);
        assert_eq!(medium(9e12).load(&f), 0);
        // continuous at the edge of the ionisation table
        let (a, b) = (m.density(1e13, 1.8e5 * (1.0 - 1e-9)), m.density(1e13, 1.8e5 * (1.0 + 1e-9)));
        assert!((a / b - 1.0).abs() < 1e-6, "{a} {b}");
    }

    /// The density search at and around the lower edge of the state grid, 1e-8 g/cm^3,
    /// where a table job died: rho -> P -> rho.
    #[test]
    fn density_at_the_edge_of_the_states() {
        let m = medium(1e13);
        let mut worst = 0.0f64;
        for t in [9.472544901433591e4, 1.0056782077198461e5, 1.2331421934472313e5, 1.5467510627900247e5, 2.3e5, 6e5] {
            // the table's own pressure at the edge
            let ts = m.state_t(t);
            let p0 = m.equation(m.rho.lo, ts)[0].exp() * t / ts;
            let mut last = 0.0;
            for i in 0..400 {
                // dense at the edge itself: the root within 1e-4 of it is the hard case
                let x = (i as f64 - 200.0) / 200.0;
                let p = p0 * (1.0 + 0.05 * x * x * x);
                let rho = m.density(p, t);
                assert!(rho >= last * (1.0 - 1e-12), "density falls with pressure at P = {p:e}, T = {t:e}");
                last = rho;
                worst = worst.max((rho / (p / p0 * RHO_LOW) - 1.0).abs());
            }
        }
        println!("worst |rho/rho(ideal, ionised) - 1| = {worst:.2e}, tol 1e-2");
        assert!(worst < 1e-2);
    }

    /// Saha's law above the edge against the exact equilibrium: edge at 6e5 K,
    /// layers up to 1.2e6 K.
    #[test]
    fn saha_continuation_against_the_equilibrium() {
        let (m, n) = (medium(1e13), medium(1e13).with_edges(1.8e5, 6e5));
        let mut worst = [0.0f64; 3];
        println!("ln(continued/exact)   rho       T | x_H exact | x_H   rho(P)  kappa_perp 0.3 keV");
        for rho in [0.1, 1.0, 10.0] {
            for t in [7e5, 9e5, 1.2e6] {
                let (a, b) = (1.0 - m.ionised(rho, t), 1.0 - n.ionised(rho, t));
                let p = 2.0 * rho * K_B * t / M_P;
                let d = (n.density(p, t) / m.density(p, t)).ln();
                let k = |m: &PartialMicro| m.response(kev_to_hz(0.3), rho, t).abs[0];
                let e = [(b / a).ln(), d, (k(&n) / k(&m)).ln()];
                println!("                  {rho:6.1} {t:.1e} | {a:.3e} | {:+.3} {:+.4} {:+.3}", e[0], e[1], e[2]);
                (0..3).for_each(|i| worst[i] = worst[i].max(e[i].abs()));
            }
        }
        println!("worst {worst:.3?}, tol 0.25, 0.05, 0.35 (freezing instead: about 1)");
        assert!(worst[0] < 0.25 && worst[1] < 0.05 && worst[2] < 0.35);
    }

    /// Without neutral atoms (hot, thin) the medium is lane atm's ionised one.
    #[test]
    fn thin_hot_gas_is_the_ionised_medium() {
        let (m, f) = (medium(1e13), IonisedMicro::new(1e13, true));
        for e in [0.003, 0.1, 0.5] {
            let (a, b) = (m.response(kev_to_hz(e), 1e-7, 1.2e6), f.response(kev_to_hz(e), 1e-7, 1.2e6));
            let x = m.ionised(1e-7, 1.2e6);
            println!("{e} keV: 1 - x_ion = {:.1e}; chi_parallel expected {:.6e} [ns-atm], computed {:.6e}", 1.0 - x, b.eta_m1, a.eta_m1);
            assert!((a.eta_m1 / b.eta_m1 - 1.0).abs() < 1e-4 && (a.g / b.g - 1.0).abs() < 1e-4);
            assert!((a.scat[2] / b.scat[2] - 1.0).abs() < 1e-3);
        }
    }
}
