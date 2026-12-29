//! A family of atmospheres over (T_eff, B, theta_Bn, g[, column]) and its interpolant.
//!
//! Every model is tabulated on the tensor grid of `patch`, which has the same shape for all of them, so models
//! interpolate cell by cell. Axes: Chebyshev-Lobatto nodes in the logarithm of T_eff, B, g and the column;
//! for the field inclination uniform nodes on [0, pi/2] with trigonometric interpolation, because the field
//! axis has no direction: under theta_Bn -> -theta_Bn and pi - theta_Bn the azimuthal means are even and the
//! cos psi amplitudes odd. The tables are stored as combinations of a reduced basis picked greedily from the
//! models themselves; the truncation error is measured on every cell of every model.
use crate::medium::Medium;
use crate::patch::{Cell, Layout, Patch, Raw, PROFILE};
use crate::solver::*;
use crate::transfer::LowerBoundary;
use rayon::prelude::*;
use std::f64::consts::{FRAC_PI_2, PI};
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};

/// Chebyshev-Lobatto nodes in ln x.
#[derive(Clone, Debug, PartialEq)]
pub struct Axis {
    pub nodes: Vec<f64>,
}
impl Axis {
    /// n >= 2 nodes from lo to hi, or the single value lo = hi.
    pub fn log(lo: f64, hi: f64, n: usize) -> Axis {
        assert!(lo > 0.0 && (hi > lo && n >= 2 || hi == lo && n == 1), "Axis::log({lo:e}, {hi:e}, {n})");
        if n == 1 {
            return Axis { nodes: vec![lo] };
        }
        let (c, h) = (0.5 * (lo.ln() + hi.ln()), 0.5 * (hi.ln() - lo.ln()));
        let nodes = (0..n).map(|i| if i == 0 { lo } else if i == n - 1 { hi } else { (c - h * (PI * i as f64 / (n - 1) as f64).cos()).exp() }).collect();
        Axis { nodes }
    }
    /// Barycentric interpolation weights at x.
    pub fn weights(&self, x: f64) -> Result<Vec<f64>, AtmError> {
        let n = self.nodes.len();
        let (lo, hi) = (self.nodes[0], self.nodes[n - 1]);
        if !(x >= lo * (1.0 - 1e-12) && x <= hi * (1.0 + 1e-12)) {
            return Err(AtmError::Domain(format!("AtmGrid: {x:e} outside {lo:e} .. {hi:e}")));
        }
        if let Some(k) = self.nodes.iter().position(|a| (a / x - 1.0).abs() < 1e-14) {
            return Ok((0..n).map(|i| if i == k { 1.0 } else { 0.0 }).collect());
        }
        let w: Vec<f64> = (0..n).map(|i| if i % 2 == 0 { 1.0 } else { -1.0 } * if i == 0 || i == n - 1 { 0.5 } else { 1.0 } / (x.ln() - self.nodes[i].ln())).collect();
        let s: f64 = w.iter().sum();
        Ok(w.into_iter().map(|w| w / s).collect())
    }
}

/// Cardinal weights at theta for n uniform nodes on [0, pi/2]: (functions even, functions odd) about both ends.
pub fn inclination_weights(n: usize, theta: f64) -> (Vec<f64>, Vec<f64>) {
    assert!(n >= 2, "inclination_weights: {n} nodes");
    let m = n - 1;
    let node = |j: usize| FRAC_PI_2 * j as f64 / m as f64;
    let half = |k: usize| if k == 0 || k == m { 0.5 } else { 1.0 };
    let f = 2.0 / m as f64;
    let even = (0..n).map(|j| f * half(j) * (0..n).map(|k| half(k) * (2.0 * k as f64 * node(j)).cos() * (2.0 * k as f64 * theta).cos()).sum::<f64>()).collect();
    let odd = (0..n).map(|j| if j == 0 || j == m { 0.0 } else { f * (1..m).map(|k| (2.0 * k as f64 * node(j)).sin() * (2.0 * k as f64 * theta).sin()).sum::<f64>() }).collect();
    (even, odd)
}

#[derive(Clone, Debug, PartialEq)]
pub struct Axes {
    pub teff: Axis,
    pub b: Axis,
    /// number of uniform inclinations on [0, pi/2]
    pub theta: usize,
    pub gravity: Axis,
    /// column masses, g/cm^2; None = semi-infinite
    pub column: Option<Axis>,
}
impl Axes {
    fn shape(&self) -> [usize; 5] {
        [self.b.nodes.len(), self.theta, self.gravity.nodes.len(), self.column.as_ref().map_or(1, |c| c.nodes.len()), self.teff.nodes.len()]
    }
    pub fn count(&self) -> usize {
        self.shape().iter().product()
    }
    /// Model number m = [b][theta][g][column][T_eff].
    pub fn point(&self, mut m: usize) -> ModelPoint {
        let s = self.shape();
        let mut i = [0; 5];
        for k in (0..5).rev() {
            i[k] = m % s[k];
            m /= s[k];
        }
        ModelPoint {
            b: self.b.nodes[i[0]],
            theta_bn: FRAC_PI_2 * i[1] as f64 / (self.theta - 1) as f64,
            gravity: self.gravity.nodes[i[2]],
            column: self.column.as_ref().map_or(Extent::SemiInfinite, |c| Extent::Finite(c.nodes[i[3]])),
            teff: self.teff.nodes[i[4]],
        }
    }
}

/// Parameters of one atmosphere: K, G, rad in [0, pi/2], cm/s^2, column.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ModelPoint {
    pub teff: f64,
    pub b: f64,
    pub theta_bn: f64,
    pub gravity: f64,
    pub column: Extent,
}
impl ModelPoint {
    pub fn spec(&self) -> ModelSpec {
        ModelSpec { teff: self.teff, gravity: self.gravity, theta_bn: self.theta_bn, column: self.column }
    }
}

/// Everything that defines a grid.
#[derive(Clone, Debug)]
pub struct Build {
    pub axes: Axes,
    pub layout: Layout,
    pub config: SolverConfig,
    /// opacity source and boundary, copied into the product
    pub label: String,
}

/// Increase with every change of the solver or the opacities that changes results: older tables are then ignored.
const PHYSICS: u32 = 2;
/// Tabulated values per cell of the angle-mu tables and per angle of the depth table.
const LANES: usize = 6;
const DEPTH: usize = 5;
const TAIL: usize = 1 + PROFILE;

impl Build {
    /// Name of a table in the store: a fingerprint of the model, the resolution, the opacities and the boundary.
    fn name(&self, p: &ModelPoint) -> String {
        let mut c = self.config.clone();
        c.parallel = false;
        let text = format!("{PHYSICS} {p:?} {c:?} {:?} {}", self.layout, self.label);
        let word = |salt: u64| fnv(&std::iter::once(salt).chain(text.bytes().map(u64::from)).collect::<Vec<_>>());
        format!("{:016x}{:016x}.raw", word(1), word(2))
    }
    /// Solve and tabulate every model, in the order of `Axes::point`; models at one field share the medium.
    /// `store`: directory where finished tables are kept under a fingerprint of what they contain, so that an
    /// interrupted build continues and a finer grid takes over the nodes it shares with a coarser one.
    /// A model that fails does not stop the others: the error at the end names every failure.
    pub fn compute(&self, medium: &dyn Fn(f64) -> Box<dyn Medium>, base: Option<&dyn Fn(f64) -> Box<dyn LowerBoundary>>, store: Option<&Path>) -> Result<Vec<Raw>, AtmError> {
        assert_eq!(base.is_some(), self.axes.column.is_some(), "Build: finite columns and only they need a base");
        let nb = self.axes.b.nodes.len();
        let per_b = self.axes.count() / nb;
        let mut all: Vec<Vec<Raw>> = vec![vec![]; nb];
        // nested order: the store holds a complete grid of every second field long before all fields are done
        let mut order: Vec<usize> = (0..nb).collect();
        order.sort_by_key(|i| std::cmp::Reverse(if *i == 0 || i + 1 == nb { 64 } else { i.trailing_zeros() }));
        let mut failed: Vec<String> = vec![];
        for (done_b, ib) in order.into_iter().enumerate() {
            let b = self.axes.b.nodes[ib];
            let med = medium(b);
            let med: &dyn Medium = &*med;
            let bound = base.map(|f| f(b));
            let bound: Option<&dyn LowerBoundary> = bound.as_deref();
            let done = AtomicUsize::new(0);
            let start = std::time::Instant::now();
            let model = |p: &ModelPoint| -> Result<Raw, AtmError> {
                let file = store.map(|d| d.join(self.name(p)));
                if let Some(f) = file.as_ref().filter(|f| f.exists()) {
                    return Raw::load(f, &self.layout).map_err(|e| AtmError::Domain(e.to_string()));
                }
                let cfg = SolverConfig { parallel: false, ..self.config.clone() };
                let atm = solve(med, bound, &p.spec(), &cfg)?;
                let r = atm.raw(med, bound, &self.layout)?;
                if let Some(f) = &file {
                    r.save(f).map_err(|e| AtmError::Domain(format!("{}: {e}", f.display())))?;
                    let n = done.fetch_add(1, Ordering::Relaxed) + 1;
                    if n % 20 == 0 {
                        eprintln!("B {b:.3e} G ({}/{nb}): {n} of {per_b} models in {:.0} s; last: {} rows, {} refinements, flux error {:.1e}", done_b + 1, start.elapsed().as_secs_f64(), atm.report.history.len(), atm.report.refinements, atm.report.flux_error);
                    }
                }
                Ok(r)
            };
            let some: Vec<Result<Raw, String>> = (0..per_b)
                .into_par_iter()
                .map(|c| {
                    let p = self.axes.point(ib * per_b + c);
                    let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| model(&p)));
                    let e = match r {
                        Ok(Ok(r)) => return Ok(r),
                        Ok(Err(e)) => e.to_string(),
                        Err(e) => format!("panic: {}", e.downcast_ref::<String>().map(|s| s.as_str()).or(e.downcast_ref::<&str>().copied()).unwrap_or("?")),
                    };
                    eprintln!("FAILED {p:?}: {e}");
                    Err(format!("{p:?}: {e}"))
                })
                .collect();
            for r in some {
                match r {
                    Ok(r) => all[ib].push(r),
                    Err(e) => failed.push(e),
                }
            }
        }
        if !failed.is_empty() {
            return Err(AtmError::Domain(format!("{} of {} models failed\n{}", failed.len(), self.axes.count(), failed.join("\n"))));
        }
        Ok(all.into_iter().flatten().collect())
    }
}

/// Photon energy bands of the certificate, keV.
const BANDS: [(f64, f64); 5] = [(5e-4, 0.01), (0.01, 0.1), (0.1, 1.0), (1.0, 5.0), (5.0, 20.0)];

/// Point k of the additive recurrence with the generalised golden ratio in d dimensions, in (0, 1)^d.
fn quasi(k: usize, d: usize) -> Vec<f64> {
    let mut g = 2.0f64;
    for _ in 0..60 {
        g = (1.0 + g).powf(1.0 / (d as f64 + 1.0));
    }
    (1..=d).map(|i| (0.5 + (k + 1) as f64 * g.powi(-(i as i32))).fract()).collect()
}

impl Build {
    /// Error of `grid` on `models` atmospheres between its nodes, against rays of the exact formal solution at
    /// photon energies and directions unrelated to the tables. Every model is solved afresh.
    pub fn certificate(&self, grid: &AtmGrid, medium: &dyn Fn(f64) -> Box<dyn Medium>, base: Option<&dyn Fn(f64) -> Box<dyn LowerBoundary>>, models: usize) -> Result<String, AtmError> {
        use crate::consts::*;
        let a = &self.axes;
        let at = |x: &Axis, f: f64| (x.nodes[0].ln() + f * (x.nodes[x.nodes.len() - 1] / x.nodes[0]).ln()).exp();
        // [band][near B?]: errors of the total (relative) and of the O share (absolute)
        let mut errors: Vec<[Vec<(f64, f64)>; 2]> = BANDS.iter().map(|_| Default::default()).collect();
        let mut flux: Vec<Vec<f64>> = BANDS.iter().map(|_| vec![]).collect();
        let mut profile: Vec<f64> = vec![];
        let mut worst = (0.0f64, String::new());
        for k in 0..models {
            let q = quasi(k, 5);
            let p = ModelPoint {
                teff: at(&a.teff, q[0]),
                b: at(&a.b, q[1]),
                theta_bn: FRAC_PI_2 * q[2],
                gravity: at(&a.gravity, q[3]),
                column: a.column.as_ref().map_or(Extent::SemiInfinite, |c| Extent::Finite(at(c, q[4]))),
            };
            let med = medium(p.b);
            let bound = base.map(|f| f(p.b));
            let bound: Option<&dyn LowerBoundary> = bound.as_deref();
            let atm = solve(&*med, bound, &p.spec(), &self.config).map_err(|e| AtmError::Domain(format!("held-out model {p:?}: {e:?}")))?;
            let patch = grid.bind(&p)?;
            for (m, t) in grid.profile(&p)? {
                profile.push(t / atm.mesh.interp(&atm.theta, m.ln()).exp() - 1.0);
            }
            let (st, ct) = p.theta_bn.sin_cos();
            const PER_BAND: usize = 6;
            const RAYS: usize = 32;
            type Row = (usize, f64, Vec<(bool, f64, f64)>);
            let rows: Vec<Row> = (0..BANDS.len() * PER_BAND)
                .into_par_iter()
                .map(|i| {
                    let (ib, j) = (i / PER_BAND, i % PER_BAND);
                    let (lo, hi) = BANDS[ib];
                    let e = lo * (hi / lo).powf((j as f64 + quasi(k * 97 + i, 1)[0]) / PER_BAND as f64);
                    let nu = e * KEV / H;
                    let mut dirs: Vec<(f64, f64)> = (0..RAYS).map(|r| { let q = quasi(1000 * k + 40 * i + r, 2); (q[0], 2.0 * PI * q[1]) }).collect();
                    // rays close to the field axis, if that points outwards by more than their distance
                    for r in 0..8 {
                        let q = quasi(1000 * k + 40 * i + r, 2);
                        let (al, az) = (1e-5 * 1e3f64.powf(q[0]), 2.0 * PI * q[1]);
                        // k = B cos(al) + (u cos az + y sin az) sin(al), u = (cos T, 0, -sin T)
                        let (x, y, z) = (st * al.cos() + ct * az.cos() * al.sin(), az.sin() * al.sin(), ct * al.cos() - st * az.cos() * al.sin());
                        if z > 0.02 {
                            dirs.push((z.min(1.0), y.atan2(x).rem_euclid(2.0 * PI)));
                        }
                    }
                    let want = atm.emergent(&*med, bound, nu, &dirs)?;
                    let mut row = vec![];
                    for ((mu, phi), w) in dirs.iter().zip(&want) {
                        let g = match bound {
                            Some(b) => patch.intensity_over(nu, *mu, *phi, &b.optics(nu, patch.t_base(), *mu, *phi, p.theta_bn).r)?,
                            None => patch.intensity(nu, *mu, *phi)?,
                        };
                        let c = mu * ct + (1.0 - mu * mu).max(0.0).sqrt() * st * phi.cos();
                        let near = c.abs() > 0.01f64.cos();
                        let (tw, tg) = (w[0] + w[1], g[0] + g[1]);
                        row.push((near, tg / tw - 1.0, g[1] / tg - w[1] / tw));
                    }
                    // flux of the interpolant against that of the model's own angular quadrature
                    let (mu, wm) = crate::quad::gauss_legendre(12, 0.0, 1.0);
                    let mut f = 0.0;
                    for (m, w) in mu.iter().zip(&wm) {
                        for n in 0..24 {
                            let phi = 2.0 * PI * (n as f64 + 0.5) / 24.0;
                            let g = match bound {
                                Some(b) => patch.intensity_over(nu, *m, phi, &b.optics(nu, patch.t_base(), *m, phi, p.theta_bn).r)?,
                                None => patch.intensity(nu, *m, phi)?,
                            };
                            f += 2.0 * PI / 24.0 * w * m * (g[0] + g[1]);
                        }
                    }
                    Ok((ib, f / atm.flux(&*med, bound, nu) - 1.0, row))
                })
                .collect::<Result<_, AtmError>>()?;
            for (ib, f, row) in rows {
                flux[ib].push(f);
                for (near, t, s) in row {
                    if !near && ib < 4 && t.abs() > worst.0 {
                        worst = (t.abs(), format!("{p:?}, band {:?} keV", BANDS[ib]));
                    }
                    errors[ib][usize::from(near)].push((t, s));
                }
            }
        }
        let stat = |v: &mut Vec<f64>| -> String {
            if v.is_empty() {
                return "no rays".into();
            }
            v.iter_mut().for_each(|x| *x = x.abs());
            v.sort_by(f64::total_cmp);
            let rms = (v.iter().map(|x| x * x).sum::<f64>() / v.len() as f64).sqrt();
            format!("rms {rms:.1e}, 99% below {:.1e}, largest {:.1e}", v[((v.len() - 1) as f64 * 0.99) as usize], v[v.len() - 1])
        };
        let mut o = format!("Errors on {models} models between the nodes, against the exact formal solution of each.
Temperature at {PROFILE} depths, relative: {}.
", stat(&mut profile));
        for (ib, (lo, hi)) in BANDS.iter().enumerate() {
            let col = |near: usize, second: bool| stat(&mut errors[ib][near].iter().map(|e| if second { e.1 } else { e.0 }).collect());
            o += &format!(
                "{lo} - {hi} keV: I_X + I_O, relative: {}; I_O/(I_X + I_O): {}; flux: {}; within 0.01 rad of B, I_X + I_O: {}; share: {}.\n",
                col(0, false), col(0, true), stat(&mut flux[ib]), col(1, false), col(1, true)
            );
        }
        o += &format!("Worst ray below 5 keV outside 0.01 rad: {:.1e} at {}.\n", worst.0, worst.1);
        Ok(o)
    }
}

/// The interpolant.
#[derive(Clone, Debug, PartialEq)]
pub struct AtmGrid {
    pub axes: Axes,
    pub layout: Layout,
    label: String,
    certificate: String,
    truncation: f64,
    rank: usize,
    /// [model][r]
    coef: Vec<f64>,
    /// [r][ln(T_base/T_eff), ln(T/T_eff) at the depths of the profile]
    tail: Vec<f64>,
    /// column mass at the first and last depth, g/cm^2 (the last of a finite atmosphere is its column)
    m: (f64, f64),
    /// [frequency][r][values of that frequency: up, deficit (cells x LANES), depth (angles x DEPTH)]
    basis: Vec<f32>,
}

impl AtmGrid {
    /// Values stored per frequency.
    fn row(layout: &Layout, finite: bool) -> usize {
        let cells = layout.angles * (layout.mus + 1);
        if finite { 2 * cells * LANES + layout.angles * DEPTH } else { cells * LANES }
    }
    fn frequencies(layout: &Layout) -> usize {
        layout.below + layout.above
    }
    /// All values of one model, frequency by frequency, then the tail.
    fn flatten(layout: &Layout, r: &Raw, finite: bool) -> Vec<f32> {
        let (nk, na) = (Self::frequencies(layout), layout.angles);
        let nc = na * (layout.mus + 1);
        let mut o = Vec::with_capacity(nk * Self::row(layout, finite) + TAIL);
        for k in 0..nk {
            o.extend(r.up[k * nc..(k + 1) * nc].iter().flat_map(|c| &c[..LANES]));
            if finite {
                o.extend(r.deficit[k * nc..(k + 1) * nc].iter().flat_map(|c| &c[..LANES]));
                o.extend(r.depth[k * na..(k + 1) * na].iter().flat_map(|c| &c[..DEPTH]));
            }
        }
        o.push(r.ln_base.unwrap_or(0.0) as f32);
        o.extend(&r.profile);
        o
    }

    /// First lines of the certificate: the models accepted short of the tolerance.
    fn unbalanced(build: &Build, raw: &[Raw]) -> String {
        let tol = build.config.tol;
        let list: Vec<(usize, f64)> = raw.iter().enumerate().filter(|r| r.1.error > tol).map(|(i, r)| (i, r.error)).collect();
        let worst = raw.iter().fold(0.0f64, |m, r| m.max(r.error));
        if list.is_empty() {
            return format!("All {} models balance flux and heating to {worst:.1e} at every depth.\n", raw.len());
        }
        let mut s = format!("{} of {} models balance flux and heating only to {worst:.1e} or better, not to {tol:e}:\n", list.len(), raw.len());
        for (i, e) in &list {
            let p = build.axes.point(*i);
            s += &format!("  {e:.1e}: T_eff {:.4e} K, B {:.4e} G, theta_Bn {:.1} deg, g {:.2e}, {:?}\n", p.teff, p.b, p.theta_bn.to_degrees(), p.gravity, p.column);
        }
        s
    }

    /// Greedy reduced basis: the model with the largest remaining deviation joins the basis until no cell of any
    /// model deviates by more than `tol`: relative error of the intensity, or absolute error of the shares.
    /// Two regions that hardly carry energy are allowed more: photon energies above 40 k T_eff (there
    /// tol/40 is the tolerance of ln T_b), and rays within 0.01 rad of B (3e-4 sr), 10 tol.
    pub fn compress(build: &Build, raw: Vec<Raw>, tol: f64) -> AtmGrid {
        let l = &build.layout;
        let finite = build.axes.column.is_some();
        assert_eq!(raw.len(), build.axes.count(), "AtmGrid::compress: number of models");
        let (nk, row) = (Self::frequencies(l), Self::row(l, finite));
        let dim = nk * row + TAIL;
        // an error d of ln T_b changes the intensity by a factor 1 + d x/(1 - e^-x), x = h nu/(k T_b)
        let mid = |a: &Axis| (a.nodes[0] * a.nodes[a.nodes.len() - 1]).sqrt();
        let bm = mid(&build.axes.b);
        let nu = l.lattice(bm).nodes();
        let cells = l.angles * (l.mus + 1);
        let wce = crate::consts::E * bm / (crate::consts::ME * crate::consts::C);
        let near: Vec<bool> = (0..nk).flat_map(|k| (0..l.angles).map(move |ia| (k, ia))).map(|(k, ia)| l.angle(2.0 * std::f64::consts::PI * nu[k] / wce, ia as f64) < 0.01).collect();
        let scale: Vec<f32> = (0..dim)
            .map(|i| {
                let (k, j) = (i / row, i % row);
                if i >= nk * row {
                    return 5.0; // ln T of the profile to tol/5
                }
                // blocks: emergent cells, deficit cells, depths (one row of angles)
                let ia = if j < 2 * cells * LANES { j % (cells * LANES) / LANES / (l.mus + 1) } else { (j - 2 * cells * LANES) / DEPTH };
                let near = if near[k * l.angles + ia] { 0.1 } else { 1.0 };
                let x = if j < cells * LANES && j % LANES == 0 { (crate::consts::H * nu[k] / (crate::consts::KB * mid(&build.axes.teff))).clamp(1.0, 40.0) } else { 1.0 };
                (near * x) as f32
            })
            .collect();
        let models = raw.len();
        let certificate = Self::unbalanced(build, &raw);
        let mut rest: Vec<Vec<f32>> = raw.into_par_iter().map(|r| Self::flatten(l, &r, finite).iter().zip(&scale).map(|(a, s)| a * s).collect()).collect();
        let size = |v: &[f32]| v.iter().fold(0.0f32, |m, x| m.max(x.abs()));
        let mut coef: Vec<Vec<f64>> = vec![vec![]; models];
        let mut q: Vec<Vec<f32>> = vec![];
        let mut dev: Vec<f32> = rest.par_iter().map(|v| size(v)).collect();
        let truncation = loop {
            let (m, d) = dev.iter().enumerate().fold((0, 0.0f32), |b, (i, &d)| if d > b.1 { (i, d) } else { b });
            if d as f64 <= tol || q.len() == models {
                break d as f64;
            }
            if std::env::var_os("NS_ATM_TRACE").is_some() {
                let (i, x) = rest[m].iter().enumerate().fold((0, 0.0f32), |b, (i, x)| if x.abs() > b.1.abs() { (i, *x) } else { b });
                let (k, j) = (i / row, i % row);
                let c = (j % (cells * LANES)) / LANES;
                eprintln!("basis {}: model {m} deviates by {x:.1e} at frequency {k} ({:.4e} keV), block {}, angle {}, mu {}, lane {}", q.len(), nu.get(k).map_or(0.0, |n| n * crate::consts::H / crate::consts::KEV), j / (cells * LANES), c / (l.mus + 1), c % (l.mus + 1), j % LANES);
            }
            let norm = rest[m].iter().map(|x| (*x as f64).powi(2)).sum::<f64>().sqrt();
            let e: Vec<f32> = rest[m].iter().map(|x| (*x as f64 / norm) as f32).collect();
            let c: Vec<(f64, f32)> = rest
                .par_iter_mut()
                .map(|v| {
                    let c: f64 = v.iter().zip(&e).map(|(a, b)| *a as f64 * *b as f64).sum();
                    v.iter_mut().zip(&e).for_each(|(a, b)| *a -= c as f32 * b);
                    (c, size(v))
                })
                .collect();
            for (i, (c, d)) in c.into_iter().enumerate() {
                coef[i].push(c);
                dev[i] = d;
            }
            // what is left of the chosen model is rounding
            dev[m] = 0.0;
            q.push(e);
        };
        let rank = q.len();
        let mut basis = vec![0.0; nk * row * rank];
        basis.par_chunks_mut(row * rank).enumerate().for_each(|(k, o)| {
            for r in 0..rank {
                for j in 0..row {
                    o[r * row + j] = q[r][k * row + j] / scale[k * row + j];
                }
            }
        });
        AtmGrid {
            axes: build.axes.clone(),
            layout: l.clone(),
            label: build.label.clone(),
            certificate,
            truncation,
            rank,
            coef: coef.concat(),
            tail: q.iter().flat_map(|q| q[nk * row..].iter().zip(&scale[nk * row..])).map(|(x, s)| (*x / *s) as f64).collect(),
            m: (build.config.m_top, build.config.m_bot),
            basis,
        }
    }
    pub fn rank(&self) -> usize {
        self.rank
    }
    /// Largest deviation of the reduced basis from any tabulated model.
    pub fn truncation(&self) -> f64 {
        self.truncation
    }
    /// Opacity source and boundary of the models.
    pub fn label(&self) -> &str {
        &self.label
    }
    /// Errors on models and rays that did not enter the grid.
    pub fn certificate(&self) -> &str {
        &self.certificate
    }
    /// Add to the certificate, which begins with the models accepted short of the tolerance.
    pub fn certify(&mut self, text: String) {
        self.certificate += &text;
    }

    /// Interpolate between models: one table for all directions and photon energies of a surface element.
    pub fn bind(&self, p: &ModelPoint) -> Result<Patch, AtmError> {
        let s = self.layout.lattice(self.axes.b.nodes[0]);
        self.bind_band(p, (s.nu_min, s.nu_max))
    }
    /// Coefficients of the basis for the azimuthal means and for the cos psi amplitudes.
    fn coefficients(&self, p: &ModelPoint) -> Result<(Vec<f64>, Vec<f64>), AtmError> {
        if !(p.theta_bn >= 0.0 && p.theta_bn <= FRAC_PI_2 * (1.0 + 1e-12)) {
            return Err(AtmError::Domain(format!("AtmGrid: theta_Bn = {} outside [0, pi/2]", p.theta_bn)));
        }
        let wt = self.axes.teff.weights(p.teff)?;
        let wb = self.axes.b.weights(p.b)?;
        let wg = self.axes.gravity.weights(p.gravity)?;
        let wy = match (&self.axes.column, p.column) {
            (None, Extent::SemiInfinite) => vec![1.0],
            (Some(a), Extent::Finite(y)) => a.weights(y)?,
            (a, c) => return Err(AtmError::Domain(format!("AtmGrid: column {c:?} asked of a grid of {} atmospheres", if a.is_some() { "finite" } else { "semi-infinite" }))),
        };
        let (even, odd) = inclination_weights(self.axes.theta, p.theta_bn);
        let n = self.rank;
        let (mut ce, mut co) = (vec![0.0f64; n], vec![0.0f64; n]);
        let mut m = 0;
        for b in &wb {
            for (e, o) in even.iter().zip(&odd) {
                for g in &wg {
                    for y in &wy {
                        for t in &wt {
                            let w = b * g * y * t;
                            let c = &self.coef[m * n..(m + 1) * n];
                            for r in 0..n {
                                ce[r] += w * e * c[r];
                                co[r] += w * o * c[r];
                            }
                            m += 1;
                        }
                    }
                }
            }
        }
        Ok((ce, co))
    }
    /// Temperature profile: (column mass in g/cm^2, T in K) from the top to the base.
    pub fn profile(&self, p: &ModelPoint) -> Result<Vec<(f64, f64)>, AtmError> {
        let (ce, _) = self.coefficients(p)?;
        let (x0, x1) = (self.m.0.ln(), if let Extent::Finite(y) = p.column { y.ln() } else { self.m.1.ln() });
        Ok((0..PROFILE)
            .map(|i| {
                let t: f64 = ce.iter().enumerate().map(|(r, c)| c * self.tail[r * TAIL + 1 + i]).sum();
                ((x0 + (x1 - x0) * i as f64 / (PROFILE - 1) as f64).exp(), p.teff * t.exp())
            })
            .collect())
    }
    /// The same for photon frequencies nu_lo .. nu_hi only, at a cost in proportion to the band.
    pub fn bind_band(&self, p: &ModelPoint, band: (f64, f64)) -> Result<Patch, AtmError> {
        let (ce, co) = self.coefficients(p)?;
        let n = self.rank;
        let ln_base = self.axes.column.as_ref().map(|_| ce.iter().enumerate().map(|(r, c)| c * self.tail[r * TAIL]).sum());
        let l = &self.layout;
        let mut out = Patch::blank(l, p.b, p.theta_bn, p.teff, ln_base, band)?;
        let (row, cells) = (Self::row(l, ln_base.is_some()), l.angles * (l.mus + 1));
        let (ce, co): (Vec<f32>, Vec<f32>) = (ce.iter().map(|c| *c as f32).collect(), co.iter().map(|c| *c as f32).collect());
        let mut acc = vec![0.0f32; row];
        for k in out.rows() {
            acc.fill(0.0);
            let block = &self.basis[k * row * n..(k + 1) * row * n];
            // SAFETY: `Patch::blank` has checked the processor
            unsafe { combine(&mut acc, block, &ce, &co, if ln_base.is_some() { 2 * cells * LANES } else { cells * LANES }) };
            out.fill(k, &acc, cells, LANES, DEPTH);
        }
        Ok(out)
    }

    pub fn save(&self, path: &Path) -> std::io::Result<()> {
        let mut w: Vec<u64> = vec![MAGIC];
        let axis = |w: &mut Vec<u64>, a: Option<&Axis>| {
            w.push(a.map_or(0, |a| a.nodes.len() as u64));
            w.extend(a.iter().flat_map(|a| &a.nodes).map(|x| x.to_bits()));
        };
        axis(&mut w, Some(&self.axes.teff));
        axis(&mut w, Some(&self.axes.b));
        axis(&mut w, Some(&self.axes.gravity));
        axis(&mut w, self.axes.column.as_ref());
        w.push(self.axes.theta as u64);
        let l = &self.layout;
        w.extend([l.below, l.above, l.angles, l.mus].map(|x| x as u64));
        w.extend([l.e_min, l.e_max, l.line, l.core, l.smooth, l.beam.0, l.beam.1, l.spread, l.side.0, l.side.1, self.truncation].map(f64::to_bits));
        for t in [&self.label, &self.certificate] {
            w.push(t.len() as u64);
            w.extend(t.as_bytes().chunks(8).map(|c| c.iter().enumerate().fold(0, |s, (i, b)| s | (*b as u64) << (8 * i))));
        }
        w.extend([self.m.0.to_bits(), self.m.1.to_bits(), self.rank as u64]);
        w.extend(self.coef.iter().chain(&self.tail).map(|x| x.to_bits()));
        w.push(self.basis.len() as u64);
        w.extend(self.basis.chunks(2).map(|c| c[0].to_bits() as u64 | (c.get(1).map_or(0, |x| x.to_bits()) as u64) << 32));
        write_words(path, w)
    }
    pub fn load(path: &Path) -> std::io::Result<AtmGrid> {
        let bad = |s: &str| std::io::Error::other(format!("atmosphere grid {}: {s}", path.display()));
        let w = read_words(path)?;
        let mut i = 1usize;
        let mut take = |n: usize| -> std::io::Result<&[u64]> {
            let s = w.get(i..i.checked_add(n).ok_or_else(|| bad("length"))?).ok_or_else(|| bad("truncated"))?;
            i += n;
            Ok(s)
        };
        if w[0] != MAGIC {
            return Err(bad("wrong format or version"));
        }
        let mut axes = vec![];
        for _ in 0..4 {
            let n = take(1)?[0] as usize;
            axes.push(Axis { nodes: take(n)?.iter().map(|x| f64::from_bits(*x)).collect() });
        }
        let column = axes.pop().filter(|a| !a.nodes.is_empty());
        let gravity = axes.pop().unwrap();
        let b = axes.pop().unwrap();
        let teff = axes.pop().unwrap();
        let theta = take(1)?[0] as usize;
        let n: Vec<usize> = take(4)?.iter().map(|x| *x as usize).collect();
        let f: Vec<f64> = take(11)?.iter().map(|x| f64::from_bits(*x)).collect();
        let layout = Layout { e_min: f[0], e_max: f[1], below: n[0], above: n[1], line: f[2], core: f[3], smooth: f[4], angles: n[2], beam: (f[5], f[6]), spread: f[7], side: (f[8], f[9]), mus: n[3] };
        let mut text = || -> std::io::Result<String> {
            let n = take(1)?[0] as usize;
            let b: Vec<u8> = take(n.div_ceil(8))?.iter().flat_map(|w| w.to_le_bytes()).take(n).collect();
            String::from_utf8(b).map_err(|_| bad("text"))
        };
        let (label, certificate) = (text()?, text()?);
        let axes = Axes { teff, b, theta, gravity, column };
        let m = (f64::from_bits(take(1)?[0]), f64::from_bits(take(1)?[0]));
        let rank = take(1)?[0] as usize;
        let coef = take(axes.count() * rank)?.iter().map(|x| f64::from_bits(*x)).collect();
        let tail = take(rank * TAIL)?.iter().map(|x| f64::from_bits(*x)).collect();
        let nb = take(1)?[0] as usize;
        if nb != Self::frequencies(&layout) * Self::row(&layout, axes.column.is_some()) * rank {
            return Err(bad("size of the basis"));
        }
        let mut basis: Vec<f32> = take(nb.div_ceil(2))?.iter().flat_map(|w| [f32::from_bits(*w as u32), f32::from_bits((*w >> 32) as u32)]).collect();
        basis.truncate(nb);
        Ok(AtmGrid { axes, layout, label, certificate, truncation: f[10], rank, coef, tail, m, basis })
    }
}
const MAGIC: u64 = u64::from_le_bytes(*b"nsatmgr2");

/// acc = sum_r c_r basis_r with c = ce for the azimuthal means and co for the cos psi amplitudes (lanes 2, 3 of
/// six) in the first `mixed` values, ce in the others.
#[target_feature(enable = "avx2,fma")]
fn combine(acc: &mut [f32], block: &[f32], ce: &[f32], co: &[f32], mixed: usize) {
    use std::arch::x86_64::*;
    let row = acc.len();
    assert!(mixed % LANES == 0 && mixed <= row && block.len() == row * ce.len() && ce.len() == co.len());
    let whole = mixed / 24 * 24;
    for r in 0..ce.len() {
        let b = &block[r * row..(r + 1) * row];
        let (e, o) = (ce[r], co[r]);
        let c0 = _mm256_setr_ps(e, e, o, o, e, e, e, e);
        let c1 = _mm256_setr_ps(o, o, e, e, e, e, o, o);
        let c2 = _mm256_setr_ps(e, e, e, e, o, o, e, e);
        let mut j = 0;
        while j < whole {
            // SAFETY: j + 24 <= whole <= row
            unsafe {
                let (a, b) = (acc.as_mut_ptr().add(j), b.as_ptr().add(j));
                _mm256_storeu_ps(a, _mm256_fmadd_ps(_mm256_loadu_ps(b), c0, _mm256_loadu_ps(a)));
                _mm256_storeu_ps(a.add(8), _mm256_fmadd_ps(_mm256_loadu_ps(b.add(8)), c1, _mm256_loadu_ps(a.add(8))));
                _mm256_storeu_ps(a.add(16), _mm256_fmadd_ps(_mm256_loadu_ps(b.add(16)), c2, _mm256_loadu_ps(a.add(16))));
            }
            j += 24;
        }
        while j < row {
            let c = if j < mixed && (j % LANES == 2 || j % LANES == 3) { o } else { e };
            acc[j] = b[j].mul_add(c, acc[j]);
            j += 1;
        }
    }
}

fn fnv(w: &[u64]) -> u64 {
    w.iter().fold(0xcbf2_9ce4_8422_2325, |h, x| (h ^ x).wrapping_mul(0x0000_0100_0000_01b3).rotate_left(29))
}
/// Words followed by their checksum; a reader never sees a half-written file.
pub(crate) fn write_words(path: &Path, mut w: Vec<u64>) -> std::io::Result<()> {
    w.push(fnv(&w));
    let tmp = path.with_extension(format!("tmp{}-{:?}", std::process::id(), std::thread::current().id()));
    std::fs::write(&tmp, w.iter().flat_map(|w| w.to_le_bytes()).collect::<Vec<u8>>())?;
    std::fs::rename(tmp, path)
}
pub(crate) fn read_words(path: &Path) -> std::io::Result<Vec<u64>> {
    let bad = |s: &str| std::io::Error::other(format!("{}: {s}", path.display()));
    let raw = std::fs::read(path)?;
    if raw.len() < 16 || raw.len() % 8 != 0 {
        return Err(bad("wrong length"));
    }
    let mut w: Vec<u64> = raw.chunks_exact(8).map(|c| u64::from_le_bytes(c.try_into().unwrap())).collect();
    let sum = w.pop().unwrap();
    if fnv(&w) != sum {
        return Err(bad("checksum mismatch"));
    }
    Ok(w)
}

const RAW: u64 = u64::from_le_bytes(*b"nsatmrw3");
impl Raw {
    pub fn save(&self, path: &Path) -> std::io::Result<()> {
        let mut w = vec![RAW, self.up.len() as u64, self.deficit.len() as u64, self.depth.len() as u64, self.ln_base.unwrap_or(f64::NAN).to_bits()];
        for c in self.up.iter().chain(&self.deficit).chain(&self.depth) {
            // two of the eight lanes are unused
            w.extend((0..3).map(|i| c[2 * i].to_bits() as u64 | (c[2 * i + 1].to_bits() as u64) << 32));
        }
        w.extend(self.profile.iter().map(|x| x.to_bits() as u64));
        w.push(self.error.to_bits());
        write_words(path, w)
    }
    pub fn load(path: &Path, layout: &Layout) -> std::io::Result<Raw> {
        let w = read_words(path)?;
        let n: Vec<usize> = w.get(1..4).unwrap_or(&[]).iter().map(|x| *x as usize).collect();
        if w[0] != RAW || n.len() < 3 || n[0] != layout.cells() || w.len() != 6 + 3 * (n[0] + n[1] + n[2]) + PROFILE {
            return Err(std::io::Error::other(format!("{}: not a table of this layout", path.display())));
        }
        let (cells, tail) = w[5..].split_at(3 * (n[0] + n[1] + n[2]));
        let (tail, error) = tail.split_at(PROFILE);
        let c: Vec<Cell> = cells.chunks_exact(3).map(|c| std::array::from_fn(|i| if i < 6 { f32::from_bits((c[i / 2] >> (32 * (i % 2))) as u32) } else { 0.0 })).collect();
        let b = f64::from_bits(w[4]);
        Ok(Raw { up: c[..n[0]].to_vec(), deficit: c[n[0]..n[0] + n[1]].to_vec(), depth: c[n[0] + n[1]..].to_vec(), ln_base: (!b.is_nan()).then_some(b), profile: tail.iter().map(|x| f32::from_bits(*x as u32)).collect(), error: f64::from_bits(error[0]) })
    }
}
