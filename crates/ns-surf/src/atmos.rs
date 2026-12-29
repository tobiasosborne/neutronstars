//! Hydrogen layers in radiative equilibrium over a condensed surface.
//!
//! * `CondensedBase`: the lower boundary that lane `atm` asks for.
//! * `Formal`: the emergent intensity of a solved layer in any direction.
//! * `LayerTable`: a grid of solved layers in (B, Theta_Bn, T_eff, column) and
//!   its interpolation, as a `SpectralModel` for the star kernel.

use crate::condensed::*;
use crate::consts::*;
use crate::kernel::SpectralModel;
use crate::quad::gauss_on;
use crate::surfaces::Condensed;
use ns_atm::medium::{Medium, ModeState};
use ns_atm::solver::*;
use ns_atm::transfer::{LowerBoundary, SurfaceOptics};
use rayon::prelude::*;
use std::f64::consts::PI;
use std::path::Path;

/// A condensed surface at a fixed field, as the base of a hydrogen layer
/// (rt.cond-inner-bc). The reflection is computed as if the wave came from
/// vacuum (rt.cond-approx-bc-vacuum-interface): the layer has |n - 1| << 1.
pub struct CondensedBase {
    pub surface: CondensedSurface,
    label: String,
}

impl CondensedBase {
    pub fn new(base: &Condensed, b: f64) -> CondensedBase {
        CondensedBase { surface: base.surface(b), label: base.label_text() }
    }
}

impl LowerBoundary for CondensedBase {
    fn label(&self) -> String {
        self.label.clone()
    }
    /// The layer is symmetric in phi, the surface is not. The transfer is linear
    /// and the light falling on the base is even in phi, so the even part of R
    /// gives the even part of the emergent light exactly, and the disc needs no
    /// more (see `Condensed::ratio`).
    fn optics(&self, nu: f64, _t: f64, mu: f64, phi: f64, theta_bn: f64) -> SurfaceOptics {
        let d = self.surface.dielectric(nu);
        let r = |p: f64| mode_reflectivity(&reflect_tensor(&d, mu, field_in_wave_frame(theta_bn, p)), mu, theta_bn, p);
        let (a, b) = (r(phi), r(-phi));
        SurfaceOptics { r: std::array::from_fn(|j| std::array::from_fn(|k| 0.5 * (a[j][k] + b[j][k]))) }
    }
}

/// Formal solution of a solved layer at one frequency: every mode along its own
/// ray, thermal emission and absorption, specular reflection at the base.
/// Scattering and conversion at the vacuum resonance are left out here; the
/// table restores the flux of the full transfer solution frequency by frequency.
pub struct Formal<'a> {
    pub m: &'a [f64],
    kappa: Vec<([f64; 3], ModeState)>,
    source: Vec<f64>,
    base: Option<&'a dyn LowerBoundary>,
    theta_bn: f64,
    nu: f64,
    t_base: f64,
}

impl<'a> Formal<'a> {
    pub fn new(atm: &'a Atmosphere, med: &dyn Medium, base: Option<&'a dyn LowerBoundary>, nu: f64) -> Formal<'a> {
        let vac = med.vacuum();
        let kappa = atm
            .temperature
            .iter()
            .zip(&atm.density)
            .map(|(t, rho)| {
                let r = med.response(nu, *rho, *t);
                (r.abs, ModeState::new(&r, &vac, med.field() > 0.0))
            })
            .collect();
        let source = atm.temperature.iter().map(|t| 0.5 * planck_nu(nu, *t)).collect();
        Formal { m: &atm.m, kappa, source, base, theta_bn: atm.spec.theta_bn, nu, t_base: *atm.temperature.last().unwrap() }
    }
    /// Optical depth increments between the depth nodes and above the first one,
    /// both modes, for a vertical ray at angle `c` = |cos theta_kB|.
    fn depths(&self, c: f64) -> Vec<[f64; 2]> {
        let k: Vec<[f64; 2]> = self
            .kappa
            .iter()
            .map(|(abs, ms)| ms.squares(c, 0.0).map(|e: [f64; 3]| (0..3).map(|a| e[a] * abs[a]).sum()))
            .collect();
        (0..k.len())
            .map(|i| {
                std::array::from_fn(|j| {
                    if i == 0 {
                        return 0.5 * k[0][j] * self.m[0];
                    }
                    // exact for a power law kappa m ~ m^p between the nodes
                    let (f0, f1) = (k[i - 1][j] * self.m[i - 1], k[i][j] * self.m[i]);
                    let p = (f1 / f0).ln();
                    let h = (self.m[i] / self.m[i - 1]).ln();
                    if p.abs() < 1e-6 { f0 * h } else { (f1 - f0) / p * h }
                })
            })
            .collect()
    }
    /// Emergent [X, O] intensity along (mu, phi).
    pub fn emergent(&self, mu: f64, phi: f64) -> [f64; 2] {
        let (st, ct) = self.theta_bn.sin_cos();
        self.along(mu, mu * ct + (1.0 - mu * mu).max(0.0).sqrt() * st * phi.cos())
    }
    /// The same along a ray at cosine `mu` to the normal and `c` to B. The opacity
    /// depends on `c` alone, so this is smooth in the inclination of the field at
    /// fixed (mu, c). A pair that no azimuth gives is legal: the ray through the
    /// layer is computed as asked, the base takes the nearest azimuth. The table
    /// needs such pairs as neighbours of real ones.
    pub fn along(&self, mu: f64, c: f64) -> [f64; 2] {
        assert!(mu > 0.0 && mu <= 1.0 && c.abs() <= 1.0 + 1e-9, "Formal: mu = {mu}, cos theta_kB = {c}");
        let (st, ct) = self.theta_bn.sin_cos();
        let up = self.depths(c.abs().min(1.0));
        let s2 = st * (1.0 - mu * mu).max(0.0).sqrt();
        let phi = if s2 > 1e-9 { ((c - mu * ct) / s2).clamp(-1.0, 1.0).acos() } else { 0.0 };
        // across one interval with a source linear in tau: I1 = I0 e^-d + a S0 + b S1
        let step = |i0: f64, s0: f64, s1: f64, d: f64| {
            let e = (-d).exp();
            let q = if d < 1e-3 { d * (0.5 - d / 6.0) } else { 1.0 - -(-d).exp_m1() / d };
            i0 * e + s1 * q + s0 * (1.0 - e - q)
        };
        let n = self.m.len();
        let mut i = [0.0; 2];
        match self.base {
            None => i = [self.source[n - 1]; 2],
            Some(b) if b.black() => i = [self.source[n - 1]; 2],
            Some(b) => {
                let dn = self.depths((c - 2.0 * mu * ct).abs().min(1.0));
                let mut inc = [0.0; 2];
                for j in 0..2 {
                    let mut v = self.source[0] * -(-dn[0][j] / mu).exp_m1();
                    for k in 1..n {
                        v = step(v, self.source[k - 1], self.source[k], dn[k][j] / mu);
                    }
                    inc[j] = v;
                }
                let r = b.optics(self.nu, self.t_base, mu, phi, self.theta_bn).r;
                for j in 0..2 {
                    i[j] = r[j][0] * inc[0] + r[j][1] * inc[1] + (1.0 - r[j][0] - r[j][1]) * self.source[n - 1];
                }
            }
        }
        for j in 0..2 {
            let mut v = i[j];
            for k in (1..n).rev() {
                v = step(v, self.source[k], self.source[k - 1], up[k][j] / mu);
            }
            i[j] = v * (-up[0][j] / mu).exp() + self.source[0] * -(-up[0][j] / mu).exp_m1();
        }
        i
    }
    /// Flux of both modes, erg s^-1 cm^-2 Hz^-1.
    pub fn flux(&self, n_mu: usize, n_phi: usize) -> f64 {
        let mut f = 0.0;
        for (mu, w) in gauss_on(n_mu, 0.0, 1.0) {
            for (phi, v) in gauss_on(n_phi, 0.0, PI) {
                let i = self.emergent(mu, phi);
                f += 2.0 * w * v * mu * (i[0] + i[1]);
            }
        }
        f
    }
}

/// Axes of the layer table.
pub const TABLE_B: (f64, f64, usize) = (1.45e12, 1.42, 13);
pub const TABLE_THETA: usize = 5;
pub const TABLE_T: (f64, f64, usize) = (1.6e5, 1.5, 6);
/// Hydrogen columns, g/cm^2, at gravity `TABLE_G`.
pub const TABLE_Y: [f64; 5] = [0.1, 0.3, 1.2, 4.0, 15.0];
/// Free-free depth goes as g y^2, so another gravity is the same layer with y
/// rescaled by sqrt(g/TABLE_G); scattering and the place of the vacuum
/// resonance are not covered by that scaling.
pub const TABLE_G: f64 = 1.6e14;
/// The tabulated quantity is I/B_nu(HARD T_eff): the X-ray spectrum of a layer
/// is harder than its effective temperature, and this ratio stays of order one.
pub const HARD: [f64; 5] = [1.3, 1.35, 1.5, 1.55, 1.6];
const MU: [f64; 7] = [0.004, 0.08, 0.22, 0.42, 0.64, 0.84, 1.0];
/// Angles between k and B, rad: rays within `PENCIL` of B carry 5e-4 of the
/// hemisphere and are given the value at `PENCIL`.
const PENCIL: f64 = 0.03;
const KB_ANGLE: [f64; 13] = [PENCIL, 0.065, 0.13, 0.26, 0.5, 0.9, 0.5 * PI, PI - 0.9, PI - 0.5, PI - 0.26, PI - 0.13, PI - 0.065, PI - PENCIL];
const NK: usize = KB_ANGLE.len();
const KEV: f64 = 1e3 * EV;
/// Energies below and above the proton-cyclotron line.
const NE: (usize, usize) = (40, 60);
/// Half-width of the line core, in ln E, that the table bridges. In the core
/// itself the light comes from the outermost layer at 1e4 K and is black. The
/// field varies by a factor 2 over the star, so the core is smeared anyway and
/// bridging it moves the flux by at most this fraction near the line.
const CORE: f64 = 0.012;
const E_RANGE: (f64, f64) = (1.95e-3, 2.7);
/// Down to here ln(I/B_nu) is continued along its tangent in ln E. At 1+z = 1.13
/// that is the light beyond 7200 A at Earth, 0.2 % of the F606W band; at
/// 1.08 it is 6 %. Error of the continuation: see `red_end_over_the_table`.
const E_RED: f64 = 1.2e-3;
const N_E: usize = NE.0 + NE.1 + 2;
/// Values of one (B, Theta, mu, c) node: [column][T][energy][mode]
const BLOCK: usize = TABLE_Y.len() * TABLE_T.2 * N_E * 2;

/// Numerical resolution of the table. The balance of a transparent node that sits in a
/// vacuum resonance often cannot be met better than 1e-2 (0.4 % in its
/// temperature) on the usual frequency grid, with the flux right to 1e-3; the solver would
/// double the grid up to five times. Error in the spectrum: `a_loose_balance_does_not_move_the_spectrum`.
pub fn layer_config() -> SolverConfig {
    SolverConfig { tol: 1e-2, elements: 20, rings: 6, parallel: false, ..Default::default() }
}
/// Doublings of the frequency grid `solve_layer` tries. Lane atm's own driver goes to five; it
/// keeps the transfer systems of all frequencies, 32 times as many, in memory.
const DOUBLINGS: u32 = 1;
/// Errors of (flux, energy balance of a node) up to which the best iterate is
/// taken when none meets the tolerance.
const ACCEPT: (f64, f64) = (1e-2, 3e-2);

/// One layer from a neighbour's ln T profile, or from the grey one. Starting there
/// skips the solver's coarse problem and its own strict tolerance.
pub fn solve_layer(med: &dyn Medium, base: &dyn LowerBoundary, spec: &ModelSpec, cfg: &SolverConfig, warm: Option<&[f64]>) -> Result<Atmosphere, String> {
    let clock = std::time::Instant::now();
    let mut best: Option<(f64, Atmosphere)> = None;
    for k in 0..=DOUBLINGS {
        let f = f64::from(1u32 << k);
        let c = SolverConfig { nu_panels: cfg.nu_panels * f, coarse_nu: (cfg.coarse_nu.0, cfg.coarse_nu.1 * f), ..cfg.clone() };
        let problem = |c: &SolverConfig| Problem::new(med, Some(base), spec, c).map_err(|e| e.to_string());
        let coarse = problem(&SolverConfig { rings: 4, azimuths: 4, nu_order: c.coarse_nu.0, nu_panels: c.coarse_nu.1, double_gauss: true, ..c.clone() })?;
        let mut starts: Vec<Vec<f64>> = if k == 0 { warm.map(|w| w.to_vec()).into_iter().collect() } else { best.iter().map(|b| b.1.theta.clone()).collect() };
        starts.push(problem(&c)?.grey_start());
        for mut theta in starts {
            let p = problem(&c)?;
            let mut report = Report::default();
            // No preconditioner is carried over from an earlier start: each one builds its own.
            let done = p.newton(&mut theta, &coarse, &mut None, c.tol, c.max_newton, &mut report).is_ok();
            // in units of what is accepted
            let err = (report.flux_error / ACCEPT.0).max(report.equilibrium_error / ACCEPT.1);
            if !err.is_finite() || (!done && best.as_ref().is_some_and(|b| b.0 <= err)) {
                continue;
            }
            (report.label, report.frequencies, report.lines) = (format!("{}; base: {}", med.label(), base.label()), p.nus.len(), p.lines.count());
            (report.refinements, report.seconds) = (k as usize, clock.elapsed().as_secs_f64());
            let m: Vec<f64> = p.mesh.nodes().iter().map(|x| x.exp()).collect();
            let temperature: Vec<f64> = theta.iter().map(|t| t.exp()).collect();
            let density = m.iter().zip(&temperature).map(|(m, t)| med.density(spec.gravity * m, *t)).collect();
            let atm = Atmosphere { spec: *spec, mesh: p.mesh, m, theta, temperature, density, report, lines: p.lines, conversion: c.conversion };
            if done {
                return Ok(atm);
            }
            best = Some((err, atm));
        }
    }
    match best {
        Some((err, a)) if err <= 1.0 => Ok(a),
        b => Err(format!("solve_layer: {spec:?} at B = {:e} G: best (flux, balance) error {:?}, accepted {ACCEPT:?}", med.field(), b.map(|b| (b.1.report.flux_error, b.1.report.equilibrium_error)))),
    }
}
/// The photon frequencies of the table at field `b`.
pub fn table_frequencies(b: f64) -> Vec<f64> {
    (0..N_E).map(|i| kev_to_hz(table_energy(b, i))).collect()
}
fn e_cp(b: f64) -> f64 {
    HBAR * ns_micro::constants::omega_cp(b) / KEV
}
/// Energy, keV, of table point `i` at field b: the grid is pinned to the line.
fn table_energy(b: f64, i: usize) -> f64 {
    let (lo, hi) = (e_cp(b) * (-CORE).exp(), e_cp(b) * CORE.exp());
    if i <= NE.0 {
        lo * (E_RANGE.0 / lo).powf((1.0 - i as f64 / NE.0 as f64).powf(1.5))
    } else {
        hi * (E_RANGE.1 / hi).powf(((i - NE.0 - 1) as f64 / NE.1 as f64).powf(1.5))
    }
}
/// First point and weights of the cubic in energy; no stencil crosses the line.
fn energy_stencil(b: f64, e: f64) -> (usize, [f64; 4]) {
    assert!(e >= E_RED && e <= E_RANGE.1 * (1.0 + 1e-9), "LayerTable: {e} keV outside {E_RED}..{}", E_RANGE.1);
    let c = e_cp(b);
    if e < E_RANGE.0 {
        // tangent at the edge, x being the node coordinate of the branch below
        let lo = (E_RANGE.0 / (c * (-CORE).exp())).ln();
        let d = NE.0 as f64 / (1.5 * lo) * -(e / E_RANGE.0).ln();
        return (0, [1.0 - 11.0 / 6.0 * d, 3.0 * d, -1.5 * d, d / 3.0]);
    }
    let (off, n, x) = if e < c {
        let lo = c * (-CORE).exp();
        (0, NE.0, NE.0 as f64 * (1.0 - ((e / lo).ln() / (E_RANGE.0 / lo).ln()).max(0.0).powf(1.0 / 1.5)))
    } else {
        let hi = c * CORE.exp();
        (NE.0 + 1, NE.1, NE.1 as f64 * ((e / hi).ln() / (E_RANGE.1 / hi).ln()).max(0.0).powf(1.0 / 1.5))
    };
    let i = (x.floor() as isize - 1).clamp(0, n as isize - 3) as usize;
    (off + i, uniform4(x - i as f64))
}
fn uniform4(x: f64) -> [f64; 4] {
    let (a0, a1, a2, a3) = (x, x - 1.0, x - 2.0, x - 3.0);
    [-a1 * a2 * a3 / 6.0, a0 * a2 * a3 / 2.0, -a0 * a1 * a3 / 2.0, a0 * a1 * a2 / 6.0]
}
/// Stencil on a geometric axis (first, ratio, count).
fn geometric4(a: (f64, f64, usize), v: f64, what: &str) -> (usize, [f64; 4]) {
    let x = (v / a.0).ln() / a.1.ln();
    assert!(x > -1e-6 && x < (a.2 - 1) as f64 + 1e-6, "LayerTable: {what} = {v:.4e} outside {:.3e}..{:.3e}", a.0, a.0 * a.1.powi(a.2 as i32 - 1));
    let i = (x.floor() as isize - 1).clamp(0, a.2 as isize - 4) as usize;
    (i, uniform4(x - i as f64))
}
fn lagrange(nodes: &[f64], x: f64) -> Vec<f64> {
    (0..nodes.len()).map(|i| (0..nodes.len()).filter(|k| *k != i).map(|k| (x - nodes[k]) / (nodes[i] - nodes[k])).product()).collect()
}
/// ln(I_j / B_nu(HARD T_eff)), j = X, O, of hydrogen layers in radiative
/// equilibrium over one condensed base.
pub struct LayerTable {
    pub base: String,
    /// field nodes present: (first field, ratio, count)
    pub axis_b: (f64, f64, usize),
    v: Vec<f32>,
}

impl LayerTable {
    /// Fill the part of the table that belongs to field node `ib`:
    /// `f(b, theta, column index, T_eff, dirs) -> [direction][energy][mode]`.
    pub fn slab(ib: usize, f: &(dyn Fn(f64, f64, usize, &[f64], &[(f64, f64)]) -> Vec<Vec<f64>> + Sync)) -> Vec<f32> {
        let b = TABLE_B.0 * TABLE_B.1.powi(ib as i32);
        let dirs: Vec<(f64, f64)> = MU.iter().flat_map(|m| KB_ANGLE.iter().map(move |a| (*m, a.cos()))).collect();
        let temps: Vec<f64> = (0..TABLE_T.2).map(|i| TABLE_T.0 * TABLE_T.1.powi(i as i32)).collect();
        let jobs: Vec<(usize, usize)> = (0..TABLE_THETA).flat_map(|i| (0..TABLE_Y.len()).map(move |j| (i, j))).collect();
        let part: Vec<Vec<Vec<f64>>> = jobs.par_iter().map(|&(i, iy)| f(b, 0.5 * PI * i as f64 / (TABLE_THETA - 1) as f64, iy, &temps, &dirs)).collect();
        let mut v = vec![0.0f32; TABLE_THETA * dirs.len() * BLOCK];
        for (&(i, iy), p) in jobs.iter().zip(&part) {
            assert_eq!(p.len(), temps.len());
            for (it, p) in p.iter().enumerate() {
                assert_eq!(p.len(), dirs.len() * N_E * 2);
                for (id, row) in p.chunks_exact(N_E * 2).enumerate() {
                    let o = (i * dirs.len() + id) * BLOCK + (iy * TABLE_T.2 + it) * N_E * 2;
                    v[o..o + N_E * 2].iter_mut().zip(row).for_each(|(a, b)| *a = *b as f32);
                }
            }
        }
        assert!(v.iter().all(|x| x.is_finite()), "LayerTable: non-finite value at B = {b:.3e}");
        v
    }
    /// `first`: index of the first slab on the field axis `TABLE_B`.
    pub fn from_slabs(base: String, first: usize, slabs: Vec<Vec<f32>>) -> LayerTable {
        assert!(slabs.len() >= 4 && first + slabs.len() <= TABLE_B.2 && slabs.iter().all(|s| s.len() == TABLE_THETA * MU.len() * NK * BLOCK), "LayerTable: slab shapes");
        LayerTable { base, axis_b: (TABLE_B.0 * TABLE_B.1.powi(first as i32), TABLE_B.1, slabs.len()), v: slabs.concat() }
    }
    /// Solve every model of one field node with lane atm's transfer code.
    /// Columns are followed in T_eff, each solution starting the next.
    pub fn solve_slab(ib: usize, base: &Condensed, med: &dyn Medium, log: &(dyn Fn(String) + Sync)) -> Vec<f32> {
        let b = TABLE_B.0 * TABLE_B.1.powi(ib as i32);
        // `partial::sound_field` may sit a few parts in 1e7 off the node
        assert!((med.field() / b - 1.0).abs() < 1e-5, "solve_slab: medium at {} G, node at {b} G", med.field());
        let iron = CondensedBase::new(base, b);
        Self::slab(ib, &|b, theta_bn, iy, temps, dirs| {
            let mut start: Option<(Vec<f64>, f64)> = None;
            let clock = std::time::Instant::now();
            let mut effort = vec![];
            let chain = temps
                .iter()
                .map(|&teff| {
                    let spec = ModelSpec { teff, gravity: TABLE_G, theta_bn, column: Extent::Finite(TABLE_Y[iy]) };
                    let cfg = layer_config();
                    let warm = start.as_ref().map(|(th, t)| th.iter().map(|x| x + (teff / t).ln()).collect::<Vec<_>>());
                    let usual = solve_layer(med, &iron, &spec, &cfg, warm.as_deref()).ok();
                    // only a profile on the usual mesh can start the next model
                    start = usual.as_ref().map(|a| (a.theta.clone(), teff));
                    let atm = usual
                        .or_else(|| {
                            log(format!("B {b:.3e} theta {theta_bn:.2} y {} T {teff:.3e}: finer mesh", TABLE_Y[iy]));
                            solve_layer(med, &iron, &spec, &SolverConfig { elements: 28, ..cfg.clone() }, None).ok()
                        })
                        .unwrap_or_else(|| panic!("LayerTable: no solution at B = {b:.3e}, theta = {theta_bn}, y = {}, T_eff = {teff:.3e}", TABLE_Y[iy]));
                    effort.push(format!("{:.0}s x{} {:.0e}", atm.report.seconds, 1 << atm.report.refinements, atm.report.flux_error.max(atm.report.equilibrium_error)));
                    layer_spectrum(&atm, med, &iron, HARD[iy] * teff, dirs)
                })
                .collect();
            log(format!("theta {theta_bn:.2} y {}: {:.0} s; time, grid, balance: {}", TABLE_Y[iy], clock.elapsed().as_secs_f64(), effort.join(", ")));
            chain
        })
    }
    pub fn save_slab(path: &Path, v: &[f32]) {
        let b: Vec<u8> = v.iter().flat_map(|x| x.to_le_bytes()).collect();
        let tmp = path.with_extension("tmp");
        std::fs::write(&tmp, b).and_then(|_| std::fs::rename(&tmp, path)).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    }
    /// "free-partial": base, ions free or fixed, and matter of the layer, partially
    /// or fully ionised hydrogen.
    pub fn parse(name: &str) -> (Ions, &'static str) {
        let (base, matter) = name.split_once('-').unwrap_or_else(|| panic!("LayerTable: {name} is not BASE-MATTER"));
        (
            match base { "free" => Ions::Free, "fixed" => Ions::Fixed, _ => panic!("LayerTable: base {base}") },
            match matter { "partial" => "partially ionised H", "ionised" => "fully ionised H", _ => panic!("LayerTable: matter {matter}") },
        )
    }
    /// The longest run of field nodes solved so far in `dir` by the bin
    /// `layer_table`. Fields outside the run are refused by the interpolation.
    pub fn load(dir: &Path, name: &str) -> LayerTable {
        let (ions, matter) = LayerTable::parse(name);
        let have: Vec<Option<Vec<f32>>> = (0..TABLE_B.2).map(|i| LayerTable::load_slab(&dir.join(format!("{name}_{i:02}.slab")))).collect();
        let run = |i: usize| have[i..].iter().take_while(|s| s.is_some()).count();
        let first = (0..TABLE_B.2).max_by_key(|i| (run(*i), TABLE_B.2 - i)).unwrap();
        let n = run(first);
        assert!(n >= 4, "no layer table {name} in {}: run bin layer_table", dir.display());
        LayerTable::from_slabs(format!("{matter} over {}", Condensed::iron(ions, 1.0).label_text()), first, have.into_iter().skip(first).take(n).flatten().collect())
    }
    pub fn load_slab(path: &Path) -> Option<Vec<f32>> {
        let b = std::fs::read(path).ok()?;
        (b.len() == 4 * TABLE_THETA * MU.len() * NK * BLOCK).then(|| b.chunks_exact(4).map(|c| f32::from_le_bytes(c.try_into().unwrap())).collect())
    }

    /// I_j/B_nu(HARD T) for all columns: `out[column][T][nu][mode]`, even in phi.
    pub fn modes(&self, nu: &[f64], temps: &[f64], b: f64, theta_bn: f64, mu: f64, phi: f64, out: &mut [f64]) {
        let (nt, ne) = (temps.len(), nu.len());
        assert_eq!(out.len(), TABLE_Y.len() * nt * ne * 2);
        assert!((MU[0]..=1.0).contains(&mu), "LayerTable: mu = {mu}");
        // the field axis has no sign: Theta > pi/2 is the reversed field
        let c = mu * theta_bn.cos() + (1.0 - mu * mu).max(0.0).sqrt() * theta_bn.sin() * phi.cos();
        let (th, c) = if theta_bn > 0.5 * PI { (PI - theta_bn, -c) } else { (theta_bn, c) };
        let (ib, wb) = geometric4(self.axis_b, b, "B");
        let nodes: Vec<f64> = (0..TABLE_THETA).map(|i| 0.5 * PI * i as f64 / (TABLE_THETA - 1) as f64).collect();
        let wt = lagrange(&nodes, th);
        let im = MU.partition_point(|m| *m <= mu).saturating_sub(2).min(MU.len() - 4);
        let wm = lagrange(&MU[im..im + 4], mu);
        // ln tan(theta_kB/2): the nodes are nearly equidistant, a pencil beam is a smooth step
        let u = |a: f64| (0.5 * a).tan().ln();
        let x = u(c.clamp(-1.0, 1.0).acos().clamp(PENCIL, PI - PENCIL));
        let knots = KB_ANGLE.map(u);
        let ic = knots.partition_point(|k| *k <= x).saturating_sub(2).min(NK - 4);
        let wc = lagrange(&knots[ic..ic + 4], x);
        let mut a = vec![0.0f32; BLOCK];
        for (i, wb) in wb.iter().enumerate() {
            for (j, wt) in wt.iter().enumerate() {
                for (k, wm) in wm.iter().enumerate() {
                    for (l, wc) in wc.iter().enumerate() {
                        let w = (wb * wt * wm * wc) as f32;
                        let o = (((ib + i) * TABLE_THETA + j) * MU.len() + im + k) * NK + ic + l;
                        a.iter_mut().zip(&self.v[o * BLOCK..(o + 1) * BLOCK]).for_each(|(a, v)| *a += w * v);
                    }
                }
            }
        }
        let st: Vec<_> = temps.iter().map(|t| geometric4(TABLE_T, *t, "T_eff")).collect();
        let se: Vec<_> = nu.iter().map(|n| energy_stencil(b, H_PLANCK * n / KEV)).collect();
        for iy in 0..TABLE_Y.len() {
            for (it, (i0, wt)) in st.iter().enumerate() {
                for (e, (e0, we)) in se.iter().enumerate() {
                    for j in 0..2 {
                        let mut s = 0.0;
                        for (p, wt) in wt.iter().enumerate() {
                            for (q, we) in we.iter().enumerate() {
                                s += wt * we * a[((iy * TABLE_T.2 + i0 + p) * N_E + e0 + q) * 2 + j] as f64;
                            }
                        }
                        out[((iy * nt + it) * ne + e) * 2 + j] = s.exp();
                    }
                }
            }
        }
    }
}

/// A local flux spectrum as an X-ray astronomer sees it: temperature and
/// dilution of the blackbody that fits it between 0.18 and 0.84 keV (0.15 to 0.7
/// at Earth), weighted by photons behind N_H = 1e20, and the rms of ln F.
pub fn xray_blackbody(flux: &dyn Fn(f64) -> f64, teff: f64) -> (f64, f64, f64) {
    let e: Vec<f64> = (0..23).map(|i| 0.18 + 0.03 * i as f64).collect();
    let f: Vec<f64> = e.iter().map(|e| flux(*e)).collect();
    let w: Vec<f64> = e.iter().zip(&f).map(|(e, f)| f / e * (-0.0012 / e.powi(3)).exp()).collect();
    let bb = |e: f64, t: f64| PI * planck_nu(kev_to_hz(e), t);
    let sum = |g: &dyn Fn(usize) -> f64| (0..e.len()).map(|i| w[i] * g(i)).sum::<f64>() / w.iter().sum::<f64>();
    let fit = |t: f64| {
        let r = |i: usize| (f[i] / bb(e[i], t)).ln();
        let a = sum(&r);
        (a, sum(&|i| (r(i) - a).powi(2)))
    };
    let (p, _) = crate::infer::nelder_mead(&mut |p: &[f64]| fit(p[0].exp()).1, &[(1.4 * teff).ln()], &[0.1], 1e-14, 2000);
    let (a, v) = fit(p[0].exp());
    (p[0].exp(), a.exp(), v.sqrt())
}

/// Radius at infinity of a star with one surface everywhere, from energy alone
/// (surface.energy-budget-radius): its X-rays look like a blackbody of radius
/// `r_x`, its optical flux is `excess` times that blackbody's, and its optical
/// brightness temperature is `kappa` T_eff.
pub fn energy_budget_radius(r_x: f64, excess: f64, kappa: f64) -> f64 {
    assert!(r_x > 0.0 && excess > 0.0 && kappa > 0.0, "energy_budget_radius: {r_x}, {excess}, {kappa}");
    r_x * (excess / kappa).powf(2.0 / 3.0)
}

/// ln(I_j/B_nu(t_ref)) of a solved layer at the table energies: directions from
/// the formal solution, flux at every energy from the full transfer.
pub fn layer_spectrum(atm: &Atmosphere, med: &dyn Medium, base: &dyn LowerBoundary, t_ref: f64, dirs: &[(f64, f64)]) -> Vec<f64> {
    let b = med.field();
    let mut out = vec![0.0; dirs.len() * N_E * 2];
    let mut fix = 0.0;
    for i in 0..N_E {
        let nu = kev_to_hz(table_energy(b, i));
        let f = Formal::new(atm, med, Some(base), nu);
        // beyond 40 kT_eff nothing is emitted: the last ratio is kept there
        if H_PLANCK * nu < 40.0 * K_B * atm.spec.teff {
            fix = (atm.flux(med, Some(base), nu) / f.flux(16, 12)).ln();
            assert!(fix.abs() < 2.0, "layer_spectrum: transfer and formal flux differ by exp({fix}) at {} keV, B = {b:.3e}, {:?}", table_energy(b, i), atm.spec);
        }
        // ln B_nu without overflow at the Wien end
        let x = H_PLANCK * nu / (K_B * t_ref);
        let lb = (2.0 * H_PLANCK * nu.powi(3) / (C_LIGHT * C_LIGHT)).ln() - x - (-(-x).exp()).ln_1p();
        for (d, (mu, c)) in dirs.iter().enumerate() {
            let v = f.along(*mu, *c);
            for j in 0..2 {
                out[(d * N_E + i) * 2 + j] = v[j].max(1e-290).ln() + fix - lb;
            }
        }
    }
    out
}

impl SpectralModel for LayerTable {
    fn ratio(&self, _: &[f64], _: f64, _: f64, _: f64, _: f64, _: f64, _: &mut [f64]) {
        unreachable!("LayerTable is a family: use `ratios`")
    }
    fn variants(&self) -> usize {
        TABLE_Y.len()
    }
    fn hardening(&self, variant: usize) -> f64 {
        HARD[variant]
    }
    fn ratios(&self, nu: &[f64], temps: &[f64], b: f64, theta_bn: f64, mu: f64, phi_k: f64, out: &mut [f64]) {
        let mut m = vec![0.0; 2 * out.len()];
        self.modes(nu, temps, b, theta_bn, mu, phi_k, &mut m);
        out.iter_mut().zip(m.chunks_exact(2)).for_each(|(o, m)| *o = m[0] + m[1]);
    }
    fn temperatures(&self) -> Vec<f64> {
        let (a, b) = (TABLE_T.0, TABLE_T.0 * TABLE_T.1.powi(TABLE_T.2 as i32 - 1));
        (0..10).map(|i| a * (b / a * (1.0 - 1e-9)).powf(i as f64 / 9.0)).collect()
    }
    fn label(&self) -> String {
        format!("equilibrium layer of {}", self.base)
    }
    fn variant_label(&self, i: usize) -> String {
        format!("{} y={} g/cm2", self.label(), TABLE_Y[i])
    }
}

/// One solved patch spread over the whole star: the star of the published
/// atmosphere fits, one field, one effective temperature and flux/pi in every
/// direction. The spectra come from bin `re_layer patch=FILE`.
pub struct Patch {
    ln_nu: Vec<f64>,
    temps: Vec<f64>,
    /// ln F_nu/(pi B_nu(PATCH_HARD T)), [temperature][frequency]
    ln_j: Vec<Vec<f64>>,
    label: String,
}

/// The Planck function that multiplies a patch's tabulated ratio is taken at
/// this multiple of T_eff, close to the X-ray colour of a layer.
pub const PATCH_HARD: f64 = 1.45;

impl Patch {
    /// Lines `T_eff nu F_nu` in any order, one frequency grid for all temperatures.
    pub fn parse(label: &str, text: &str) -> Patch {
        let mut rows: Vec<[f64; 3]> = text.lines().filter(|l| !l.starts_with('#')).map(|l| {
            let v: Vec<f64> = l.split_whitespace().map(|x| x.parse().unwrap_or_else(|_| panic!("Patch {label}: {l}"))).collect();
            assert!(v.len() == 3 && v.iter().all(|x| *x > 0.0 && x.is_finite()), "Patch {label}: {l}");
            [v[0], v[1], v[2]]
        }).collect();
        rows.sort_by(|a, b| (a[0], a[1]).partial_cmp(&(b[0], b[1])).unwrap());
        let mut temps: Vec<f64> = rows.iter().map(|r| r[0]).collect();
        temps.dedup();
        let n = rows.len() / temps.len();
        assert!(n >= 4 && n * temps.len() == rows.len(), "Patch {label}: {} rows for {} temperatures", rows.len(), temps.len());
        let ln_nu: Vec<f64> = rows[..n].iter().map(|r| r[1].ln()).collect();
        assert!(ln_nu.windows(2).all(|w| w[1] > w[0]), "Patch {label}: a frequency occurs twice");
        let ln_j = rows.chunks_exact(n).map(|c| {
            assert!(c.iter().zip(&rows[..n]).all(|(a, b)| a[0] == c[0][0] && a[1] == b[1]), "Patch {label}: frequency grids differ");
            c.iter().map(|r| (r[2] / (std::f64::consts::PI * planck_nu(r[1], PATCH_HARD * r[0]))).ln()).collect()
        }).collect();
        Patch { ln_nu, temps, ln_j, label: label.into() }
    }
    pub fn load(path: &Path) -> Patch {
        let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
        Patch::parse(&path.file_stem().unwrap().to_string_lossy(), &text)
    }
}

impl SpectralModel for Patch {
    fn ratio(&self, nu: &[f64], t: f64, _: f64, _: f64, _: f64, _: f64, out: &mut [f64]) {
        let it = self.temps.iter().position(|x| (x / t - 1.0).abs() < 1e-9).unwrap_or_else(|| panic!("Patch {}: T = {t} K is no node", self.label));
        let n = self.ln_nu.len();
        for (o, nu) in out.iter_mut().zip(nu) {
            let l = nu.ln();
            assert!(l >= self.ln_nu[0] - 1e-9 && l <= self.ln_nu[n - 1] + 1e-9, "Patch {}: nu = {nu:e} Hz outside the table", self.label);
            let i = self.ln_nu.partition_point(|x| *x <= l).clamp(1, n - 1);
            let w = (l - self.ln_nu[i - 1]) / (self.ln_nu[i] - self.ln_nu[i - 1]);
            *o = (self.ln_j[it][i - 1] * (1.0 - w) + self.ln_j[it][i] * w).exp();
        }
    }
    fn temperatures(&self) -> Vec<f64> {
        self.temps.clone()
    }
    fn label(&self) -> String {
        format!("patch {}", self.label)
    }
    fn hardening(&self, _: usize) -> f64 {
        PATCH_HARD
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::layer::{G_REF, ThinLayer};
    use ns_atm::ionised::IonisedMicro;
    use ns_atm::transfer::BlackBase;

    /// The transfer code of lane atm with a constant temperature against the
    /// closed form of `layer`: two codes, one reflecting base.
    #[test]
    fn isothermal_column_in_the_transfer_code_equals_kirchhoff() {
        let (b, t, th) = (2e13, 6e5, 0.6f64);
        let base = Condensed::iron(Ions::Free, 1.0);
        let bound = CondensedBase::new(&base, b);
        let med = IonisedMicro::new(b, true);
        let y = 0.1;
        let spec = ModelSpec { teff: t, gravity: G_REF, theta_bn: th, column: Extent::Finite(y) };
        let cfg = SolverConfig { rings: 12, azimuths: 8, ..Default::default() };
        let p = Problem::new(&med, Some(&bound), &spec, &cfg).unwrap();
        let n = p.mesh.n_nodes();
        let theta = vec![t.ln(); n];
        let atm = Atmosphere { spec, mesh: p.mesh.clone(), m: vec![0.0; n], theta, temperature: vec![t; n], density: vec![0.0; n], report: Default::default(), lines: p.lines.clone(), conversion: p.conversion };
        let layer = ThinLayer::new(base, &[y]);
        let mut worst = 0.0f64;
        println!("flux of an isothermal layer, y = {y}, B = {b:.0e} G, theta_Bn = {th}, over pi B_nu:");
        for e in [0.004, 0.02, 0.06, 0.3, 0.6] {
            let nu = kev_to_hz(e);
            let mut j = [0.0];
            let mut want = 0.0;
            for (mu, w) in gauss_on(24, 0.0, 1.0) {
                for (phi, v) in gauss_on(24, 0.0, std::f64::consts::PI) {
                    layer.emissivities(&[nu], &[t], b, th, mu, phi, &mut j);
                    want += 2.0 * mu * w * v / std::f64::consts::PI * j[0];
                }
            }
            let got = atm.flux(&med, Some(&bound), nu) / (std::f64::consts::PI * planck_nu(nu, t));
            println!("   {e} keV: expected {want:.5} [Kirchhoff, no scattering], computed {got:.5}, tol 0.01");
            worst = worst.max((got - want).abs());
        }
        assert!(worst < 0.01, "worst {worst}");
    }

    /// Our formal solution against the emergent intensities and fluxes of lane
    /// atm on a temperature profile with a strong gradient.
    #[test]
    fn formal_solution_against_the_transfer_code() {
        let b = 2e13;
        let med = IonisedMicro::new(b, true);
        let spec = ModelSpec { teff: 5e5, gravity: G_REF, theta_bn: 0.6, column: Extent::Finite(1.0) };
        let cfg = SolverConfig::default();
        let iron = CondensedBase::new(&Condensed::iron(Ions::Free, 1.0), b);
        let mut worst = [0.0f64; 2];
        for (name, base) in [("black", &BlackBase as &dyn LowerBoundary), ("iron, free ions", &iron)] {
            let p = Problem::new(&med, Some(base), &spec, &cfg).unwrap();
            // T from 1.5e5 K at the top to 7e5 K at the base
            let theta: Vec<f64> = p.mesh.nodes().iter().map(|x| (1.5e5 + 5.5e5 * (0.5 * x).exp()).ln()).collect();
            let m: Vec<f64> = p.mesh.nodes().iter().map(|x| x.exp()).collect();
            let temperature: Vec<f64> = theta.iter().map(|t| t.exp()).collect();
            let density = m.iter().zip(&temperature).map(|(m, t)| med.density(G_REF * m, *t)).collect();
            let atm = Atmosphere { spec, mesh: p.mesh.clone(), m, theta, temperature, density, report: Default::default(), lines: p.lines.clone(), conversion: p.conversion };
            for e in [0.004, 0.03, 0.4] {
                let nu = kev_to_hz(e);
                let f = Formal::new(&atm, &med, Some(base), nu);
                let (want, got) = (atm.flux(&med, Some(base), nu), f.flux(24, 12));
                println!("{name}, {e} keV: flux expected {want:.4e} [ns-atm], computed {got:.4e}, error {:+.2e}, tol 0.03", got / want - 1.0);
                worst[0] = worst[0].max((got / want - 1.0).abs());
                if base.black() {
                    let dirs = [(0.95, 0.4), (0.5, 2.0), (0.2, 1.2)];
                    for (d, w) in dirs.iter().zip(atm.emergent(&med, Some(base), nu, &dirs).unwrap()) {
                        let g = f.emergent(d.0, d.1);
                        println!("   mu {}, phi {}: X, O expected {:.4e} {:.4e}, computed {:.4e} {:.4e}, tol 0.03 of the sum", d.0, d.1, w[0], w[1], g[0], g[1]);
                        worst[1] = worst[1].max(((g[0] + g[1]) / (w[0] + w[1]) - 1.0).abs());
                    }
                }
            }
        }
        assert!(worst[0] < 0.03 && worst[1] < 0.03, "{worst:?}");
    }

    /// The interpolation alone, on a smooth function with a cyclotron line.
    #[test]
    fn layer_table_interpolates_a_known_function() {
        // directions: limb darkening in mu, and a pencil beam of 4 degrees along B
        let f = |b: f64, th: f64, iy: usize, t: f64, e: f64, mu: f64, c: f64, j: usize| -> f64 {
            let line = (-((e / e_cp(b)).ln().abs().max(CORE) * 3.0)).exp();
            let beam = 0.8 / (1.0 + (1.0 - c * c) / (0.07f64 * 0.07));
            -0.3 + 0.2 * (b / 1e13).ln() * 0.3 - 0.8 * line + beam + 0.2 * c * th.cos() * (0.5 + 0.1 * iy as f64) + 0.3 * mu - 0.2 * (e / 0.1).ln().sin() * (t / 5e5).ln() - 0.7 * j as f64
        };
        let slabs = (0..TABLE_B.2)
            .map(|ib| {
                LayerTable::slab(ib, &|b, th, iy, temps, dirs| {
                    temps.iter().map(|t| dirs.iter().flat_map(|(mu, c)| (0..N_E).flat_map(move |i| [0, 1].map(|j| f(b, th, iy, *t, table_energy(b, i), *mu, *c, j)))).collect()).collect()
                })
            })
            .collect();
        let tab = LayerTable::from_slabs("test".into(), 0, slabs);
        let mut worst = 0.0f64;
        let nu: Vec<f64> = [0.0021, 0.0079, 0.05, 0.119, 0.131, 0.44, 1.9].iter().map(|e| kev_to_hz(*e)).collect();
        for (b, th, mu, phi) in [(2.0e13f64, 0.35f64, 0.52f64, 0.9f64), (3.3e12, 1.2, 0.93, 2.4), (7.7e13, 2.2, 0.13, 1.7), (2.0e13, 0.35, 0.95, 0.1)] {
            let c = mu * th.cos() + (1.0 - mu * mu).sqrt() * th.sin() * phi.cos();
            let temps = [2.2e5, 6.1e5];
            let mut out = vec![0.0; TABLE_Y.len() * 2 * nu.len() * 2];
            tab.modes(&nu, &temps, b, th, mu, phi, &mut out);
            for iy in 0..TABLE_Y.len() {
                for (it, t) in temps.iter().enumerate() {
                    for (ie, n) in nu.iter().enumerate() {
                        for j in 0..2 {
                            let want = f(b, th.min(PI - th), iy, *t, H_PLANCK * n / KEV, mu, if th > 0.5 * PI { -c } else { c }, j);
                            worst = worst.max((out[((iy * 2 + it) * nu.len() + ie) * 2 + j].ln() - want).abs());
                        }
                    }
                }
            }
        }
        println!("layer table: worst interpolation error {worst:.2e} in ln I, tol 0.02");
        assert!(worst < 0.02);
    }

    /// Below 1.95 eV the table continues ln(I/B_nu) linearly in ln E. Against
    /// direct solutions, down to the reddest photometric node (10800 A at Earth) at 1+z = 1.08.
    fn red_end(cases: &[(f64, f64, f64, f64)]) -> f64 {
        let iron = |b| CondensedBase::new(&Condensed::iron(Ions::Free, 1.0), b);
        let mut worst = 0.0f64;
        for &(b, th, y, teff) in cases {
            let (med, base) = (IonisedMicro::new(b, true), iron(b));
            let spec = ModelSpec { teff, gravity: TABLE_G, theta_bn: th, column: Extent::Finite(y) };
            let cfg = SolverConfig { tol: 3e-4, elements: 20, rings: 6, parallel: false, ..Default::default() };
            let atm = solve(&med, Some(&base), &spec, &cfg).unwrap();
            let ln_ratio = |e: f64| (atm.flux(&med, Some(&base), kev_to_hz(e)) / planck_nu(kev_to_hz(e), 1.5 * teff)).ln();
            for e in [1.7e-3, 1.4e-3, 1.22e-3] {
                let (i, w) = energy_stencil(b, e);
                let got: f64 = (0..4).map(|k| w[k] * ln_ratio(table_energy(b, i + k))).sum();
                let want = ln_ratio(e);
                println!("B {b:.1e} theta {th:.1} y {y} T_eff {teff:.1e}, {:.2} eV: ln(F/B) expected {want:+.4} [direct], continued {got:+.4}, error {:+.4}, tol 0.03", 1e3 * e, got - want);
                worst = worst.max((got - want).abs());
            }
        }
        worst
    }
    /// A layer that hides its X-ray area behind a hot colour keeps the energy
    /// budget: sigma T_eff^4 = A sigma T_x^4, hence excess = kappa A^(-3/4).
    #[test]
    fn energy_budget_of_a_solved_layer() {
        let (b, teff) = (4e12, 5.3e5);
        let med = IonisedMicro::new(b, true);
        let spec = ModelSpec { teff, gravity: 1.1e14, theta_bn: 0.0, column: Extent::Finite(10.0) };
        let atm = solve(&med, Some(&BlackBase), &spec, &SolverConfig { tol: 1e-3, elements: 16, ..layer_config() }).unwrap();
        let flux = |e: f64| atm.flux(&med, Some(&BlackBase), kev_to_hz(e));
        let (tx, a, rms) = xray_blackbody(&flux, teff);
        let opt = |t: f64| PI * planck_nu(kev_to_hz(0.0026), t);
        let excess = flux(0.0026) / (a * opt(tx));
        let kappa = flux(0.0026) / opt(teff);
        // the star: radius 1, its X-ray blackbody has radius sqrt(A)
        let r = energy_budget_radius(a.sqrt(), excess, kappa);
        println!("T_x {tx:.3e} K, A {a:.4}, rms {rms:.3}, kappa {kappa:.3}: excess {excess:.3} [solved], kappa A^-3/4 = {:.3}; radius expected 1, computed {r:.4}, tol 0.03", kappa * a.powf(-0.75));
        assert!((r - 1.0).abs() < 0.03);
    }
    #[test]
    fn red_end_is_continued_with_a_measured_error() {
        assert!(red_end(&[(2e13, 0.6, 1.0, 5e5)]) < 0.03);
    }
    #[test]
    #[ignore = "one minute: more solved layers"]
    fn red_end_over_the_table() {
        let mut cases = vec![];
        for (b, th) in [(2e12, 0.0), (1e13, 1.2), (3e13, 0.4)] {
            for (y, t) in [(1.0, 5e5), (10.0, 3e5), (25.0, 9e5), (80.0, 5e5)] {
                cases.push((b, th, y, t));
            }
        }
        assert!(red_end(&cases) < 0.03);
    }

    /// Spectra at the table's tolerance, from the grey start, against tol = 1e-4.
    #[test]
    fn a_loose_balance_does_not_move_the_spectrum() {
        let mut worst = 0.0f64;
        for (b, th, y, teff) in [(2e13, 0.8, 0.3, 4e5), (4e12, 1.2, 4.0, 2.4e5)] {
            let med = IonisedMicro::new(b, true);
            let iron = CondensedBase::new(&Condensed::iron(Ions::Free, 1.0), b);
            let spec = ModelSpec { teff, gravity: TABLE_G, theta_bn: th, column: Extent::Finite(y) };
            let loose = solve_layer(&med, &iron, &spec, &layer_config(), None).unwrap();
            let strict = solve(&med, Some(&iron), &spec, &SolverConfig { tol: 1e-4, ..layer_config() }).unwrap();
            print!("B {b:.0e} theta {th} y {y} T {teff:.1e}: balance {:.1e} against {:.1e}; ln F, loose - strict:", loose.report.flux_error.max(loose.report.equilibrium_error), strict.report.flux_error.max(strict.report.equilibrium_error));
            for e in [0.0026, 0.009, 0.05, 0.15, 0.3, 0.6] {
                let nu = kev_to_hz(e * teff / 5.3e5);
                let d = (loose.flux(&med, Some(&iron), nu) / strict.flux(&med, Some(&iron), nu)).ln();
                print!(" {d:+.1e}");
                worst = worst.max(d.abs());
            }
            println!();
        }
        println!("expected 0, worst {worst:.1e}, tol 1e-2 (the balance tolerance)");
        assert!(worst < 1e-2);
    }

    /// A star of patches that radiate a diluted blackbody is that blackbody:
    /// the published fits' star, F = A pi B(f T_eff) (R_inf/d)^2 at T_eff,inf.
    #[test]
    fn a_star_of_grey_patches_is_a_diluted_blackbody() {
        let nu: Vec<f64> = (0..80).map(|i| 2e14 * (3.5e3f64).powf(i as f64 / 79.0)).collect();
        let (f, a) = (PATCH_HARD, 0.23);
        let mut text = String::from("# test\n");
        for t in [4e5, 4.6e5, 5.3e5, 6.1e5] {
            for nu in &nu {
                text += &format!("{t:e} {nu:.17e} {:.17e}\n", a * std::f64::consts::PI * planck_nu(*nu, f * t));
            }
        }
        let p = Patch::parse("grey", &text);
        let obs = [5e14, 6e16, 2e17];
        let k = crate::kernel::StarKernel::new(&crate::star::Geometry::new(crate::star::Body::from_apparent(1.7e6, 1.22)), 4e12, &obs, &p, 12, 8);
        let mut m = vec![0.0; crate::engine::L_EVEN * obs.len()];
        k.moments(5.0e5, crate::tmap::MapKind::Uniform, 0.0, &mut m);
        for (i, nu) in obs.iter().enumerate() {
            let want = a * std::f64::consts::PI * planck_nu(*nu, f * 5.0e5 / 1.22);
            println!("nu {nu:e}: expected {want:.6e} [A pi B(T_inf)], computed {:.6e}, err {:.1e}, tol 1e-6", m[i], m[i] / want - 1.0);
            assert!((m[i] / want - 1.0).abs() < 1e-6);
        }
    }

    #[test]
    #[should_panic(expected = "outside the table")]
    fn a_patch_does_not_extrapolate() {
        let text: String = (0..4).map(|i| format!("5e5 {}e17 1e-5\n", i + 1)).collect();
        Patch::parse("short", &text).ratio(&[5e17], 5e5, 0.0, 0.0, 0.0, 0.0, &mut [0.0]);
    }
}
