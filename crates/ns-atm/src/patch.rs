//! One atmosphere tabulated for fast evaluation, on a tensor grid that has the same shape for every model.
//!
//! Axes: photon energy (`Lattice`: two branches that meet at the proton cyclotron line, where the X and O labels
//! of a wave swap, with logarithmic clustering towards it and fixed ends), angle alpha to the field axis (scaled with the width of the beam along B) and
//! sqrt(mu). Values: see `parts` for the azimuthal decomposition; tabulated are ln(T_b/T_eff) of the total
//! intensity B_nu(T_b) = I_X + I_O averaged over the azimuth about B, the O share of it, and the cos psi and
//! cos 2psi amplitudes of both modes in units of it. Between nodes: cubic polynomials along every axis, never
//! across the line.
use crate::consts::*;
use crate::fast::*;
use crate::solver::{AtmError, Atmosphere, Extent};
use crate::medium::Medium;
use crate::transfer::LowerBoundary;
use rayon::prelude::*;
use std::arch::x86_64::*;
use std::f64::consts::{FRAC_PI_2, PI};

/// Values per node, one AVX register. Harmonic lanes 2, 3 change sign under alpha -> -alpha.
pub type Cell = [f32; 8];

/// Shape of the tensor grid.
#[derive(Clone, Debug, PartialEq)]
pub struct Layout {
    /// photon energies covered, keV (local frame)
    pub e_min: f64,
    pub e_max: f64,
    /// frequency nodes below and above the proton cyclotron line
    pub below: usize,
    pub above: usize,
    /// nodes per e-fold of |ln E/E_cp| near the line, its core width in ln E, and the scale where the
    /// spacing becomes uniform in ln E
    pub line: f64,
    pub core: f64,
    pub smooth: f64,
    /// half-integer nodes in asinh(sin alpha/a0) - spread cos alpha - side.0 asinh(cos alpha/side.1), with
    /// a0^2 = beam.0^2 + (beam.1 omega/omega_ce)^2: the beam along B, and the directions across B where the
    /// mode conversion at the vacuum resonance switches off
    pub angles: usize,
    pub beam: (f64, f64),
    pub spread: f64,
    pub side: (f64, f64),
    /// intervals in sqrt(mu)
    pub mus: usize,
}
impl Default for Layout {
    fn default() -> Self {
        Layout { e_min: 5e-4, e_max: 20.0, below: 50, above: 64, line: 2.5, core: 5e-4, smooth: 0.7, angles: 36, beam: (7e-5, 0.5), spread: 2.0, side: (0.7, 0.03), mus: 12 }
    }
}
/// Frequency axis for one field strength.
#[derive(Clone, Copy, Debug)]
pub struct Lattice {
    /// proton cyclotron frequency, Hz
    pub nu_c: f64,
    below: usize,
    nodes: usize,
    /// nodes held by a table
    first: usize,
    end: usize,
    line: f64,
    core: f64,
    smooth: f64,
    k: [f64; 2],
    pub nu_min: f64,
    pub nu_max: f64,
}
impl Layout {
    pub fn lattice(&self, b: f64) -> Lattice {
        let nu_c = E * b / (MP * C) / (2.0 * PI);
        let (nu_min, nu_max) = (self.e_min * KEV / H, self.e_max * KEV / H);
        assert!(nu_min < 0.5 * nu_c && nu_max > 2.0 * nu_c, "Layout::lattice: the cyclotron line of B = {b:e} G is not inside {}..{} keV", self.e_min, self.e_max);
        let k = [(nu_min, self.below), (nu_max, self.above)].map(|(nu, n)| {
            let u = (nu / nu_c).ln().abs();
            let k = (n as f64 - 0.5 - self.line * (u / self.core).asinh()) / (u.hypot(self.smooth) - self.smooth);
            assert!(k > 0.0, "Layout::lattice: {n} nodes do not reach from the line to {nu:e} Hz at B = {b:e} G");
            k
        });
        Lattice { nu_c, below: self.below, nodes: self.below + self.above, first: 0, end: self.below + self.above, line: self.line, core: self.core, smooth: self.smooth, k, nu_min, nu_max }
    }
    /// Scale of the beam along B at omega/omega_cp = x.
    #[inline]
    fn beam_scale(&self, x: f64) -> f64 {
        self.beam.0.hypot(self.beam.1 * x * ME / MP)
    }
    /// Length of the angle axis for beam scale a0, given asinh(1/a0).
    #[inline(always)]
    fn angle_length(&self, asinh_a0: f64) -> f64 {
        asinh_a0 + self.spread + self.side.0 * (1.0 / self.side.1).asinh()
    }
    /// Position of alpha on the angle axis; nodes sit at 0, 1, .., angles - 1, alpha = 0 at -1/2, pi/2 at angles - 1/2.
    pub fn angle_index(&self, x: f64, alpha: f64) -> f64 {
        let a0 = self.beam_scale(x);
        self.angle_coordinate(a0, alpha.sin(), alpha.cos()) * self.angles as f64 / self.angle_length((1.0 / a0).asinh()) - 0.5
    }
    fn angle_coordinate(&self, a0: f64, s: f64, c: f64) -> f64 {
        (s / a0).asinh() + self.spread * (1.0 - c) + self.side.0 * ((1.0 / self.side.1).asinh() - (c / self.side.1).asinh())
    }
    pub fn angle(&self, x: f64, index: f64) -> f64 {
        let a0 = self.beam_scale(x);
        let t = (index + 0.5) * self.angle_length((1.0 / a0).asinh()) / self.angles as f64;
        invert(t, 0.0, FRAC_PI_2, |a| {
            let (s, c) = a.sin_cos();
            (self.angle_coordinate(a0, s, c), c / s.hypot(a0) + self.spread * s + self.side.0 * s / c.hypot(self.side.1))
        })
    }
    pub fn mu_nodes(&self) -> Vec<f64> {
        // the first node stands for the limit mu -> 0
        (0..=self.mus).map(|m| (m as f64 / self.mus as f64).powi(2).max(1e-6)).collect()
    }
    /// cells of the frequency-angle-mu table without ghosts
    pub fn cells(&self) -> usize {
        (self.below + self.above) * self.angles * (self.mus + 1)
    }
}
/// Root of the increasing function f in [lo, hi] (Newton guarded by bisection).
fn invert(s: f64, mut lo: f64, mut hi: f64, f: impl Fn(f64) -> (f64, f64)) -> f64 {
    let mut a = 0.5 * (lo + hi);
    for _ in 0..200 {
        let (v, d) = f(a);
        if v > s { hi = a } else { lo = a }
        let n = a - (v - s) / d;
        let n = if n > lo && n < hi { n } else { 0.5 * (lo + hi) };
        if (n - a).abs() <= 2e-16 * a.abs() || hi - lo <= 1e-16 * a.abs() {
            return n;
        }
        a = n;
    }
    a
}
impl Lattice {
    #[inline]
    fn coordinate(&self, u: f64) -> f64 {
        let k = self.k[usize::from(u > 0.0)];
        self.line * (u / self.core).asinh() + k * (u.hypot(self.smooth) - self.smooth) * u.signum()
    }
    /// Position of nu on the frequency axis: nodes at 0, 1, .., the line midway between below - 1 and below.
    #[inline]
    pub fn index(&self, nu: f64) -> f64 {
        self.below as f64 - 0.5 + self.coordinate(self.ratio(nu).ln())
    }
    /// Stencil at u = ln(nu/nu_c), given asinh(|u|/core).
    #[inline(always)]
    fn stencil(&self, u: f64, asinh: f64) -> (usize, [f32; 4]) {
        let k = self.k[usize::from(u > 0.0)];
        let c = self.line * asinh + k * ((u * u + self.smooth * self.smooth).sqrt() - self.smooth);
        let t = self.below as f64 - 0.5 + if u < 0.0 { -c } else { c };
        if u < 0.0 {
            cubic(t, self.below)
        } else {
            let (i, w) = cubic(t - self.below as f64, self.nodes - self.below);
            (i + self.below, w)
        }
    }
    #[inline]
    pub fn ratio(&self, nu: f64) -> f64 {
        nu / self.nu_c
    }
    pub fn nu(&self, index: f64) -> f64 {
        let t = index - (self.below as f64 - 0.5);
        if t == 0.0 {
            return self.nu_c;
        }
        let k = self.k[usize::from(t > 0.0)];
        let u = invert(t.abs(), 0.0, 40.0, |u| (self.line * (u / self.core).asinh() + k * (u.hypot(self.smooth) - self.smooth), self.line / u.hypot(self.core) + k * u / u.hypot(self.smooth)));
        self.nu_c * (u * t.signum()).exp()
    }
    pub fn nodes(&self) -> Vec<f64> {
        let n = self.nodes;
        (0..n).map(|k| if k == 0 { self.nu_min } else if k == n - 1 { self.nu_max } else { self.nu(k as f64) }).collect()
    }
}

/// Smallest optical depth and -mu ln P_jump that the logarithmic tables distinguish from zero.
const TINY: f64 = 1e-9;

/// Emergent mode intensities of one atmosphere, ready for evaluation.
#[derive(Clone, Debug)]
pub struct Patch {
    pub layout: Layout,
    pub b: f64,
    pub theta_bn: f64,
    pub teff: f64,
    lat: Lattice,
    hot: Hot,
    /// ln(T_base/T_eff), finite columns only
    pub(crate) ln_base: Option<f64>,
    /// [k][angle + 2 ghosts][mu]
    pub(crate) up: Vec<Cell>,
    pub(crate) deficit: Vec<Cell>,
    /// [k][angle + 2 ghosts]: ln of (X above, O above, X below, O below, jump) + TINY
    pub(crate) depth: Vec<Cell>,
}

/// Raw tables of one model without ghosts; the unit of storage and of interpolation between models.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Raw {
    pub up: Vec<Cell>,
    pub deficit: Vec<Cell>,
    pub depth: Vec<Cell>,
    pub ln_base: Option<f64>,
    /// ln(T/T_eff) at PROFILE depths, equidistant in ln m from the top to the base
    pub profile: Vec<f32>,
    /// larger of the errors of flux and radiative equilibrium of the model
    pub error: f64,
}
pub const PROFILE: usize = 129;

fn encode(p: &[[f64; 2]; 3], nu: f64, teff: f64) -> Cell {
    let tot = p[0][0] + p[0][1];
    let x = (2.0 * H * nu * nu * nu / (C * C) / tot).ln_1p();
    let y = (H * nu / (KB * teff * x)).ln();
    let r = |a: usize, j: usize| (p[a][j] / tot) as f32;
    let c = [y as f32, r(0, 1), r(1, 0), r(1, 1), r(2, 0), r(2, 1), 0.0, 0.0];
    assert!(tot > 0.0 && c.iter().all(|v| v.is_finite()), "Patch: intensity {p:?} at nu = {nu:e}");
    c
}

impl Atmosphere {
    /// Tabulate the emergent field for fast evaluation (all threads of the current pool).
    pub fn patch(&self, medium: &dyn Medium, base: Option<&dyn LowerBoundary>, layout: &Layout) -> Result<Patch, AtmError> {
        Ok(Patch::from_raw(layout, medium.field(), self.spec.theta_bn, self.spec.teff, &self.raw(medium, base, layout)?))
    }
    pub fn raw(&self, medium: &dyn Medium, base: Option<&dyn LowerBoundary>, layout: &Layout) -> Result<Raw, AtmError> {
        let b = medium.field();
        if b <= 0.0 {
            return Err(AtmError::Domain("Patch: tables need a magnetic field".into()));
        }
        let lat = layout.lattice(b);
        let mus = layout.mu_nodes();
        let teff = self.spec.teff;
        let rows: Vec<_> = lat
            .nodes()
            .par_iter()
            .map(|&nu| {
                let x = lat.ratio(nu);
                let cs: Vec<f64> = (0..layout.angles).map(|i| layout.angle(x, i as f64).cos()).collect();
                let p = self.parts(medium, base, nu, &cs, &mus)?;
                let up: Vec<Cell> = p.up.iter().map(|q| encode(q, nu, teff)).collect();
                let deficit: Vec<Cell> = p.deficit.iter().map(|q| { let r = |a: usize, j: usize| (q[a][j] / p.base) as f32; [r(0, 0), r(0, 1), r(1, 0), r(1, 1), r(2, 0), r(2, 1), 0.0, 0.0] }).collect();
                let l = |x: f64| (x.min(1e30) + TINY).ln() as f32;
                let depth: Vec<Cell> = p.depth.iter().map(|d| [l(d.above[0]), l(d.above[1]), l(d.below[0]), l(d.below[1]), l(d.jump), 0.0, 0.0, 0.0]).collect();
                Ok((up, deficit, depth))
            })
            .collect::<Result<_, AtmError>>()?;
        let mut o = Raw { error: self.report.flux_error.max(self.report.equilibrium_error), ..Raw::default() };
        for (u, d, z) in rows {
            o.up.extend(u);
            o.deficit.extend(d);
            o.depth.extend(z);
        }
        if let Extent::Finite(_) = self.spec.column {
            o.ln_base = Some((self.temperature[self.temperature.len() - 1] / teff).ln());
        }
        let v = &self.mesh.v;
        let (x0, x1) = (v[0], v[v.len() - 1]);
        o.profile = (0..PROFILE).map(|i| (self.mesh.interp(&self.theta, x0 + (x1 - x0) * i as f64 / (PROFILE - 1) as f64) - teff.ln()) as f32).collect();
        Ok(o)
    }
}

/// Four-point Lagrange weights for the position t on nodes 0 .. n-1: (first node, weights).
#[inline(always)]
fn cubic(t: f64, n: usize) -> (usize, [f32; 4]) {
    let i = (t.floor() - 1.0).max(0.0).min(n as f64 - 4.0);
    let x = t - i;
    let (a, b, c, d) = (x, x - 1.0, x - 2.0, x - 3.0);
    (i as usize, [(-b * c * d / 6.0) as f32, (a * c * d * 0.5) as f32, (-a * b * d * 0.5) as f32, (a * b * c / 6.0) as f32])
}

/// Where a ray falls on the angle axes.
#[derive(Clone, Copy)]
struct Spot {
    a: Stencil,
    /// cos psi, cos 2 psi
    y: [f64; 2],
}
type Stencil = (usize, [f32; 4]);

/// asinh z = ln(z + sqrt(z^2 + 1)) for z >= 0
#[inline]
#[target_feature(enable = "avx2,fma")]
fn asinh_arg(z: __m256d) -> __m256d {
    _mm256_add_pd(z, _mm256_sqrt_pd(_mm256_fmadd_pd(z, z, _mm256_set1_pd(1.0))))
}

/// Constants of the evaluation that depend on the model only.
#[derive(Clone, Copy, Debug)]
struct Hot {
    st: f64,
    ct: f64,
    /// x + sqrt(x^2 + 1) of 1/side.1 and its logarithm
    side: f64,
    /// h/(k T_eff), 2h/c^2
    x: f64,
    p: f64,
    /// T_eff/T_base of a finite column
    tb: f64,
}

impl Patch {
    /// Empty tables for the frequency nodes that the band needs.
    pub(crate) fn blank(layout: &Layout, b: f64, theta_bn: f64, teff: f64, ln_base: Option<f64>, band: (f64, f64)) -> Result<Patch, AtmError> {
        crate::simd::assert_cpu();
        let mut lat = layout.lattice(b);
        let near = |x: f64, y: f64| if (x / y - 1.0).abs() < 1e-12 { y } else { x };
        let (lo, hi) = (near(band.0, lat.nu_min), near(band.1, lat.nu_max));
        if !(lo >= lat.nu_min && hi <= lat.nu_max && hi > lo) {
            return Err(AtmError::Domain(format!("Patch: frequency band {lo:e} .. {hi:e} Hz outside {:e} .. {:e}", lat.nu_min, lat.nu_max)));
        }
        let node = |nu: f64| {
            let u = (nu / lat.nu_c).ln();
            lat.stencil(u, (u.abs() / lat.core).asinh()).0
        };
        let (first, end) = (node(lo), node(hi) + 4);
        (lat.nu_min, lat.nu_max, lat.first, lat.end) = (lo, hi, first, end);
        let hot = Hot { st: theta_bn.sin(), ct: theta_bn.cos(), side: (1.0 / layout.side.1).asinh(), x: H / (KB * teff), p: 2.0 * H / (C * C), tb: (-ln_base.unwrap_or(0.0)).exp() };
        let n = (end - first) * (layout.angles + 4);
        let up = vec![[0.0; 8]; n * (layout.mus + 1)];
        let (deficit, depth) = if ln_base.is_some() { (up.clone(), vec![[0.0; 8]; n]) } else { (vec![], vec![]) };
        Ok(Patch { layout: layout.clone(), b, theta_bn, teff, lat, hot, ln_base, up, deficit, depth })
    }
    /// Frequency nodes held.
    pub(crate) fn rows(&self) -> std::ops::Range<usize> {
        self.lat.first..self.lat.end
    }
    /// Set the tables of frequency node k from values [up cells, deficit cells, depth angles] of `lanes`,
    /// `lanes` and `depth` numbers, adding the ghost rows: reflection about alpha = 0 and pi/2, odd in the cos psi
    /// amplitudes.
    pub(crate) fn fill(&mut self, k: usize, v: &[f32], cells: usize, lanes: usize, depth: usize) {
        let (na, nm) = (self.layout.angles, self.layout.mus + 1);
        let k = k - self.lat.first;
        for i in 0..na + 4 {
            let (j, s) = if i < 2 { (1 - i, -1.0) } else if i >= na + 2 { (2 * na + 1 - i, -1.0) } else { (i - 2, 1.0) };
            for m in 0..nm {
                let to = (k * (na + 4) + i) * nm + m;
                let c = &v[(j * nm + m) * lanes..][..lanes];
                self.up[to][..lanes].copy_from_slice(c);
                self.up[to][2] *= s;
                self.up[to][3] *= s;
                if self.ln_base.is_some() {
                    let c = &v[(cells + j * nm + m) * lanes..][..lanes];
                    self.deficit[to][..lanes].copy_from_slice(c);
                    self.deficit[to][2] *= s;
                    self.deficit[to][3] *= s;
                }
            }
            if self.ln_base.is_some() {
                self.depth[k * (na + 4) + i][..depth].copy_from_slice(&v[2 * cells * lanes + j * depth..][..depth]);
            }
        }
    }
    pub(crate) fn from_raw(layout: &Layout, b: f64, theta_bn: f64, teff: f64, r: &Raw) -> Patch {
        assert_eq!(r.up.len(), layout.cells(), "Patch: table size");
        let l = layout.lattice(b);
        let mut p = Patch::blank(layout, b, theta_bn, teff, r.ln_base, (l.nu_min, l.nu_max)).expect("full band");
        let (na, nc) = (layout.angles, layout.angles * (layout.mus + 1));
        for k in p.rows() {
            let mut v: Vec<f32> = r.up[k * nc..(k + 1) * nc].iter().flat_map(|c| &c[..6]).copied().collect();
            if r.ln_base.is_some() {
                v.extend(r.deficit[k * nc..(k + 1) * nc].iter().flat_map(|c| &c[..6]));
                v.extend(r.depth[k * na..(k + 1) * na].iter().flat_map(|c| &c[..5]));
            }
            p.fill(k, &v, nc, 6, 5);
        }
        p
    }
    /// Temperature at the base of a finite column, K (NaN-free: panics for a semi-infinite one).
    pub fn t_base(&self) -> f64 {
        self.teff * self.ln_base.expect("t_base: semi-infinite atmosphere").exp()
    }

    #[cold]
    fn outside(&self, nu: f64, mu: f64, phi: f64) -> AtmError {
        AtmError::Domain(format!("Patch: nu = {nu:e} Hz (E = {} keV, table {}..{} keV), mu = {mu} (0 < mu <= 1), phi = {phi}", nu * H / KEV, self.lat.nu_min * H / KEV, self.lat.nu_max * H / KEV))
    }

    /// sin alpha, |cos alpha| and cos psi of the direction (kx, ky, mu)
    #[inline(always)]
    fn turn(&self, kx: f64, ky: f64, mu: f64) -> (f64, f64, f64) {
        let (st, ct) = (self.hot.st, self.hot.ct);
        let c = kx * st + mu * ct;
        let xb = kx * ct - mu * st;
        let sb = (xb * xb + ky * ky).sqrt();
        let y = if sb > 1e-14 { xb / sb } else { 1.0 };
        (sb, c.abs(), if c < 0.0 { -y } else { y })
    }
    #[inline(always)]
    fn spot(&self, scale: f64, y: f64, c: f64, asinh_s: f64, asinh_c: f64) -> Spot {
        let l = &self.layout;
        let t = (asinh_s + l.spread * (1.0 - c) + l.side.0 * (self.hot.side - asinh_c)) * scale + 1.5;
        Spot { a: cubic(t, l.angles + 4), y: [y, 2.0 * y * y - 1.0] }
    }
    /// Stencils of a ray and, if PARTNER, of its specular partner (mu, phi + pi).
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    fn locate<const PARTNER: bool>(&self, nu: f64, mu: f64, phi: f64) -> (Stencil, Stencil, Spot, Spot) {
        let l = &self.layout;
        let x = nu / self.lat.nu_c;
        let bx = l.beam.1 * x * (ME / MP);
        let a0 = 1.0 / (l.beam.0 * l.beam.0 + bx * bx).sqrt();
        let s = (1.0 - mu * mu).sqrt();
        let (sp, cp) = if phi.abs() <= 1e5 { sincos(phi) } else { phi.sin_cos() };
        let (kx, ky) = (s * cp, s * sp);
        let (s1, c1, y1) = self.turn(kx, ky, mu);
        let (s2, c2, y2) = if PARTNER { self.turn(-kx, -ky, mu) } else { (0.0, 0.0, 0.0) };
        let ish = 1.0 / l.side.1;
        let z = asinh_arg(_mm256_setr_pd(0.0, s1 * a0, c1 * ish, a0));
        let [u, as1, ac1, al] = lanes(ln4(_mm256_blend_pd::<1>(z, _mm256_set1_pd(x))));
        let [au, as2, ac2, _] = lanes(ln4(asinh_arg(_mm256_setr_pd(u.abs() / l.core, s2 * a0, c2 * ish, 0.0))));
        let scale = l.angles as f64 / (al + l.spread + l.side.0 * self.hot.side);
        let k = self.lat.stencil(u, au);
        let m = cubic(mu.sqrt() * l.mus as f64, l.mus + 1);
        let p = self.spot(scale, y1, c1, as1, ac1);
        (k, m, p, if PARTNER { self.spot(scale, y2, c2, as2, ac2) } else { p })
    }

    /// Tensor-product interpolation of one cell. No iterator adaptors or closures here: they are not inlined
    /// into functions with their own target features.
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    fn cell(&self, t: &[Cell], k: Stencil, p: Stencil, m: Stencil) -> __m256 {
        let nm = self.layout.mus + 1;
        let na = self.layout.angles + 4;
        let (w0, w1, w2, w3) = (_mm256_set1_ps(m.1[0]), _mm256_set1_ps(m.1[1]), _mm256_set1_ps(m.1[2]), _mm256_set1_ps(m.1[3]));
        let mut o = _mm256_setzero_ps();
        assert!(k.0 >= self.lat.first && k.0 + 4 <= self.lat.end && p.0 + 4 <= na && m.0 + 4 <= nm && t.len() == (self.lat.end - self.lat.first) * na * nm);
        let k = (k.0 - self.lat.first, k.1);
        let mut a = 0;
        while a < 4 {
            let mut c = _mm256_setzero_ps();
            let mut b = 0;
            while b < 4 {
                // SAFETY: all indices were bounded above; a cell is eight floats
                unsafe {
                    let r = t.as_ptr().add(((k.0 + a) * na + p.0 + b) * nm + m.0) as *const f32;
                    let s = _mm256_mul_ps(_mm256_loadu_ps(r), w0);
                    let s = _mm256_fmadd_ps(_mm256_loadu_ps(r.add(8)), w1, s);
                    let s = _mm256_fmadd_ps(_mm256_loadu_ps(r.add(16)), w2, s);
                    let s = _mm256_fmadd_ps(_mm256_loadu_ps(r.add(24)), w3, s);
                    c = _mm256_fmadd_ps(s, _mm256_set1_ps(p.1[b]), c);
                }
                b += 1;
            }
            o = _mm256_fmadd_ps(c, _mm256_set1_ps(k.1[a]), o);
            a += 1;
        }
        o
    }
    /// Logarithms of the optical depths of the layer and of the mode jump (order of `Patch::depth`).
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    fn layer(&self, k: Stencil, p: Stencil) -> __m256 {
        let na = self.layout.angles + 4;
        assert!(k.0 >= self.lat.first && k.0 + 4 <= self.lat.end && p.0 + 4 <= na && self.depth.len() == (self.lat.end - self.lat.first) * na);
        let k = (k.0 - self.lat.first, k.1);
        let mut z = _mm256_setzero_ps();
        let mut a = 0;
        while a < 16 {
            // SAFETY: bounded above; a cell is eight floats
            let c = unsafe { _mm256_loadu_ps(self.depth.as_ptr().add((k.0 + a / 4) * na + p.0 + a % 4) as *const f32) };
            z = _mm256_fmadd_ps(c, _mm256_set1_ps(k.1[a / 4] * p.1[a % 4]), z);
            a += 1;
        }
        z
    }
    /// Emergent field over a black base from the interpolated cell.
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    fn black(&self, nu: f64, k: Stencil, m: Stencil, p: &Spot) -> [f64; 2] {
        let c = self.cell(&self.up, k, p.a, m);
        // (y, share of O, cos psi X, cos psi O), (cos 2psi X, cos 2psi O, -, -)
        let lo = _mm256_cvtps_pd(_mm256_castps256_ps128(c));
        let hi = _mm256_cvtps_pd(_mm256_extractf128_ps::<1>(c));
        let x = self.hot.x * nu * _mm256_cvtsd_f64(exp4(_mm256_sub_pd(_mm256_setzero_pd(), lo)));
        // below 1e-290 erg s^-1 cm^-2 Hz^-1 sr^-1 the intensity is zero in double precision
        let tot = if x < 690.0 { self.hot.p * nu * nu * nu / (_mm256_cvtsd_f64(exp4(_mm256_set1_pd(x))) - 1.0) } else { 0.0 };
        let (lo, hi) = (lanes(lo), lanes(hi));
        [tot * (1.0 - lo[1] + p.y[0] * lo[2] + p.y[1] * hi[0]), tot * (lo[1] + p.y[0] * lo[3] + p.y[1] * hi[1])]
    }
    #[inline]
    fn inside(&self, nu: f64, mu: f64, phi: f64) -> bool {
        nu >= self.lat.nu_min * (1.0 - 1e-12) && nu <= self.lat.nu_max * (1.0 + 1e-12) && mu > 0.0 && mu <= 1.0 && phi.is_finite()
    }

    /// [I_X, I_O] of the ray (mu, phi) leaving a semi-infinite atmosphere, erg s^-1 cm^-2 Hz^-1 sr^-1.
    #[inline]
    pub fn intensity(&self, nu: f64, mu: f64, phi: f64) -> Result<[f64; 2], AtmError> {
        if !self.inside(nu, mu, phi) {
            return Err(self.outside(nu, mu, phi));
        }
        if self.ln_base.is_some() {
            return Err(AtmError::Domain("Patch::intensity: a finite column needs the reflectivity of its base (`intensity_over`)".into()));
        }
        // SAFETY: `from_raw` has checked the processor
        Ok(unsafe {
            let (k, m, p, _) = self.locate::<false>(nu, mu, phi);
            self.black(nu, k, m, &p)
        })
    }

    /// The same for a finite column over a base with mode reflectivities r[out][in] for this ray, which must be
    /// those of the base the model was solved with (at `t_base`).
    #[inline]
    pub fn intensity_over(&self, nu: f64, mu: f64, phi: f64, r: &[[f64; 2]; 2]) -> Result<[f64; 2], AtmError> {
        if !self.inside(nu, mu, phi) {
            return Err(self.outside(nu, mu, phi));
        }
        let Some(lb) = self.ln_base else {
            return Err(AtmError::Domain("Patch::intensity_over: a semi-infinite atmosphere has no base".into()));
        };
        // SAFETY: as above
        Ok(unsafe { self.over(nu, mu, phi, r, lb) })
    }
    #[target_feature(enable = "avx2,fma")]
    fn over(&self, nu: f64, mu: f64, phi: f64, r: &[[f64; 2]; 2], ln_base: f64) -> [f64; 2] {
        let (k, m, p, q) = self.locate::<true>(nu, mu, phi);
        let mut i = self.black(nu, k, m, &p);
        let d = self.cell(&self.deficit, k, q.a, m);
        let d2 = lanes(_mm256_cvtps_pd(_mm256_extractf128_ps::<1>(d)));
        let d = lanes(_mm256_cvtps_pd(_mm256_castps256_ps128(d)));
        let z = self.layer(k, p.a);
        // optical depths of X, O above and below the resonance
        let t = lanes(exp4(_mm256_cvtps_pd(_mm256_castps256_ps128(z))));
        let j = _mm256_cvtps_pd(_mm256_extractf128_ps::<1>(z));
        let x = self.hot.x * nu;
        // -mu ln P_jump and T_eff/T_base
        let [jump, tb, ..] = lanes(exp4(_mm256_blend_pd::<2>(j, _mm256_set1_pd(-ln_base))));
        let im = -1.0 / mu;
        let tr = lanes(exp4(_mm256_setr_pd(((t[0] + t[2]) * im).max(-690.0), ((t[0] + t[3]) * im).max(-690.0), ((t[1] + t[2]) * im).max(-690.0), ((t[1] + t[3]) * im).max(-690.0))));
        let e = lanes(exp4(_mm256_setr_pd((jump * im).max(-690.0), (x * tb).min(690.0), 0.0, 0.0)));
        let (pj, half) = (if jump < 10.0 * TINY { 1.0 } else { e[0] }, 0.5 * self.hot.p * nu * nu * nu / (e[1] - 1.0));
        let def: [f64; 2] = [half * (d[0] + q.y[0] * d[2] + q.y[1] * d2[0]), half * (d[1] + q.y[0] * d[3] + q.y[1] * d2[1])];
        let up = [r[0][0] * def[0] + r[0][1] * def[1], r[1][0] * def[0] + r[1][1] * def[1]];
        i[0] -= pj * tr[0] * up[0] + (1.0 - pj) * tr[1] * up[1];
        i[1] -= (1.0 - pj) * tr[2] * up[0] + pj * tr[3] * up[1];
        i
    }

    /// `intensity` for many rays [nu, mu, phi], four at a time; the fastest way to evaluate. After an error the
    /// content of `out` is meaningless.
    pub fn intensities(&self, rays: &[[f64; 3]], out: &mut [[f64; 2]]) -> Result<(), AtmError> {
        if self.ln_base.is_some() {
            return Err(AtmError::Domain("Patch::intensities: a finite column needs the reflectivity of its base (`intensities_over`)".into()));
        }
        if rays.len() != out.len() {
            return Err(AtmError::Domain(format!("Patch::intensities: {} rays, room for {}", rays.len(), out.len())));
        }
        // SAFETY: `blank` has checked the processor
        unsafe { self.batch::<false>(rays, &[], out) }
    }
    /// `intensity_over` for many rays, r[ray][out][in].
    pub fn intensities_over(&self, rays: &[[f64; 3]], r: &[[[f64; 2]; 2]], out: &mut [[f64; 2]]) -> Result<(), AtmError> {
        if self.ln_base.is_none() {
            return Err(AtmError::Domain("Patch::intensities_over: a semi-infinite atmosphere has no base".into()));
        }
        if rays.len() != out.len() || rays.len() != r.len() {
            return Err(AtmError::Domain(format!("Patch::intensities_over: {} rays, {} reflectivities, room for {}", rays.len(), r.len(), out.len())));
        }
        // SAFETY: as above
        unsafe { self.batch::<true>(rays, r, out) }
    }
    #[target_feature(enable = "avx2,fma")]
    fn batch<const OVER: bool>(&self, rays: &[[f64; 3]], r: &[[[f64; 2]; 2]], out: &mut [[f64; 2]]) -> Result<(), AtmError> {
        let lo = _mm256_set1_pd(self.lat.nu_min * (1.0 - 1e-12));
        let hi = _mm256_set1_pd(self.lat.nu_max * (1.0 + 1e-12));
        let (zero, one) = (_mm256_setzero_pd(), _mm256_set1_pd(1.0));
        let n = rays.len();
        let mut a = 0;
        while a < n {
            // the last block is filled up with copies of the last ray
            let id = [a, (a + 1).min(n - 1), (a + 2).min(n - 1), (a + 3).min(n - 1)];
            let [r0, r1, r2, r3] = [&rays[id[0]], &rays[id[1]], &rays[id[2]], &rays[id[3]]];
            let nu = _mm256_setr_pd(r0[0], r1[0], r2[0], r3[0]);
            let mu = _mm256_setr_pd(r0[1], r1[1], r2[1], r3[1]);
            let mut phi = _mm256_setr_pd(r0[2], r1[2], r2[2], r3[2]);
            let ok = _mm256_and_pd(_mm256_cmp_pd::<_CMP_GE_OQ>(nu, lo), _mm256_cmp_pd::<_CMP_LE_OQ>(nu, hi));
            let ok = _mm256_and_pd(ok, _mm256_and_pd(_mm256_cmp_pd::<_CMP_GT_OQ>(mu, zero), _mm256_cmp_pd::<_CMP_LE_OQ>(mu, one)));
            let ok = _mm256_and_pd(ok, _mm256_cmp_pd::<_CMP_LE_OQ>(_mm256_andnot_pd(_mm256_set1_pd(-0.0), phi), _mm256_set1_pd(1e5)));
            if _mm256_movemask_pd(ok) != 15 {
                let p = self.wrap([r0, r1, r2, r3])?;
                phi = _mm256_setr_pd(p[0], p[1], p[2], p[3]);
            }
            let (k, m, p, q) = self.locate4::<OVER>(nu, mu, phi);
            let mut i = self.black4(nu, &k, &m, &p);
            if OVER {
                let r = transpose_pd([load4(&r[id[0]]), load4(&r[id[1]]), load4(&r[id[2]]), load4(&r[id[3]])]);
                let d = self.returned4(nu, mu, r, (&k, &m, &p, &q));
                i = [_mm256_sub_pd(i[0], d[0]), _mm256_sub_pd(i[1], d[1])];
            }
            let (x, o) = (lanes(i[0]), lanes(i[1]));
            let mut b = 0;
            while b < 4 {
                out[id[b]] = [x[b], o[b]];
                b += 1;
            }
            a += 4;
        }
        Ok(())
    }
    /// Azimuths within one turn; the error of the first ray outside the domain.
    #[cold]
    fn wrap(&self, rays: [&[f64; 3]; 4]) -> Result<[f64; 4], AtmError> {
        let mut o = [0.0; 4];
        for (o, &&[nu, mu, phi]) in o.iter_mut().zip(&rays) {
            if !self.inside(nu, mu, phi) {
                return Err(self.outside(nu, mu, phi));
            }
            let (s, c) = phi.sin_cos();
            *o = s.atan2(c);
        }
        Ok(o)
    }
    /// `turn` for four rays.
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    fn turn4(&self, kx: __m256d, ky: __m256d, mu: __m256d) -> (__m256d, __m256d, __m256d) {
        let (st, ct) = (_mm256_set1_pd(self.hot.st), _mm256_set1_pd(self.hot.ct));
        let c = _mm256_fmadd_pd(kx, st, _mm256_mul_pd(mu, ct));
        let xb = _mm256_fmsub_pd(kx, ct, _mm256_mul_pd(mu, st));
        let sb = _mm256_sqrt_pd(_mm256_fmadd_pd(xb, xb, _mm256_mul_pd(ky, ky)));
        let on = _mm256_cmp_pd::<_CMP_GT_OQ>(sb, _mm256_set1_pd(1e-14));
        let y = _mm256_blendv_pd(_mm256_set1_pd(1.0), _mm256_div_pd(xb, sb), on);
        let sign = _mm256_and_pd(_mm256_cmp_pd::<_CMP_LT_OQ>(c, _mm256_setzero_pd()), _mm256_set1_pd(-0.0));
        (sb, _mm256_andnot_pd(_mm256_set1_pd(-0.0), c), _mm256_xor_pd(y, sign))
    }
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    fn spot4(&self, scale: __m256d, a0: __m256d, (s, c, y): (__m256d, __m256d, __m256d)) -> Spots {
        let l = &self.layout;
        let (as1, ac) = (ln4(asinh_arg(_mm256_mul_pd(s, a0))), ln4(asinh_arg(_mm256_mul_pd(c, _mm256_set1_pd(1.0 / l.side.1)))));
        let t = _mm256_fmadd_pd(_mm256_set1_pd(l.spread), _mm256_sub_pd(_mm256_set1_pd(1.0), c), as1);
        let t = _mm256_fmadd_pd(_mm256_set1_pd(l.side.0), _mm256_sub_pd(_mm256_set1_pd(self.hot.side), ac), t);
        let a = cubic4(_mm256_fmadd_pd(t, scale, _mm256_set1_pd(1.5)), _mm256_set1_pd(l.angles as f64));
        let y2 = _mm256_fmsub_pd(_mm256_add_pd(y, y), y, _mm256_set1_pd(1.0));
        Spots { a, y: [y, y2] }
    }
    /// `locate` for four rays.
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    fn locate4<const PARTNER: bool>(&self, nu: __m256d, mu: __m256d, phi: __m256d) -> (Stencils, Stencils, Spots, Spots) {
        let l = &self.layout;
        let one = _mm256_set1_pd(1.0);
        let x = _mm256_div_pd(nu, _mm256_set1_pd(self.lat.nu_c));
        let bx = _mm256_mul_pd(x, _mm256_set1_pd(l.beam.1 * (ME / MP)));
        let a0 = _mm256_div_pd(one, _mm256_sqrt_pd(_mm256_fmadd_pd(bx, bx, _mm256_set1_pd(l.beam.0 * l.beam.0))));
        let s = _mm256_sqrt_pd(_mm256_fnmadd_pd(mu, mu, one));
        let (sp, cp) = sincos4(phi);
        let (kx, ky) = (_mm256_mul_pd(s, cp), _mm256_mul_pd(s, sp));
        let scale = _mm256_div_pd(_mm256_set1_pd(l.angles as f64), _mm256_add_pd(ln4(asinh_arg(a0)), _mm256_set1_pd(l.spread + l.side.0 * self.hot.side)));
        let p = self.spot4(scale, a0, self.turn4(kx, ky, mu));
        let q = if PARTNER {
            let minus = _mm256_set1_pd(-0.0);
            self.spot4(scale, a0, self.turn4(_mm256_xor_pd(kx, minus), _mm256_xor_pd(ky, minus), mu))
        } else {
            p
        };
        // the frequency axis: `Lattice::stencil`
        let u = ln4(x);
        let below = _mm256_cmp_pd::<_CMP_LT_OQ>(u, _mm256_setzero_pd());
        let au = ln4(asinh_arg(_mm256_div_pd(_mm256_andnot_pd(_mm256_set1_pd(-0.0), u), _mm256_set1_pd(l.core))));
        let sm = _mm256_set1_pd(self.lat.smooth);
        let far = _mm256_sub_pd(_mm256_sqrt_pd(_mm256_fmadd_pd(u, u, _mm256_mul_pd(sm, sm))), sm);
        let k = _mm256_blendv_pd(_mm256_set1_pd(self.lat.k[1]), _mm256_set1_pd(self.lat.k[0]), below);
        let c = _mm256_fmadd_pd(_mm256_set1_pd(self.lat.line), au, _mm256_mul_pd(k, far));
        // above the line the nodes count from `below`
        let nb = self.lat.below as f64;
        let c = _mm256_sub_pd(_mm256_xor_pd(c, _mm256_and_pd(below, _mm256_set1_pd(-0.0))), _mm256_set1_pd(0.5));
        let shift = _mm256_and_pd(below, _mm256_set1_pd(nb));
        let last = _mm256_blendv_pd(_mm256_set1_pd((self.lat.nodes - self.lat.below) as f64 - 4.0), _mm256_set1_pd(nb - 4.0), below);
        let mut k = cubic4(_mm256_add_pd(c, shift), last);
        let up = _mm256_movemask_pd(below);
        let mut i = 0;
        while i < 4 {
            k.i[i] += if up >> i & 1 == 0 { self.lat.below as i32 } else { 0 };
            i += 1;
        }
        let m = cubic4(_mm256_mul_pd(_mm256_sqrt_pd(mu), _mm256_set1_pd(l.mus as f64)), _mm256_set1_pd(l.mus as f64 - 3.0));
        (k, m, p, q)
    }
    /// The interpolated cells of four rays, one lane of the cell per vector.
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    fn cells4(&self, t: &[Cell], k: &Stencils, p: &Stencils, m: &Stencils) -> [__m256d; 6] {
        let c0 = self.cell(t, k.at(0), p.at(0), m.at(0));
        let c1 = self.cell(t, k.at(1), p.at(1), m.at(1));
        let c2 = self.cell(t, k.at(2), p.at(2), m.at(2));
        let c3 = self.cell(t, k.at(3), p.at(3), m.at(3));
        let l = transpose_ps([_mm256_castps256_ps128(c0), _mm256_castps256_ps128(c1), _mm256_castps256_ps128(c2), _mm256_castps256_ps128(c3)]);
        let h = transpose_ps([_mm256_extractf128_ps::<1>(c0), _mm256_extractf128_ps::<1>(c1), _mm256_extractf128_ps::<1>(c2), _mm256_extractf128_ps::<1>(c3)]);
        [_mm256_cvtps_pd(l[0]), _mm256_cvtps_pd(l[1]), _mm256_cvtps_pd(l[2]), _mm256_cvtps_pd(l[3]), _mm256_cvtps_pd(h[0]), _mm256_cvtps_pd(h[1])]
    }
    /// p nu^3/(exp(x) - 1), zero for x >= 690 (see `black`)
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    fn planck4(&self, nu: __m256d, x: __m256d) -> __m256d {
        let top = _mm256_set1_pd(690.0);
        let e = _mm256_sub_pd(exp4(_mm256_min_pd(x, top)), _mm256_set1_pd(1.0));
        let n3 = _mm256_mul_pd(_mm256_mul_pd(nu, nu), _mm256_mul_pd(nu, _mm256_set1_pd(self.hot.p)));
        _mm256_and_pd(_mm256_div_pd(n3, e), _mm256_cmp_pd::<_CMP_LT_OQ>(x, top))
    }
    /// `black` for four rays.
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    fn black4(&self, nu: __m256d, k: &Stencils, m: &Stencils, p: &Spots) -> [__m256d; 2] {
        let [y, o, x1, o1, x2, o2] = self.cells4(&self.up, k, &p.a, m);
        let x = _mm256_mul_pd(_mm256_mul_pd(_mm256_set1_pd(self.hot.x), nu), exp4(_mm256_xor_pd(y, _mm256_set1_pd(-0.0))));
        let tot = self.planck4(nu, x);
        let ix = _mm256_fmadd_pd(p.y[1], x2, _mm256_fmadd_pd(p.y[0], x1, _mm256_sub_pd(_mm256_set1_pd(1.0), o)));
        let io = _mm256_fmadd_pd(p.y[1], o2, _mm256_fmadd_pd(p.y[0], o1, o));
        [_mm256_mul_pd(tot, ix), _mm256_mul_pd(tot, io)]
    }
    /// What the reflecting base lacks compared with a black one, seen through the layer, for four rays;
    /// r = [r00, r01, r10, r11].
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    fn returned4(&self, nu: __m256d, mu: __m256d, r: [__m256d; 4], (k, m, p, q): (&Stencils, &Stencils, &Spots, &Spots)) -> [__m256d; 2] {
        let d = self.cells4(&self.deficit, k, &q.a, m);
        let z = [self.layer(k.at(0), p.a.at(0)), self.layer(k.at(1), p.a.at(1)), self.layer(k.at(2), p.a.at(2)), self.layer(k.at(3), p.a.at(3))];
        let t = transpose_ps([_mm256_castps256_ps128(z[0]), _mm256_castps256_ps128(z[1]), _mm256_castps256_ps128(z[2]), _mm256_castps256_ps128(z[3])]);
        let j = transpose_ps([_mm256_extractf128_ps::<1>(z[0]), _mm256_extractf128_ps::<1>(z[1]), _mm256_extractf128_ps::<1>(z[2]), _mm256_extractf128_ps::<1>(z[3])]);
        let one = _mm256_set1_pd(1.0);
        let im = _mm256_div_pd(_mm256_set1_pd(-1.0), mu);
        let floor = _mm256_set1_pd(-690.0);
        let (xa, oa, xb, ob) = (exp4(_mm256_cvtps_pd(t[0])), exp4(_mm256_cvtps_pd(t[1])), exp4(_mm256_cvtps_pd(t[2])), exp4(_mm256_cvtps_pd(t[3])));
        let jump = exp4(_mm256_cvtps_pd(j[0]));
        // transmission along (above, below) = XX, XO, OX, OO
        let xx = exp4(_mm256_max_pd(_mm256_mul_pd(_mm256_add_pd(xa, xb), im), floor));
        let xo = exp4(_mm256_max_pd(_mm256_mul_pd(_mm256_add_pd(xa, ob), im), floor));
        let ox = exp4(_mm256_max_pd(_mm256_mul_pd(_mm256_add_pd(oa, xb), im), floor));
        let oo = exp4(_mm256_max_pd(_mm256_mul_pd(_mm256_add_pd(oa, ob), im), floor));
        let pj = exp4(_mm256_max_pd(_mm256_mul_pd(jump, im), floor));
        let pj = _mm256_blendv_pd(pj, one, _mm256_cmp_pd::<_CMP_LT_OQ>(jump, _mm256_set1_pd(10.0 * TINY)));
        let half = _mm256_mul_pd(_mm256_set1_pd(0.5), self.planck4(nu, _mm256_mul_pd(nu, _mm256_set1_pd(self.hot.x * self.hot.tb))));
        let dx = _mm256_mul_pd(half, _mm256_fmadd_pd(q.y[1], d[4], _mm256_fmadd_pd(q.y[0], d[2], d[0])));
        let dn = _mm256_mul_pd(half, _mm256_fmadd_pd(q.y[1], d[5], _mm256_fmadd_pd(q.y[0], d[3], d[1])));
        let ux = _mm256_fmadd_pd(r[0], dx, _mm256_mul_pd(r[1], dn));
        let uo = _mm256_fmadd_pd(r[2], dx, _mm256_mul_pd(r[3], dn));
        let nj = _mm256_sub_pd(one, pj);
        [
            _mm256_fmadd_pd(_mm256_mul_pd(pj, xx), ux, _mm256_mul_pd(_mm256_mul_pd(nj, xo), uo)),
            _mm256_fmadd_pd(_mm256_mul_pd(nj, ox), ux, _mm256_mul_pd(_mm256_mul_pd(pj, oo), uo)),
        ]
    }
}

/// Stencils of four rays on one axis.
#[derive(Clone, Copy)]
struct Stencils {
    i: [i32; 4],
    w: [[f32; 4]; 4],
}
impl Stencils {
    #[inline(always)]
    fn at(&self, k: usize) -> Stencil {
        (self.i[k] as usize, self.w[k])
    }
}
/// `Spot` of four rays.
#[derive(Clone, Copy)]
struct Spots {
    a: Stencils,
    y: [__m256d; 2],
}

/// `cubic` for four positions, first node at most `last`.
#[inline]
#[target_feature(enable = "avx2,fma")]
fn cubic4(t: __m256d, last: __m256d) -> Stencils {
    let one = _mm256_set1_pd(1.0);
    let i = _mm256_min_pd(_mm256_max_pd(_mm256_sub_pd(_mm256_floor_pd(t), one), _mm256_setzero_pd()), last);
    let a = _mm256_sub_pd(t, i);
    let (b, c, d) = (_mm256_sub_pd(a, one), _mm256_sub_pd(a, _mm256_set1_pd(2.0)), _mm256_sub_pd(a, _mm256_set1_pd(3.0)));
    let (ab, cd) = (_mm256_mul_pd(a, b), _mm256_mul_pd(c, d));
    let (half, sixth) = (_mm256_set1_pd(0.5), _mm256_set1_pd(1.0 / 6.0));
    let w = transpose_ps([
        _mm256_cvtpd_ps(_mm256_mul_pd(_mm256_mul_pd(b, cd), _mm256_set1_pd(-1.0 / 6.0))),
        _mm256_cvtpd_ps(_mm256_mul_pd(_mm256_mul_pd(a, cd), half)),
        _mm256_cvtpd_ps(_mm256_mul_pd(_mm256_mul_pd(ab, d), _mm256_set1_pd(-0.5))),
        _mm256_cvtpd_ps(_mm256_mul_pd(_mm256_mul_pd(ab, c), sixth)),
    ]);
    let mut o = Stencils { i: [0; 4], w: [[0.0; 4]; 4] };
    // SAFETY: four numbers each
    unsafe {
        _mm_storeu_si128(o.i.as_mut_ptr() as *mut __m128i, _mm256_cvtpd_epi32(i));
        _mm_storeu_ps(o.w[0].as_mut_ptr(), w[0]);
        _mm_storeu_ps(o.w[1].as_mut_ptr(), w[1]);
        _mm_storeu_ps(o.w[2].as_mut_ptr(), w[2]);
        _mm_storeu_ps(o.w[3].as_mut_ptr(), w[3]);
    }
    o
}
#[inline]
#[target_feature(enable = "avx2,fma")]
fn transpose_ps(r: [__m128; 4]) -> [__m128; 4] {
    let (a, b) = (_mm_unpacklo_ps(r[0], r[1]), _mm_unpacklo_ps(r[2], r[3]));
    let (c, d) = (_mm_unpackhi_ps(r[0], r[1]), _mm_unpackhi_ps(r[2], r[3]));
    [_mm_movelh_ps(a, b), _mm_movehl_ps(b, a), _mm_movelh_ps(c, d), _mm_movehl_ps(d, c)]
}
#[inline]
#[target_feature(enable = "avx2,fma")]
fn transpose_pd(r: [__m256d; 4]) -> [__m256d; 4] {
    let (a, b) = (_mm256_unpacklo_pd(r[0], r[1]), _mm256_unpackhi_pd(r[0], r[1]));
    let (c, d) = (_mm256_unpacklo_pd(r[2], r[3]), _mm256_unpackhi_pd(r[2], r[3]));
    [_mm256_permute2f128_pd::<0x20>(a, c), _mm256_permute2f128_pd::<0x20>(b, d), _mm256_permute2f128_pd::<0x31>(a, c), _mm256_permute2f128_pd::<0x31>(b, d)]
}
#[inline]
#[target_feature(enable = "avx2,fma")]
fn load4(r: &[[f64; 2]; 2]) -> __m256d {
    _mm256_setr_pd(r[0][0], r[0][1], r[1][0], r[1][1])
}
