//! The compiled frame: constant matrices plus certified maps, one set per
//! precision, built on first use.
use crate::bound::{self, MapParams, PieceBound};
use crate::camera::{Camera, Projection};
use crate::exact::{self, C_CGS, Ends};
use crate::maps::{Fitter, LogMap};
use crate::pixel::{Consts, LITERALS, Maps, Mode, POL_SCALE, ROW32_MAX, Row, Row32, Sights, Source, kernel, project};
pub use crate::pixel::{RUN, Run, Run32, Spin};
use crate::simd::{Portable, Scalar};
use crate::star::Star;
use crate::vec3::*;
use std::sync::{LazyLock, OnceLock};

/// Coefficients per piece and truncation target (unit-vector error) of the
/// certified maps.
pub(crate) const N64: usize = 9;
pub(crate) const N32: usize = 6;
pub const TRUNCATION_TARGET: f64 = 1e-14;
pub const TRUNCATION_TARGET_32: f64 = 3e-8;

static FITTER64: LazyLock<Fitter<N64>> = LazyLock::new(Fitter::new);
static FITTER32: LazyLock<Fitter<N32>> = LazyLock::new(Fitter::new);

type Lanes64 = Portable<f64, 8>;
type Lanes32 = Portable<f32, 16>;

pub struct Frame {
    pub(crate) cam: Camera,
    pub(crate) star: Star,
    pub(crate) ends: Ends<f64>,
    pub(crate) par: MapParams,
    pub(crate) kappa: f64,
    pub(crate) c: Consts<f64>,
    /// phase the star turns during the light-time spread of its disc
    span: f64,
    /// where the maps start, see `Frame::new`
    u0: f64,
    g0: f64,
    t0: f64,
    maps64: OnceLock<Maps<f64, N64>>,
    maps32: OnceLock<Maps<f32, N32>>,
    /// azimuth swept by the sight line along the limb
    pub(crate) phi_limb: f64,
    /// `1 + cos xi` at the limb
    pub(crate) y_span: f64,
    /// angle of the limb from the outward radial
    pub(crate) a_limb: f64,
    avx: bool,
    vectors: bool,
    equidistant: bool,
    near: bool,
    /// the `f32` rows converge for this focal length
    narrow: bool,
}

/// `(cos psi, sin psi/sin alpha, delay)` at `w = cos alpha`; delay in `r_g/c`
/// relative to the radial ray.
fn star_functions(e: &Ends<f64>, t0: f64, w: f64) -> [f64; 3] {
    let sa = ((1.0 - w) * (1.0 + w)).sqrt();
    if sa < 1e-9 {
        // radial limit: psi = beta dv, beta = sin(alpha)/x_R
        return [1.0, e.dv / Ends::rtq(e.vr), 0.0];
    }
    let (s, c) = exact::psi(e, sa, w).sin_cos();
    [c, s / sa, exact::light_time_rg(e, sa, w) - t0]
}

/// `(cos Phi, kappa sin Phi / sin xi)` at `Y = 1 - cos xi`.
fn sky_functions(vc: f64, kappa: f64, y: f64) -> [f64; 2] {
    let sx = (y * (2.0 - y)).sqrt();
    if sx < 1e-9 && y > 1.0 {
        // looking away from the star: Phi = beta v_c
        return [1.0, kappa * vc / Ends::rtq(vc)];
    }
    let (s, c) = exact::sweep(vc, sx, 1.0 - y).sin_cos();
    [c, kappa * s / sx]
}

/// Largest power of two not above `x`.
fn grade(x: f64) -> f64 {
    2f64.powi(x.log2().floor() as i32)
}

/// Smallest number of pieces per octave that meets the truncation target on
/// the pieces next to the singularity; [`Frame::certificate`] checks them all.
fn refine<S: Scalar>(lo: f64, hi: f64, target: f64, what: &str, f: impl Fn(f64, f64) -> PieceBound) -> u32 {
    for m in 1..=11 {
        let cuts = LogMap::<S, 1, 1>::cuts(lo, hi, m);
        let near = cuts.len().min(2);
        if cuts[..near].iter().chain(&cuts[cuts.len() - 1..]).all(|&(a, b)| f(a, b).direction <= target) {
            return m;
        }
    }
    panic!("{what} map on [{lo}, {hi}] cannot be certified to {target:e}");
}

impl Frame {
    pub fn new(star: &Star, cam: &Camera) -> Frame {
        let ev = &cam.ev;
        let rg = star.rg;
        let ends_dd = Ends::new(rg, star.radius, ev.r);
        let ends = ends_dd.map(|x| x.hi);
        let (vr, vc) = (ends.vr, ends.vc);
        let par = MapParams { x_r: Ends::rtq(vr), x_c: Ends::rtq(vc), delta2: ends_dd.one_minus_kappa2().hi };
        let kappa = par.x_c / par.x_r;
        let kappa2 = kappa * kappa;

        // star map in u = w + u0: pieces graded toward the nearest singularity,
        // the critical ray at w = -w_crit or the branch points of cos xi at
        // w = +-i delta/kappa (camera close to the surface)
        let u0 = grade((par.delta2.sqrt() / kappa).min(bound::w_crit(&par)).min(1.0));
        let t0 = exact::light_time_rg(&ends, 0.0, 1.0);
        // sky map in u = Y - Y_limb + g0, Y = 1 - cos xi, from the limb to the
        // antipode; the critical ray sits at u <= 0
        let (_, y_limb, gap) = bound::y_crit_limb(&par);
        let g0 = grade(gap);
        let y0 = y_limb - g0;

        let r_hat = ev.position;
        // e2 = axis x r_hat has no spin component; any normal will do on the pole
        let side = cross(star.axis, r_hat);
        let e2 = if norm(side) > 1e-9 { unit(side, "e2") } else { cross(star.axis, star.meridian) };
        let e2 = unit_orthogonal(e2, r_hat, "e2");
        let e1 = cross(e2, r_hat);
        // the spin axis in this frame; its component on e2 is rounding
        let (ct, st) = (dot(star.axis, r_hat), -dot(star.axis, e1));
        let m = cam.static_matrix();
        let form = |a: V3, s: f64| -> [f64; 4] { std::array::from_fn(|j| s * (a[0] * m[0][j] + a[1] * m[1][j] + a[2] * m[2][j])) };
        let unit_t = rg / C_CGS;
        let delay0 = t0 * unit_t;
        // longitude of x' = r_hat sin Theta + e1 cos Theta at the emission time
        // of the radial ray
        let xp = combine(st, r_hat, ct, e1, 0.0, e1);
        let q = cross(star.axis, star.meridian);
        let two_pi = std::f64::consts::TAU;
        let lon0 = dot(xp, q).atan2(dot(xp, star.meridian)) - (star.omega * (ev.t - delay0)).rem_euclid(two_pi);
        let lon0 = lon0 - two_pi * (lon0 / two_pi).round();
        let s = star.omega * star.radius / C_CGS / (1.0 - vr).sqrt();
        let (f_px, equidistant) = match cam.projection {
            Projection::Pinhole { f_px } => (f_px, false),
            Projection::Equidistant { f_px } => (f_px, true),
        };
        // the delay grows with alpha (dT = beta dpsi), so the grazing ray has the most
        let span = (star.omega * unit_t).abs() * (exact::light_time_rg(&ends, 1.0, 0.0) - t0);
        assert!(span < 0.8, "the star turns by {span} rad during the light-time spread of its disc");
        let lk = ev.r / star.radius * kappa;
        let c = Consts {
            form: [form(r_hat, -1.0), form(e1, 1.0 / kappa), form(e2, 1.0 / kappa), m[3]],
            // cos^2 alpha = 1 - sin^2 xi/kappa^2 = (cos^2 xi - delta^2)/kappa^2:
            // the form that does not cancel for this camera
            near: [1.0 / kappa2, par.delta2 / kappa2],
            kappa2,
            irt_fc: 1.0 / (1.0 - vc).sqrt(),
            axes: [r_hat, e1, e2],
            st,
            ct,
            lon0,
            lon0_sc: [lon0.sin(), lon0.cos()],
            lk,
            lk_st: lk * st,
            lk_ct: lk * ct,
            er: ((1.0 - vc) / (1.0 - vr)).sqrt(),
            s,
            s_lk_st: s * lk * st,
            sq: s * s,
            half_sq: 0.5 * s * s,
            phase: star.omega * unit_t,
            delay0,
            delay1: unit_t,
            legs: cam.legs.map(|l| {
                // spatial static components of the leg b(l) on e1, e2
                let u = scale(ev.velocity, ev.gamma);
                let b = add(l, scale(u, dot(l, u) / (1.0 + ev.gamma)));
                [POL_SCALE * dot(b, e1), POL_SCALE * dot(b, e2)]
            }),
            u_star0: u0,
            u_star_max: 1.0 + u0,
            y_sky0: y0,
            u_sky_min: g0,
            u_sky_max: 2.0 - y0,
            invf: 1.0 / f_px,
            lit: LITERALS,
        };
        #[cfg(target_arch = "x86_64")]
        let avx = is_x86_feature_detected!("avx2") && is_x86_feature_detected!("fma");
        #[cfg(not(target_arch = "x86_64"))]
        let avx = false;
        let cos_limb = par.delta2.sqrt();
        let half_run = 0.5 * RUN as f64 / f_px;
        Frame {
            cam: *cam,
            star: *star,
            ends,
            par,
            kappa,
            c,
            span,
            u0,
            g0,
            t0,
            maps64: OnceLock::new(),
            maps32: OnceLock::new(),
            phi_limb: exact::sweep(vc, kappa, cos_limb),
            y_span: 1.0 + cos_limb,
            a_limb: kappa.atan2(-cos_limb),
            avx,
            vectors: true,
            equidistant,
            near: kappa2 > 0.5,
            // |n|^2 changes by at most d + d^2 relatively, d = half a run
            narrow: half_run * (1.0 + half_run) <= ROW32_MAX,
        }
    }

    fn compile<S: Scalar, const N: usize>(&self, fit: &Fitter<N>, target: f64) -> Maps<S, N> {
        let (par, u0, y0) = (self.par, self.u0, self.c.y_sky0);
        let top = 2.0 - y0;
        let ms = refine::<S>(u0, 1.0 + u0, target, "star", |a, b| self.star_piece(a, b, N, target));
        let mk = refine::<S>(self.g0, top, target, "sky", |a, b| self.sky_piece(a, b, N, target));
        Maps {
            c: self.c.cast(),
            star: LogMap::compile(u0, 1.0 + u0, ms, fit, |u| star_functions(&self.ends, self.t0, u - u0)),
            sky: LogMap::compile(self.g0, top, mk, fit, |u| sky_functions(self.ends.vc, self.kappa, (u + y0).min(2.0))),
            spin: Spin::of::<S>(self.c.s, self.span),
        }
        .checked(&par)
    }
    /// Truncation bound of a piece `[a, b]` of the star map, `N` coefficients.
    pub(crate) fn star_piece(&self, a: f64, b: f64, n: usize, target: f64) -> PieceBound {
        bound::star_piece(&self.par, a - self.u0, b - self.u0, n - 1, target)
    }
    pub(crate) fn sky_piece(&self, a: f64, b: f64, n: usize, target: f64) -> PieceBound {
        bound::sky_piece(&self.par, a + self.c.y_sky0, b + self.c.y_sky0, n - 1, target)
    }
    pub(crate) fn maps(&self) -> &Maps<f64, N64> {
        self.maps64.get_or_init(|| self.compile(&FITTER64, TRUNCATION_TARGET))
    }
    pub(crate) fn maps_f32(&self) -> &Maps<f32, N32> {
        self.maps32.get_or_init(|| self.compile(&FITTER32, TRUNCATION_TARGET_32))
    }
    /// Compile the maps now instead of in the first traced run.
    pub fn warm_up(&self, single: bool) {
        if single {
            self.maps_f32();
        }
        if !single || !self.narrow || self.equidistant {
            self.maps();
        }
    }

    /// Force the portable kernels (tests).
    #[doc(hidden)]
    pub fn portable(mut self) -> Frame {
        self.avx = false;
        self
    }
    /// Leave the body-frame vectors (`k_body`, and `dir` on star pixels)
    /// unwritten: faster when only the angles are wanted.
    pub fn without_vectors(mut self) -> Frame {
        self.vectors = false;
        self
    }
    pub fn camera(&self) -> &Camera {
        &self.cam
    }
    pub fn star(&self) -> &Star {
        &self.star
    }
    /// Number of polynomial pieces `(star, sky)` of the double and the single maps.
    pub fn pieces(&self) -> [(usize, usize); 2] {
        let (a, b) = (self.maps(), self.maps_f32());
        [(a.star.len(), a.sky.len()), (b.star.len(), b.sky.len())]
    }

    #[inline(always)]
    fn row_start(&self, i0: u32, j: u32, len: usize) -> (f64, f64) {
        assert!(
            len <= RUN && i0 as usize + len <= self.cam.width as usize && j < self.cam.height,
            "run of {len} pixels at column {i0}, row {j} leaves the {}x{} image", self.cam.width, self.cam.height
        );
        ((i0 as f64 + 0.5 - self.cam.cx) * self.c.invf, (self.cam.cy - (j as f64 + 0.5)) * self.c.invf)
    }

    /// Trace `len` pixels of row `j` from column `i0`, at pixel centres.
    pub fn trace_run(&self, i0: u32, j: u32, len: usize, out: &mut Run) {
        let (x0, y) = self.row_start(i0, j, len);
        if self.equidistant {
            let x: [f64; RUN] = std::array::from_fn(|k| if k < len { x0 + k as f64 * self.c.invf } else { x0 });
            return self.trace_plane(&x, &[y; RUN], len, out);
        }
        let m = self.maps();
        let mode = Mode { spin: m.spin, vectors: self.vectors, near: self.near };
        let row = Row::new(&self.c, x0, y);
        #[cfg(target_arch = "x86_64")]
        if self.avx {
            // SAFETY: self.avx is set only when avx2 and fma were detected.
            return unsafe {
                match (mode.spin, mode.near, mode.vectors) {
                    // the cases a renderer meets get their own code
                    (Spin::Slow, false, false) => x86::row::<false>(m, &row, len, out),
                    (Spin::Slow, false, true) => x86::row::<true>(m, &row, len, out),
                    _ => x86::any(m, mode, &row, len, out),
                }
            };
        }
        kernel::<Lanes64, _, N64>(m, mode, &row, len, out);
    }

    /// The same in single precision, twice as many pixels per instruction.
    /// Bounds: [`Frame::certificate`]. Wide fields (focal length below 330 px)
    /// and equidistant images are traced in double precision and rounded.
    pub fn trace_run32(&self, i0: u32, j: u32, len: usize, out: &mut Run32) {
        if self.equidistant || !self.narrow {
            let mut run = Run::new();
            self.trace_run(i0, j, len, &mut run);
            return out.round_from(&run);
        }
        let (x0, y) = self.row_start(i0, j, len);
        let m = self.maps_f32();
        let mode = Mode { spin: m.spin, vectors: self.vectors, near: self.near };
        #[cfg(target_arch = "x86_64")]
        if self.avx {
            // SAFETY: as above.
            return unsafe {
                match (mode.spin, mode.near, mode.vectors) {
                    (Spin::Slow, false, false) => x86::row32::<false>(m, &self.c, x0, y, len, out),
                    (Spin::Slow, false, true) => x86::row32::<true>(m, &self.c, x0, y, len, out),
                    _ => x86::any32(m, mode, &Row32::new(&self.c, x0, y), len, out),
                }
            };
        }
        kernel::<Lanes32, _, N32>(m, mode, &Row32::new(&self.c, x0, y), len, out);
    }

    /// Trace arbitrary continuous pixel positions (at most RUN).
    pub fn trace_points(&self, xs: &[f64], ys: &[f64], out: &mut Run) {
        assert!(xs.len() == ys.len() && xs.len() <= RUN, "{} x and {} y positions, RUN = {RUN}", xs.len(), ys.len());
        let (mut px, mut py) = ([0.0; RUN], [0.0; RUN]);
        for (i, (x, y)) in xs.iter().zip(ys).enumerate() {
            assert!(x.is_finite() && y.is_finite(), "pixel position ({x}, {y})");
            px[i] = (x - self.cam.cx) * self.c.invf;
            py[i] = (self.cam.cy - y) * self.c.invf;
            assert!(
                !self.equidistant || px[i].hypot(py[i]) <= std::f64::consts::PI,
                "equidistant position ({x}, {y}) is beyond a field angle of pi"
            );
        }
        self.trace_plane(&px, &py, xs.len(), out);
    }

    /// Image positions in focal lengths.
    fn trace_plane(&self, x: &[f64; RUN], y: &[f64; RUN], len: usize, out: &mut Run) {
        let mut n = Sights([[0.0; RUN]; 3]);
        #[cfg(target_arch = "x86_64")]
        if self.avx {
            // SAFETY: as above.
            unsafe { x86::project(x, y, self.equidistant, &mut n) };
            return self.trace_vectors(&n, len, out);
        }
        project::<Lanes64>(x, y, self.equidistant, &mut n);
        self.trace_vectors(&n, len, out);
    }

    /// Trace unit sight directions in camera axes (at most RUN).
    pub fn trace_sights(&self, n: &[V3], out: &mut Run) {
        assert!(n.len() <= RUN, "{} sight directions, RUN = {RUN}", n.len());
        let mut src = Sights([[0.0; RUN]; 3]);
        for (i, v) in n.iter().enumerate() {
            assert!((norm(*v) - 1.0).abs() < 1e-12, "sight direction {v:?} is not a unit vector");
            // The kernel works on whole vectors: the last sight fills the rest.
            let end = if i + 1 == n.len() { RUN } else { i + 1 };
            for k in 0..3 {
                src.0[k][i..end].fill(v[k]);
            }
        }
        self.trace_vectors(&src, n.len(), out);
    }

    fn trace_vectors(&self, n: &Sights, len: usize, out: &mut Run) {
        let m = self.maps();
        let mode = Mode { spin: m.spin, vectors: self.vectors, near: self.near };
        #[cfg(target_arch = "x86_64")]
        if self.avx {
            // SAFETY: as above.
            return unsafe { x86::any(m, mode, n, len, out) };
        }
        kernel::<Lanes64, _, N64>(m, mode, n, len, out);
    }
}

impl<S: Scalar, const N: usize> Maps<S, N> {
    fn checked(self, par: &MapParams) -> Self {
        assert!(self.star.len() > 0 && self.sky.len() > 0, "empty map for {par:?}");
        self
    }
}

/// The AVX2+FMA instantiations. Call only after the features were detected.
#[cfg(target_arch = "x86_64")]
mod x86 {
    use super::*;
    use crate::simd::{Twin, avx};
    type F64x4 = Twin<avx::F64x4>;
    type F32x8 = Twin<avx::F32x8>;

    #[target_feature(enable = "avx2,fma")]
    pub unsafe fn row<const VECTORS: bool>(m: &Maps<f64, N64>, src: &Row, len: usize, out: &mut Run) {
        kernel::<F64x4, _, N64>(m, Mode { spin: Spin::Slow, vectors: VECTORS, near: false }, src, len, out);
    }
    #[target_feature(enable = "avx2,fma")]
    pub unsafe fn row32<const VECTORS: bool>(m: &Maps<f32, N32>, c: &Consts<f64>, x0: f64, y: f64, len: usize, out: &mut Run32) {
        kernel::<F32x8, _, N32>(m, Mode { spin: Spin::Slow, vectors: VECTORS, near: false }, &Row32::new(c, x0, y), len, out);
    }
    #[target_feature(enable = "avx2,fma")]
    pub unsafe fn any<S: Source<F64x4>>(m: &Maps<f64, N64>, mode: Mode, src: &S, len: usize, out: &mut Run) {
        kernel::<F64x4, S, N64>(m, mode, src, len, out);
    }
    #[target_feature(enable = "avx2,fma")]
    pub unsafe fn any32<S: Source<F32x8>>(m: &Maps<f32, N32>, mode: Mode, src: &S, len: usize, out: &mut Run32) {
        kernel::<F32x8, S, N32>(m, mode, src, len, out);
    }
    #[target_feature(enable = "avx2,fma")]
    pub unsafe fn project(x: &[f64; RUN], y: &[f64; RUN], equidistant: bool, out: &mut Sights) {
        super::project::<F64x4>(x, y, equidistant, out);
    }
}
