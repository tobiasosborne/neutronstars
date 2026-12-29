//! The compiled frame: constant matrices plus certified maps, one set per
//! precision, built on first use.
use crate::bound::{self, N32, N64};
use crate::camera::{Camera, Projection};
use crate::exact::{self, Ends};
use crate::maps::{Fitter, LogMap};
use crate::pixel::{Consts, Maps, Mode, ROW32_MAX, SPAN_MAX, Row, Row32, Sights, Source, kernel, project};
pub use crate::audit::Certificate;
pub use crate::pixel::{RUN, Run, Run32, Spin};
use crate::setup::{Starts, constants};
use crate::simd::{Portable, Scalar};
#[cfg(test)]
use crate::simd::Vector;
use crate::star::Star;
use crate::vec3::*;
use std::sync::{LazyLock, OnceLock};

pub(crate) static FITTER64: LazyLock<Fitter<N64>> = LazyLock::new(Fitter::new);
pub(crate) static FITTER32: LazyLock<Fitter<N32>> = LazyLock::new(Fitter::new);

type Lanes64 = Portable<f64, 8>;
type Lanes32 = Portable<f32, 32>;

pub struct Frame {
    pub(crate) cam: Camera,
    pub(crate) star: Star,
    pub(crate) ends: Ends<f64>,
    /// `1 - kappa^2`, without cancellation
    pub(crate) delta2: f64,
    pub(crate) x_r: f64,
    pub(crate) kappa: f64,
    pub(crate) c: Consts<f64>,
    /// phase the star turns during the light-time spread of its disc
    span: f64,
    /// where the maps start, see `Frame::new`
    pub(crate) u0: f64,
    g0: f64,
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
    pub(crate) equidistant: bool,
    pub(crate) near: bool,
    /// the frame fits the range of the `f32` rows, see [`Frame::trace_run32`]
    pub(crate) narrow: bool,
}

/// `psi/sin alpha` at `w = cos alpha`, and `sin alpha`.
fn arc_ratio(e: &Ends<f64>, w: f64) -> [f64; 2] {
    let sa = ((1.0 - w) * (1.0 + w)).sqrt();
    // radial limit: psi = beta dv, beta = sin(alpha)/x_R
    [if sa < 1e-9 { e.dv / Ends::rtq(e.vr) } else { exact::psi(e, sa, w) / sa }, sa]
}

/// `(cos psi, sin psi/sin alpha, delay)` as functions of `u = u0 + cos alpha`;
/// delay in `r_g/c` after the radial ray.
///
/// At fixed ends `dT = beta dpsi` (theorem 3), `beta = sin(alpha)/x_R`. So
/// `T = beta psi - (1/x_R) int_w^1 w' (psi/sin alpha)(w') dw'`,
/// and the arc is the only function that is needed.
fn star_map<S: Scalar, const N: usize>(e: &Ends<f64>, u0: f64, m: u32, fit: &Fitter<N>) -> LogMap<S, 3, N> {
    let ix = 1.0 / Ends::rtq(e.vr);
    let mut above = 0.0; // the integral from the upper end of the piece to w = 1
    LogMap::compile(u0, 1.0 + u0, m, fit, |p| {
        let w = p.u.map(|u| u - u0);
        let r = w.map(|w| arc_ratio(e, w));
        let (tail, all, low, high) = fit.integrals(&std::array::from_fn(|j| w[j] * r[j][0]));
        // the ends of a piece in units of its rounded half length
        let top = (p.ends[1] - 1.0) * high;
        let mut y = [[0.0; N]; 3];
        for j in 0..N {
            let [q, sa] = r[j];
            let (s, c) = (q * sa).sin_cos();
            y[0][j] = c;
            y[1][j] = if sa < 1e-9 { q } else { s / sa };
            y[2][j] = (sa * sa * q - (above + p.half * (tail[j] + top))) * ix;
        }
        above += p.half * (all + top - (p.ends[0] + 1.0) * low);
        y
    })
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

/// Range of the `f32` rows: longest `|n|` in focal lengths (field angle 86
/// degrees), Lorentz factor (the certified displacement grows like `gamma^3`),
/// and `sin` of the star's angular radius (its inverse is squared).
const CORNER_32: f64 = 16.0;
const GAMMA_32: f64 = 2.0;
const KAPPA_32: f64 = 1e-12;

impl Frame {
    pub fn new(star: &Star, cam: &Camera) -> Frame {
        let ev = &cam.ev;
        let ends_dd = Ends::new(star.rg, star.radius, ev.r);
        let ends = ends_dd.map(|x| x.hi);
        let (x_r, delta2) = (Ends::rtq(ends_dd.vr).hi, ends_dd.one_minus_kappa2().hi);
        let kappa = (Ends::rtq(ends_dd.vc) / Ends::rtq(ends_dd.vr)).hi;
        let cos_limb = delta2.sqrt();

        let u0 = bound::star_start(x_r, cos_limb / kappa);
        let (y0, g0) = bound::sky_start(x_r, kappa, cos_limb);
        let c = constants(star, cam, &ends_dd, &Starts { u0, y0, g0 }).map(|x| x.hi);
        let (f_px, equidistant) = match cam.projection {
            Projection::Pinhole { f_px } => (f_px, false),
            Projection::Equidistant { f_px } => (f_px, true),
        };
        // the delay grows with alpha (dT = beta dpsi), so the grazing ray has the most
        let span = c.phase.abs() * exact::late_rg(&ends, 1.0, 0.0);
        assert!(span <= SPAN_MAX, "the star turns by {span} rad during the light-time spread of its disc");
        #[cfg(target_arch = "x86_64")]
        let avx = is_x86_feature_detected!("avx2") && is_x86_feature_detected!("fma");
        #[cfg(not(target_arch = "x86_64"))]
        let avx = false;
        // refuses stars that are too compact now, not at the first pixel
        bound::row(x_r);
        let half_run = 0.5 * RUN as f64 / f_px;
        let corner = 1f64.hypot(cam.cx / f_px).hypot(cam.cy / f_px);
        let fits32 = corner <= CORNER_32 && ev.gamma <= GAMMA_32 && kappa >= KAPPA_32;
        Frame {
            cam: *cam,
            star: *star,
            ends,
            delta2,
            x_r,
            kappa,
            c,
            span,
            u0,
            g0,
            maps64: OnceLock::new(),
            maps32: OnceLock::new(),
            phi_limb: exact::sweep(ends.vc, kappa, cos_limb),
            y_span: 1.0 + cos_limb,
            a_limb: kappa.atan2(-cos_limb),
            avx,
            vectors: true,
            equidistant,
            near: c.kappa2 > 0.5,
            narrow: half_run <= ROW32_MAX && fits32,
        }
    }

    fn compile<S: Scalar, const N: usize>(&self, fit: &Fitter<N>, (ms, mk): (u32, u32)) -> Maps<S, N> {
        let (u0, y0) = (self.u0, self.c.y_sky0);
        Maps {
            c: self.c.cast(),
            star: star_map(&self.ends, u0, ms, fit),
            sky: LogMap::compile(self.g0, 2.0 - y0, mk, fit, |p| {
                let y = p.u.map(|u| sky_functions(self.ends.vc, self.kappa, (u + y0).min(2.0)));
                [y.map(|y| y[0]), y.map(|y| y[1])]
            }),
            spin: Spin::of::<S>(self.c.s, self.span),
        }
    }
    pub(crate) fn maps(&self) -> &Maps<f64, N64> {
        self.maps64.get_or_init(|| self.compile(&FITTER64, bound::row(self.x_r).double))
    }
    pub(crate) fn maps_f32(&self) -> &Maps<f32, N32> {
        self.maps32.get_or_init(|| self.compile(&FITTER32, bound::row(self.x_r).single))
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
    /// Bounds: [`Frame::certificate32`]. What single precision cannot hold is
    /// traced in double precision and rounded: focal lengths below 696 px,
    /// equidistant images, field angles beyond 86 degrees, cameras with
    /// `gamma > 2` or farther than `1e12` star radii.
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
                    _ => x86::any32(m, mode, &Row32::<f32>::new(&self.c, x0, y), len, out),
                }
            };
        }
        kernel::<Lanes32, _, N32>(m, mode, &Row32::<f32>::new(&self.c, x0, y), len, out);
    }

    /// Trace arbitrary continuous pixel positions (at most RUN), inside the
    /// image or not.
    pub fn trace_points(&self, xs: &[f64], ys: &[f64], out: &mut Run) {
        assert!(xs.len() == ys.len() && xs.len() <= RUN, "{} x and {} y positions, RUN = {RUN}", xs.len(), ys.len());
        let (mut px, mut py) = ([0.0; RUN], [0.0; RUN]);
        for (i, (x, y)) in xs.iter().zip(ys).enumerate() {
            assert!(x.is_finite() && y.is_finite(), "pixel position ({x}, {y})");
            px[i] = (x - self.cam.cx) * self.c.invf;
            py[i] = (self.cam.cy - y) * self.c.invf;
            let field = px[i].hypot(py[i]);
            assert!(
                !self.equidistant || field <= std::f64::consts::PI,
                "equidistant position ({x}, {y}) is beyond a field angle of pi"
            );
            assert!(field < 1e100, "position ({x}, {y}) is {field:e} focal lengths off the axis");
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

    /// Trace unit sight directions in camera axes (at most RUN). The length may
    /// be off by `1e-12`; it is divided out.
    pub fn trace_sights(&self, n: &[V3], out: &mut Run) {
        assert!(n.len() <= RUN, "{} sight directions, RUN = {RUN}", n.len());
        let mut src = Sights([[0.0; RUN]; 3]);
        for (i, v) in n.iter().enumerate() {
            let len = norm(*v);
            assert!((len - 1.0).abs() < 1e-12, "sight direction {v:?} is not a unit vector");
            // The kernel works on whole vectors: the last sight fills the rest.
            let end = if i + 1 == n.len() { RUN } else { i + 1 };
            for k in 0..3 {
                src.0[k][i..end].fill(v[k] / len);
            }
        }
        self.trace_vectors(&src, n.len(), out);
    }

    fn trace_vectors(&self, n: &Sights<f64>, len: usize, out: &mut Run) {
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

/// The AVX2+FMA instantiations. Call only after the features were detected.
#[cfg(target_arch = "x86_64")]
mod x86 {
    use super::*;
    use crate::simd::{Twin, avx};
    type F64x4 = Twin<avx::F64x4>;
    type F32x8 = Twin<Twin<avx::F32x8>>;

    #[target_feature(enable = "avx2,fma")]
    pub unsafe fn row<const VECTORS: bool>(m: &Maps<f64, N64>, src: &Row<f64>, len: usize, out: &mut Run) {
        kernel::<F64x4, _, N64>(m, Mode { spin: Spin::Slow, vectors: VECTORS, near: false }, src, len, out);
    }
    #[target_feature(enable = "avx2,fma")]
    pub unsafe fn row32<const VECTORS: bool>(m: &Maps<f32, N32>, c: &Consts<f64>, x0: f64, y: f64, len: usize, out: &mut Run32) {
        kernel::<F32x8, _, N32>(m, Mode { spin: Spin::Slow, vectors: VECTORS, near: false }, &Row32::<f32>::new(c, x0, y), len, out);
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
    pub unsafe fn project(x: &[f64; RUN], y: &[f64; RUN], equidistant: bool, out: &mut Sights<f64>) {
        super::project::<F64x4>(x, y, equidistant, out);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::exact::C_CGS;
    use crate::orbit::CameraEvent;
    use crate::real::{Dd, Real};

    #[test]
    fn star_maps_match_double_double() {
        for (r, h) in [(1.6, 1e-6), (1.6, 0.3), (1.6, 1e5), (1.8, 2.0), (2.9, 1e-3), (2.9, 20.0), (2.9, 1e8), (30.0, 1.0)] {
            let star = Star::new(0.5 * C_CGS * C_CGS, r);
            let ev = CameraEvent::static_at(&star, r * (1.0 + h), [0.0, 0.0, 1.0]);
            let cam = Camera::from_event(&star, ev, [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], Projection::Pinhole { f_px: 100.0 }, 8, 8);
            let f = Frame::new(&star, &cam);
            let e = Ends::new(star.rg, star.radius, ev.r);
            let mut worst = [0f64; 3];
            for i in 0..=400 {
                let u = f.u0 + (i as f64 / 400.0).powi(2);
                let w = Dd::diff(u, f.u0);
                let sa = ((Dd::new(1.0) - w) * (Dd::new(1.0) + w)).sqrt();
                let (s, c) = exact::psi(&e, sa, w).sin_cos();
                let mut y = [[0.0; 8]; 3];
                for (y, v) in y.iter_mut().zip(f.maps().star.eval(Lanes64::splat(u))) {
                    v.store(y);
                }
                worst[0] = worst[0].max((y[0][0] - c.hi).abs());
                if sa.hi > 0.0 {
                    worst[1] = worst[1].max((y[1][0] * sa.hi - s.hi).abs());
                }
                worst[2] = worst[2].max((y[2][0] - exact::late_rg(&e, sa, w).hi).abs() * f.x_r);
            }
            // near the photon sphere the arc amplifies the rounding of 1/beta
            let tol = if r < 1.7 { 1e-14 } else { 3e-15 };
            println!("star maps, R = {r} r_g, r = {:.3e} r_g, against double-double: cos psi {:.1e}, sin psi {:.1e}, delay {:.1e} b_max/c; tol {tol:e}", ev.r, worst[0], worst[1], worst[2]);
            assert!(worst.iter().all(|w| *w < tol));
        }
    }
}
