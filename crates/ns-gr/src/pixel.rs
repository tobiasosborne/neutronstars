//! The pixel kernel. DERIVATION.md, "The pixel kernel".
//!
//! Per pixel the static-frame sight vector `K` and energy `E` are linear forms of
//! the camera sight vector (one Lorentz projection). All transcendental content
//! sits in two certified maps: star pixels need `cos psi`, `sin psi / sin alpha`
//! and the delay as functions of `w = cos alpha`; sky pixels need `cos Phi`,
//! `kappa sin Phi / sin xi` as functions of `Y = 1 - cos xi`. The rest is algebra.
//!
//! The same source runs in `f64` (four lanes) and `f32` (eight lanes).
use crate::maps::LogMap;
use crate::real::Dd;
use crate::simd::{Scalar, Vector, Wide};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};
use std::sync::LazyLock;

pub const RUN: usize = 128;

/// `atan(sqrt z)/sqrt z` on `[0, tan^2(pi/8)]`, highest power first: twelve
/// coefficients for `f64` and seven for `f32`.
pub(crate) struct Atan {
    pub double: [f64; 12],
    pub single: [f64; 7],
}
pub(crate) static ATAN: LazyLock<Atan> = LazyLock::new(|| Atan { double: atan_coefficients(), single: atan_coefficients() });

/// Results of one run of pixels, structure of arrays. See API.md. Hand the same
/// `RunOf` back for the next run unmodified: the kernel remembers which arrays
/// are still zero.
#[repr(C, align(64))]
#[derive(Clone, Debug)]
pub struct RunOf<S: Scalar> {
    pub hit: [S::Mask; RUN],
    pub dir: [[S; RUN]; 3],
    pub g: [S; RUN],
    pub colat: [S; RUN],
    pub lon: [S; RUN],
    pub cos_em: [S; RUN],
    pub k_body: [[S; RUN]; 3],
    pub delay: [S; RUN],
    pub pol: [[S; RUN]; 2],
    pub len: usize,
    pub hits: usize,
    /// every star-only field is zero in every lane
    clean: bool,
}
pub type Run = RunOf<f64>;
pub type Run32 = RunOf<f32>;
impl<S: Scalar> Default for RunOf<S> {
    fn default() -> Self {
        RunOf::new()
    }
}
impl<S: Scalar> RunOf<S> {
    pub fn new() -> Self {
        let z = [S::of(0.0); RUN];
        RunOf {
            hit: [S::MISS; RUN],
            dir: [z; 3],
            g: z,
            colat: z,
            lon: z,
            cos_em: z,
            k_body: [z; 3],
            delay: z,
            pol: [z; 2],
            len: 0,
            hits: 0,
            clean: true,
        }
    }
}

/// Constants of the kernel. Axes: `e2 = axis x r_hat`, `e1 = e2 x r_hat`, so that
/// the spin axis has no component on `e2`; `Theta` is the angle between the spin
/// axis and `r_hat`. Primed axes: `z'` the spin axis, `y' = e2`.
/// `q = K_perp / kappa` is the sight vector in units of the star's radius.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Consts<T> {
    /// `K_in, q_1, q_2, E` as linear forms of `(n_right, n_up, n_fwd, |n|)`
    pub form: [[T; 4]; 4],
    /// close camera (`Mode::near`): `E^2 cos^2 alpha = near[0] K_in^2 - near[1] E^2`;
    /// otherwise it is `E^2 - q^2`
    pub near: [T; 2],
    pub kappa2: T,
    /// `nu_cam/nu_inf = |n| / (E sqrt(1 - v_c))` (gr.frequency-ratio-general)
    pub irt_fc: T,
    /// `r_hat, e1, e2` in W
    pub axes: [[T; 3]; 3],
    /// `sin Theta`, `cos Theta`
    pub st: T,
    pub ct: T,
    /// body longitude of the `x'` axis for the radial ray's emission time, and
    /// its sine and cosine
    pub lon0: T,
    pub lon0_sc: [T; 2],
    /// `l = r_cam x p / R = lk (q_2 e1 - q_1 e2)`, `lk = b_max/R` at the camera's
    /// energy; also times `sin Theta`, `cos Theta`
    pub lk: T,
    pub lk_st: T,
    pub lk_ct: T,
    /// `E_R = er E` static energy at the surface
    pub er: T,
    /// `s = omega R / (c sqrt(1 - x_g))`, so `beta_s = s sin(theta)`
    pub s: T,
    /// `s lk sin Theta`, `s^2`, `s^2/2`
    pub s_lk_st: T,
    /// `E_R/E s`, and that times `sin Theta`
    pub er_s: T,
    pub er_s_st: T,
    pub sq: T,
    pub half_sq: T,
    /// phase per unit of map delay (omega r_g / c)
    pub phase: T,
    pub delay0: T,
    pub delay1: T,
    /// camera legs (right, up, forward) on `(e1, e2)`, times `POL_SCALE`
    pub legs: [[T; 2]; 3],
    pub u_star0: T,
    pub u_star_max: T,
    pub y_sky0: T,
    pub u_sky_min: T,
    pub u_sky_max: T,
    /// focal lengths per pixel
    pub invf: T,
    pub lit: Literals<T>,
}
/// Numbers of the short series, kept next to the constants for `Wide`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Literals<T> {
    pub one: T,
    /// `atan t = t + t^3 (atan[0] + t^2 (atan[1] + ...))`
    pub atan: [T; 4],
    pub anchor_tan: T,
    pub tau: T,
    pub inv_tau: T,
}
type Wides<V> = Consts<Wide<<V as Vector>::S>>;

/// Keeps the products of the polarisation (sixth power of the distance from
/// the centre) inside the range of `f32`.
pub(crate) const POL_SCALE: f64 = (1u64 << 30) as f64;

impl<T> Consts<T> {
    /// Apply `f` to every number.
    pub fn map<U>(&self, f: impl Fn(&T) -> U) -> Consts<U> {
        let f = &f;
        let two = |a: &[T; 2]| [f(&a[0]), f(&a[1])];
        let three = |a: &[T; 3]| [f(&a[0]), f(&a[1]), f(&a[2])];
        let four = |a: &[T; 4]| [f(&a[0]), f(&a[1]), f(&a[2]), f(&a[3])];
        let l = &self.lit;
        Consts {
            form: [four(&self.form[0]), four(&self.form[1]), four(&self.form[2]), four(&self.form[3])],
            near: two(&self.near),
            kappa2: f(&self.kappa2),
            irt_fc: f(&self.irt_fc),
            axes: [three(&self.axes[0]), three(&self.axes[1]), three(&self.axes[2])],
            st: f(&self.st),
            ct: f(&self.ct),
            lon0: f(&self.lon0),
            lon0_sc: two(&self.lon0_sc),
            lk: f(&self.lk),
            lk_st: f(&self.lk_st),
            lk_ct: f(&self.lk_ct),
            er: f(&self.er),
            s: f(&self.s),
            s_lk_st: f(&self.s_lk_st),
            er_s: f(&self.er_s),
            er_s_st: f(&self.er_s_st),
            sq: f(&self.sq),
            half_sq: f(&self.half_sq),
            phase: f(&self.phase),
            delay0: f(&self.delay0),
            delay1: f(&self.delay1),
            legs: [two(&self.legs[0]), two(&self.legs[1]), two(&self.legs[2])],
            u_star0: f(&self.u_star0),
            u_star_max: f(&self.u_star_max),
            y_sky0: f(&self.y_sky0),
            u_sky_min: f(&self.u_sky_min),
            u_sky_max: f(&self.u_sky_max),
            invf: f(&self.invf),
            lit: Literals {
                one: f(&l.one),
                atan: four(&l.atan),
                anchor_tan: f(&l.anchor_tan),
                tau: f(&l.tau),
                inv_tau: f(&l.inv_tau),
            },
        }
    }
}
impl Consts<f64> {
    pub fn cast<S: Scalar>(&self) -> Consts<Wide<S>> {
        let mut c = self.map(|x| Wide::<S>::of(*x));
        // the last argument that is inside the last piece
        c.u_star_max = Wide([S::of(self.u_star_max).next_down(); 8]);
        c.u_sky_max = Wide([S::of(self.u_sky_max).next_down(); 8]);
        if S::FRACTION != 52 {
            c.lit.anchor_tan = Wide::of(ANCHOR_TAN32);
        }
        c
    }
}

/// Which series are exact to rounding for `s` and the phase spread of the disc.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Spin {
    /// `s^4/8` and the fifth order in the phase are below the unit roundoff
    Slow,
    /// `s <= 5e-3`, phase spread `<= 5e-3`
    Medium,
    Fast,
}
impl Spin {
    pub(crate) fn of<S: Scalar>(s: f64, span: f64) -> Spin {
        if s.abs().powi(4) / 8.0 <= 0.1 * S::U && span.powi(4) / 24.0 <= 0.1 * S::U {
            Spin::Slow
        } else if s.abs() <= 5e-3 && span <= 5e-3 {
            Spin::Medium
        } else {
            Spin::Fast
        }
    }
}

/// Compile-time constants of the hot instantiations, plain values elsewhere.
#[derive(Clone, Copy)]
pub(crate) struct Mode {
    pub spin: Spin,
    /// write the body-frame vectors
    pub vectors: bool,
    /// the camera is so close that `cos^2 alpha` must come from `K_in`
    pub near: bool,
}

/// One vector of sight directions and what the kernel needs of them.
#[derive(Clone, Copy)]
pub(crate) struct Sight<V> {
    /// `|n|`
    pub l: V,
    /// `K_in, q_1, q_2, E`
    pub k: [V; 4],
    /// Coefficients on `(q_2, -q_1)` of the camera components of the
    /// orbit-plane normal `l`: `(n_up^2 + n_fwd^2) l_r - n_right (n_up l_u +
    /// n_fwd l_f)` and `n_fwd l_u - n_up l_f`.
    pub az: [V; 2],
    pub bz: [V; 2],
}

pub(crate) trait Source<V: Vector> {
    /// Pixels `i..i + N` of the run; `pos` holds the same numbers as lanes.
    fn sight(&self, i: usize, pos: V, c: &Wides<V>) -> Sight<V>;
}

/// What a row of pinhole pixels has in common: the constant parts of `K` and
/// of the polarisation coefficients (see [`Sight`]).
struct RowParts<T> {
    k: [T; 4],
    h2: T,
    /// `az = legs + n_right slope`
    legs: [T; 2],
    slope: [T; 2],
    bz: [T; 2],
}
#[inline(always)]
fn row_parts<T: Scalar>(c: &Consts<T>, y: T) -> RowParts<T> {
    let (m, g) = (&c.form, &c.legs);
    let h2 = y * y + T::of(1.0);
    RowParts {
        k: [m[0][1] * y + m[0][2], m[1][1] * y + m[1][2], m[2][1] * y + m[2][2], m[3][1] * y + m[3][2]],
        h2,
        legs: [h2 * g[0][0], h2 * g[0][1]],
        slope: [-(g[1][0] * y + g[2][0]), -(g[1][1] * y + g[2][1])],
        bz: [g[1][0] - g[2][0] * y, g[1][1] - g[2][1] * y],
    }
}
/// `q_1` is moved off zero by an amount far below its rounding: a ray through
/// the exact centre then has a plane, the one the reference uses.
pub(crate) const NUDGE: f64 = 1e-30;
/// The same for `f32`, a hundred-millionth of the star's radius.
pub(crate) const NUDGE32: f64 = 1e-8;

/// A row of pinhole pixels in `f64`.
pub(crate) struct Row<T> {
    x0: T,
    p: RowParts<T>,
}
impl<T: Scalar> Row<T> {
    /// `x0`, `y`: image position of the first pixel in focal lengths.
    #[inline(always)]
    pub fn new(c: &Consts<T>, x0: T, y: T) -> Self {
        Row { x0, p: row_parts(c, y) }
    }
}
impl<V: Vector> Source<V> for Row<V::S> {
    #[inline(always)]
    fn sight(&self, _: usize, pos: V, c: &Wides<V>) -> Sight<V> {
        let (s, w) = (V::splat, V::wide);
        let x = pos.fma(w(&c.invf), s(self.x0));
        let RowParts { k: r, h2, legs, slope, bz } = &self.p;
        let l = x.fma(x, s(*h2)).sqrt();
        let m = &c.form;
        let k = [
            x.fma(w(&m[0][0]), l.fma(w(&m[0][3]), s(r[0]))),
            x.fma(w(&m[1][0]), l.fma(w(&m[1][3]), s(r[1]))).add(V::lit(NUDGE)),
            x.fma(w(&m[2][0]), l.fma(w(&m[2][3]), s(r[2]))),
            x.fma(w(&m[3][0]), l.fma(w(&m[3][3]), s(r[3]))),
        ];
        let az = [x.fma(s(slope[0]), s(legs[0])), x.fma(s(slope[1]), s(legs[1]))];
        Sight { l, k, az, bz: [s(bz[0]), s(bz[1])] }
    }
}

/// A row of pinhole pixels in the short format `T` (`f32`): everything at the
/// middle of the run is computed in the long format `D` (`f64`), the pixels
/// only add the change from there. So the position on the star's disc keeps the
/// relative precision of `T` however small the star is on the sky.
pub(crate) struct Row32<T> {
    /// `n_right` and `|n|` in the middle of the run
    x: T,
    l: T,
    /// half a run in focal lengths
    half: T,
    /// `|n| - l` in powers of the distance from the middle
    dl: [T; 6],
    pub k: [T; 4],
    legs: [T; 2],
    slope: [T; 2],
    bz: [T; 2],
}
/// Largest half length of a run in focal lengths that [`Row32`] takes: the
/// remainder of the series of `|n|` is below `1.11/7 0.092^7 = 9e-9`.
pub(crate) const ROW32_MAX: f64 = 0.092;
impl<T: Scalar> Row32<T> {
    #[inline(always)]
    pub fn new<D: Scalar>(c: &Consts<D>, x0: D, y: D) -> Self {
        let RowParts { k: r, h2, legs, slope, bz } = row_parts(c, y);
        let f = D::of;
        // the lanes subtract the rounded product, so the middle is where that puts it
        let half: T = (f((RUN / 2) as f64) * c.invf).cast();
        let x = x0 + half.cast();
        let l = (x.square() + h2).root();
        // sqrt(1 + 2 u s + s^2) = 1 + sum (-1)^n (P_{n-2}(u) - P_n(u))/(2n - 1) s^n
        let i = f(1.0) / l;
        let u = x * i;
        let (u2, w) = (u.square(), h2 * i * i);
        let mut dl = [
            u,
            f(0.5) * w,
            f(-0.5) * u * w,
            f(0.125) * w * (f(5.0) * u2 - f(1.0)),
            f(-0.125) * u * w * (f(7.0) * u2 - f(3.0)),
            f(0.0625) * w * ((f(21.0) * u2 - f(14.0)) * u2 + f(1.0)),
        ];
        let mut q = i;
        let mut n = 1;
        while n < 6 {
            dl[n] = dl[n] * q;
            q = q * i;
            n += 1;
        }
        let m = &c.form;
        let mut k = [T::of(0.0); 4];
        let mut j = 0;
        while j < 4 {
            k[j] = (m[j][0] * x + r[j] + m[j][3] * l).cast();
            j += 1;
        }
        k[1] = k[1] + T::of(NUDGE32);
        Row32 {
            x: x.cast(),
            l: l.cast(),
            half,
            dl: [dl[0].cast(), dl[1].cast(), dl[2].cast(), dl[3].cast(), dl[4].cast(), dl[5].cast()],
            k,
            legs: [legs[0].cast(), legs[1].cast()],
            slope: [slope[0].cast(), slope[1].cast()],
            bz: [bz[0].cast(), bz[1].cast()],
        }
    }
}
impl<V: Vector> Source<V> for Row32<V::S> {
    #[inline(always)]
    fn sight(&self, _: usize, pos: V, c: &Wides<V>) -> Sight<V> {
        let (s, w) = (V::splat, V::wide);
        let d = pos.fms(w(&c.invf), s(self.half));
        let q = &self.dl;
        let p = d.fma(s(q[5]), s(q[4])).fma(d, s(q[3])).fma(d, s(q[2])).fma(d, s(q[1])).fma(d, s(q[0]));
        let dl = p.mul(d);
        let (m, k) = (&c.form, &self.k);
        let k = [
            d.fma(w(&m[0][0]), dl.fma(w(&m[0][3]), s(k[0]))),
            d.fma(w(&m[1][0]), dl.fma(w(&m[1][3]), s(k[1]))),
            d.fma(w(&m[2][0]), dl.fma(w(&m[2][3]), s(k[2]))),
            d.fma(w(&m[3][0]), dl.fma(w(&m[3][3]), s(k[3]))),
        ];
        let (x, g, r) = (d.add(s(self.x)), &self.slope, &self.legs);
        let az = [x.fma(s(g[0]), s(r[0])), x.fma(s(g[1]), s(r[1]))];
        Sight { l: dl.add(s(self.l)), k, az, bz: [s(self.bz[0]), s(self.bz[1])] }
    }
}

/// Unit sight vectors in camera axes.
pub(crate) struct Sights<T>(pub [[T; RUN]; 3]);
impl<V: Vector> Source<V> for Sights<V::S> {
    #[inline(always)]
    fn sight(&self, i: usize, _: V, c: &Wides<V>) -> Sight<V> {
        let w = V::wide;
        let (x, y, f) = (V::load(&self.0[0][i..]), V::load(&self.0[1][i..]), V::load(&self.0[2][i..]));
        let m = &c.form;
        let k = [
            x.fma(w(&m[0][0]), y.fma(w(&m[0][1]), f.fma(w(&m[0][2]), w(&m[0][3])))),
            x.fma(w(&m[1][0]), y.fma(w(&m[1][1]), f.fma(w(&m[1][2]), w(&m[1][3])))).add(V::lit(NUDGE)),
            x.fma(w(&m[2][0]), y.fma(w(&m[2][1]), f.fma(w(&m[2][2]), w(&m[2][3])))),
            x.fma(w(&m[3][0]), y.fma(w(&m[3][1]), f.fma(w(&m[3][2]), w(&m[3][3])))),
        ];
        let g = &c.legs;
        let h2 = y.fma(y, f.mul(f));
        let along = [y.fma(w(&g[1][0]), f.mul(w(&g[2][0]))), y.fma(w(&g[1][1]), f.mul(w(&g[2][1])))];
        Sight {
            l: V::lit(1.0),
            k,
            az: [h2.fms(w(&g[0][0]), x.mul(along[0])), h2.fms(w(&g[0][1]), x.mul(along[1]))],
            bz: [y.fnma(w(&g[2][0]), f.mul(w(&g[1][0]))), y.fnma(w(&g[2][1]), f.mul(w(&g[1][1])))],
        }
    }
}
/// Unit sight vectors of image positions in focal lengths.
#[inline(always)]
pub(crate) fn project<V: Vector>(x: &[V::S; RUN], y: &[V::S; RUN], equidistant: bool, out: &mut Sights<V::S>) {
    let one = V::lit(1.0);
    for i in (0..RUN).step_by(V::N) {
        let (x, y) = (V::load(&x[i..]), V::load(&y[i..]));
        let q = x.fma(x, y.mul(y));
        let (f, k) = if equidistant {
            cos_sinc_sqrt(q)
        } else {
            let k = one.div(q.add(one).sqrt());
            (k, k)
        };
        x.mul(k).store(&mut out.0[0][i..]);
        y.mul(k).store(&mut out.0[1][i..]);
        f.store(&mut out.0[2][i..]);
    }
}

/// Outputs of one vector of star pixels.
#[derive(Clone, Copy)]
pub(crate) struct Star4<V> {
    pub g: V,
    pub cos_em: V,
    pub delay: V,
    /// numerator pair of `(cos 2 chi, sin 2 chi)` and their norm
    pub pa: V,
    pub pb: V,
    pub pn: V,
    /// primed-axes position and `rho = hypot(x, y)`
    pub x: V,
    pub y: V,
    pub z: V,
    pub rho: V,
    /// delay after the radial ray, `r_g/c`
    pub late: V,
    /// co-rotating direction, primed axes (when wanted)
    pub k: [V; 3],
}

/// The compiled maps of one precision.
pub(crate) struct Maps<S: Scalar, const N: usize> {
    pub c: Consts<Wide<S>>,
    pub star: LogMap<S, 3, N>,
    pub sky: LogMap<S, 2, N>,
    pub spin: Spin,
}

/// `(E^2 cos^2 alpha, q_1^2 + q_2^2)`
#[inline(always)]
pub(crate) fn classify<V: Vector>(p: &Sight<V>, c: &Wides<V>, near: bool) -> (V, V) {
    let [kin, q1, q2, e] = p.k;
    let kk = q1.fma(q1, q2.mul(q2));
    let e2 = e.mul(e);
    let num = if near {
        kin.mul(kin).fms(V::wide(&c.near[0]), e2.mul(V::wide(&c.near[1])))
    } else {
        e2.sub(kk)
    };
    (num, kk)
}

/// `E cos alpha`, `1/E`, `1/G`; `E_em = gamma_s G`.
#[inline(always)]
pub(crate) fn emission<V: Vector>(p: &Sight<V>, num: V, c: &Wides<V>) -> [V; 3] {
    let [_, _, q2, e] = p.k;
    let g = e.fma(V::wide(&c.er), q2.mul(V::wide(&c.s_lk_st)));
    let inv = V::wide(&c.lit.one).div(e.mul(g));
    let ie = inv.mul(g);
    [num.sqrt(), ie, inv.mul(e)]
}

#[inline(always)]
fn star_group<V: Vector, const N: usize, const CLAMP: bool>(m: &Maps<V::S, N>, mode: Mode, p: &Sight<V>, num: V, kk: V) -> Star4<V> {
    let c = &m.c;
    let num = if CLAMP { num.max(V::lit(0.0)) } else { num };
    let a = emission(p, num, c);
    let u0 = V::wide(&c.u_star0);
    let mut u = a[0].fma(a[1], u0);
    if CLAMP {
        // sky lanes carry anything, even E < 0
        u = u.max(u0).min(V::wide(&c.u_star_max));
    }
    star(c, mode, p, kk, a, m.star.eval(u))
}

/// Everything about the emitting point but the angles.
#[inline(always)]
pub(crate) fn star<V: Vector>(
    c: &Wides<V>, mode: Mode, p: &Sight<V>, kk: V, [ew, ie, ig]: [V; 3], [cp, sp, tt]: [V; 3],
) -> Star4<V> {
    let s = V::wide;
    let Sight { l, k: [_, q1, q2, e], az, bz } = *p;
    // emitting point, primed axes
    let se = sp.mul(ie);
    let a = se.mul(q1);
    let x = cp.fma(s(&c.st), a.mul(s(&c.ct)));
    let y = se.mul(q2);
    let z = cp.fms(s(&c.ct), a.mul(s(&c.st)));
    let rho2 = x.fma(x, y.mul(y));
    // sqrt(1 - beta_s^2)
    let rt = match mode.spin {
        Spin::Slow => rho2.fnma(s(&c.half_sq), s(&c.lit.one)),
        // 1 - q/2 - q^2/8 - q^3/16, q <= 2.5e-5
        Spin::Medium => {
            let q = rho2.mul(s(&c.sq));
            q.mul(q.fma(V::lit(-0.0625), V::lit(-0.125)).fma(q, V::lit(-0.5))).add(V::lit(1.0))
        }
        Spin::Fast => rho2.fnma(s(&c.sq), V::lit(1.0)).sqrt(),
    };
    let rg = rt.mul(ig);
    // E_R cos alpha
    let wr = ew.mul(s(&c.er));

    // polarisation: e_perp = ce L + sn L x p at the surface, L appears at
    // angle zeta on the camera sky; chi = zeta - eta
    let ce = kk.fma(s(&c.lk), e.mul(q2).mul(s(&c.er_s_st)));
    let sn = wr.mul(s(&c.s)).mul(q1.fma(x, y.mul(q2).mul(s(&c.ct))));
    let az = q2.fms(az[0], q1.mul(az[1]));
    let bz = l.mul(q2.fms(bz[0], q1.mul(bz[1])));
    let pa = az.fms(ce, bz.mul(sn));
    let pb = az.fma(sn, bz.mul(ce));

    // k'/E_em = [w E_R n + l x n] rt/G + (-y, x, 0) f2
    let k = if mode.vectors {
        // l = (lx, -ly, -lz)
        let (lx, ly, lz) = (q2.mul(s(&c.lk_ct)), q1.mul(s(&c.lk)), q2.mul(s(&c.lk_st)));
        let f1 = match mode.spin {
            Spin::Slow => s(&c.half_sq),
            _ => s(&c.sq).div(rt.add(V::lit(1.0))),
        };
        let f2 = lz.fma(f1, e.mul(s(&c.er_s))).mul(ig);
        [
            wr.fma(x, lz.fms(y, ly.mul(z))).fma(rg, y.mul(f2)),
            wr.fma(y, lz.fma(x, lx.mul(z)).xor(V::lit(-0.0))).fms(rg, x.mul(f2)),
            wr.fma(z, lx.fma(y, ly.mul(x))).mul(rg),
        ]
    } else {
        [x; 3]
    };
    Star4 {
        g: l.mul(rg),
        cos_em: wr.mul(rg).min(s(&c.lit.one)),
        delay: tt.fma(s(&c.delay1), s(&c.delay0)),
        late: tt,
        pa,
        pb,
        // of order (distance from the disc centre)^6: the floor only keeps the
        // division finite and must stay below everything the format can resolve
        pn: pa.fma(pa, pb.mul(pb)).max(V::lit(if V::S::FRACTION == 52 { 1e-200 } else { 1e-37 })),
        x,
        y,
        z,
        rho: rho2.sqrt(),
        k,
    }
}

/// A vector with its known azimuth and colatitude, all lanes equal:
/// `(x, y, atan2(y, x), rho, z, atan2(rho, z))`.
type Anchor<V> = [V; 6];
/// Largest tangent of the angle to the anchor on the short path.
pub(crate) const ANCHOR_TAN: f64 = 0.05;
pub(crate) const ANCHOR_TAN32: f64 = 0.15;

#[derive(Clone, Copy)]
pub(crate) struct Angles<V> {
    pub colat: V,
    /// longitude in the primed axes
    pub azimuth: V,
    /// `1/pn`
    pub ip: V,
}

/// `[cos, sin]` multiples of the azimuth and of the colatitude from the anchor.
#[inline(always)]
pub(crate) fn from_anchor<V: Vector>(p: &Star4<V>, [xr, yr, _, pr, zr, _]: Anchor<V>) -> [V; 4] {
    [
        p.x.fma(xr, p.y.mul(yr)),
        p.y.fms(xr, p.x.mul(yr)),
        p.z.fma(zr, p.rho.mul(pr)),
        p.rho.fms(zr, p.z.mul(pr)),
    ]
}
/// All tangents to the anchor are below `ANCHOR_TAN`. Strictly: a position or an
/// anchor on the spin axis has no azimuth and must take the full arc tangent,
/// and so must one so close that the products leave the range of `f32`.
#[inline(always)]
fn close_by<V: Vector>(r: &[V; 4], c: &Wides<V>) -> bool {
    let (t, sign) = (V::wide(&c.lit.anchor_tan), V::lit(-0.0));
    let slack = r[0].fms(t, r[1].and_not(sign)).min(r[2].fms(t, r[3].and_not(sign)));
    slack.gt(V::lit(1e-30)).bits() == full::<V>()
}
/// `(n1/d1, n2/d2, 1/n)`; one shared division when the range allows it.
#[inline(always)]
pub(crate) fn quotients<V: Vector>(n1: V, d1: V, n2: V, d2: V, pn: V, c: &Wides<V>) -> [V; 3] {
    let one = V::wide(&c.lit.one);
    let d12 = d1.mul(d2);
    let (id, ip) = if V::S::FRACTION == 52 {
        let inv = one.div(d12.mul(pn));
        (inv.mul(pn), inv.mul(d12))
    } else {
        (one.div(d12), one.div(pn))
    };
    [n1.mul(d2).mul(id), n2.mul(d1).mul(id), ip]
}
#[inline(always)]
pub(crate) fn short_angles<V: Vector>(pn: V, [d1, n1, d2, n2]: [V; 4], anchor: &Anchor<V>, c: &Wides<V>) -> Angles<V> {
    let [t1, t2, ip] = quotients(n1, d1, n2, d2, pn, c);
    Angles { azimuth: atan_short(t1, anchor[2], c), colat: atan_short(t2, anchor[5], c), ip }
}
#[inline(always)]
pub(crate) fn any_angles<V: Vector>(p: &Star4<V>, atan: &Atan, c: &Wides<V>) -> Angles<V> {
    let (n1, d1, f1) = atan_reduce(p.rho, p.z);
    let (n2, d2, f2) = atan_reduce(p.y, p.x);
    let [t1, t2, ip] = quotients(n1, d1, n2, d2, p.pn, c);
    Angles { colat: atan_finish(t1, f1, atan), azimuth: atan_finish(t2, f2, atan), ip }
}
#[inline(always)]
fn anchor_at<V: Vector>(p: &Star4<V>, a: &Angles<V>) -> Anchor<V> {
    [p.x.last(), p.y.last(), a.azimuth.last(), p.rho.last(), p.z.last(), a.colat.last()]
}

#[inline(always)]
fn angles<V: Vector>(p: &Star4<V>, anchor: &mut Option<Anchor<V>>, atan: &Atan, c: &Wides<V>) -> Angles<V> {
    if let Some(a) = *anchor {
        let r = from_anchor(p, a);
        if close_by(&r, c) {
            let out = short_angles(p.pn, r, &a, c);
            *anchor = Some(anchor_at(p, &out));
            return out;
        }
    }
    let out = any_angles(p, atan, c);
    *anchor = Some(anchor_at(p, &out));
    out
}
/// `a + atan t`, `|t| <= 0.05`: the first omitted term is `t^11/11 < 5e-16 t`
/// in `f64`; `f32` goes to 0.15, where it is `t^9/9 < 3e-8 t`.
#[inline(always)]
pub(crate) fn atan_short<V: Vector>(t: V, a: V, c: &Wides<V>) -> V {
    let (s, k) = (V::wide, &c.lit.atan);
    let z = t.mul(t);
    let p = if V::S::FRACTION == 52 {
        z.fma(s(&k[3]), s(&k[2])).fma(z, s(&k[1])).fma(z, s(&k[0]))
    } else {
        z.fma(s(&k[2]), s(&k[1])).fma(z, s(&k[0]))
    };
    p.mul(z).fma(t, t.add(a))
}

/// `(1/E, Y - Y_0)`, `Y = 1 - cos xi` without cancellation on the inward side.
#[inline(always)]
pub(crate) fn sky_argument<V: Vector>(p: &Sight<V>, kk: V, c: &Wides<V>, some_inward: bool, all_inward: bool) -> [V; 2] {
    let s = V::wide;
    let [kin, _, _, e] = p.k;
    let one = s(&c.lit.one);
    let (ie, y) = if !some_inward {
        let ie = one.div(e);
        (ie, e.sub(kin).mul(ie))
    } else {
        let zero = V::lit(0.0);
        let sum = e.add(if all_inward { kin } else { kin.max(zero) });
        let inv = one.div(e.mul(sum));
        let ie = inv.mul(sum);
        let y = kk.mul(inv).mul(s(&c.kappa2));
        (ie, if all_inward { y } else { y.select(kin.gt(zero), e.sub(kin).mul(ie)) })
    };
    [ie, y.sub(s(&c.y_sky0))]
}

/// `(dir, g)` of sky pixels.
#[inline(always)]
fn sky_group<V: Vector, const N: usize, const CLAMP: bool>(m: &Maps<V::S, N>, p: &Sight<V>, kk: V) -> ([V; 3], V) {
    let c = &m.c;
    let bits = p.k[0].gt(V::lit(0.0)).bits();
    let [ie, mut u] = sky_argument(p, kk, c, bits != 0, bits == full::<V>());
    if CLAMP {
        u = u.max(V::wide(&c.u_sky_min)).min(V::wide(&c.u_sky_max));
    }
    let [cc, ss] = m.sky.eval(u);
    sky(c, p, ie, cc, ss)
}
#[inline(always)]
pub(crate) fn sky<V: Vector>(c: &Wides<V>, p: &Sight<V>, ie: V, cc: V, ss: V) -> ([V; 3], V) {
    let s = V::wide;
    let [_, q1, q2, _] = p.k;
    let se = ss.mul(ie);
    let (a, b) = (se.mul(q1), se.mul(q2));
    let x = &c.axes;
    let dir = [
        cc.fma(s(&x[0][0]), a.fma(s(&x[1][0]), b.mul(s(&x[2][0])))),
        cc.fma(s(&x[0][1]), a.fma(s(&x[1][1]), b.mul(s(&x[2][1])))),
        cc.fma(s(&x[0][2]), a.fma(s(&x[1][2]), b.mul(s(&x[2][2])))),
    ];
    (dir, p.l.mul(ie).mul(s(&c.irt_fc)))
}

/// Mask bits of a vector that is all true.
#[inline(always)]
fn full<V: Vector>() -> u32 {
    ((1u64 << V::N) - 1) as u32
}

#[inline(always)]
pub(crate) fn kernel<V: Vector, S: Source<V>, const N: usize>(m: &Maps<V::S, N>, mode: Mode, src: &S, len: usize, out: &mut RunOf<V::S>) {
    let zero = V::lit(0.0);
    let atan = &*ATAN;
    out.len = len;
    let mut hits = 0;
    let was_clean = out.clean;
    let mut any = 0;
    let mut anchor: Option<Anchor<V>> = None;
    let mut pos = V::ramp();
    let mut at = 0;
    while at < len {
        // The compiler would load all constants before a loop of four turns and
        // spill them again; an opaque pointer keeps them as memory operands.
        let m = std::hint::black_box(m);
        let c = &m.c;
        let p = src.sight(at, pos, c);
        pos = pos.add(V::lit(V::N as f64));
        let (num, kk) = classify(&p, c, mode.near);
        let hit = num.ge(zero).and(p.k[0].gt(zero));
        let bits = hit.bits();
        any |= bits;
        if bits == full::<V>() {
            hits += V::N.min(len - at);
            let r = star_group::<V, N, false>(m, mode, &p, num, kk);
            let g = angles(&r, &mut anchor, atan, c);
            put_star(c, mode, out, at, &r, &g, None);
            out.hit[at..at + V::N].fill(V::S::HIT);
        } else if bits == 0 {
            put_sky(out, at, &sky_group::<V, N, false>(m, &p, kk));
            if !was_clean {
                for a in out.k_body.iter_mut().chain(&mut out.pol) {
                    a[at..at + V::N].fill(V::S::of(0.0));
                }
                for a in [&mut out.colat, &mut out.lon, &mut out.cos_em, &mut out.delay] {
                    a[at..at + V::N].fill(V::S::of(0.0));
                }
            }
            out.hit[at..at + V::N].fill(V::S::MISS);
            anchor = None;
        } else {
            put_sky(out, at, &sky_group::<V, N, true>(m, &p, kk));
            let r = star_group::<V, N, true>(m, mode, &p, num, kk);
            let g = any_angles(&r, atan, c);
            put_star(c, mode, out, at, &r, &g, Some(hit));
            for i in 0..V::N {
                let h = bits >> i & 1 == 1;
                out.hit[at + i] = if h { V::S::HIT } else { V::S::MISS };
                hits += (h && at + i < len) as usize;
            }
            anchor = None;
        }
        at += V::N;
    }
    out.hits = hits;
    out.clean = any == 0;
}

#[inline(always)]
fn put_sky<V: Vector>(out: &mut RunOf<V::S>, o: usize, r: &([V; 3], V)) {
    r.0[0].store(&mut out.dir[0][o..]);
    r.0[1].store(&mut out.dir[1][o..]);
    r.0[2].store(&mut out.dir[2][o..]);
    r.1.store(&mut out.g[o..]);
}

/// Write star pixels; with a mask, keep what is there (`dir`, `g`) or zero the
/// other lanes.
#[inline(always)]
fn put_star<V: Vector>(
    c: &Wides<V>, mode: Mode, out: &mut RunOf<V::S>, o: usize, r: &Star4<V>, a: &Angles<V>, mask: Option<V>,
) {
    put_over(&mut out.g, o, r.g, mask);
    put_or_zero(&mut out.cos_em, o, r.cos_em, mask);
    put_or_zero(&mut out.delay, o, r.delay, mask);
    let pol = polarisation(r, a.ip);
    put_or_zero(&mut out.pol[0], o, pol[0], mask);
    put_or_zero(&mut out.pol[1], o, pol[1], mask);
    put_or_zero(&mut out.colat, o, a.colat, mask);
    put_or_zero(&mut out.lon, o, longitude(c, r, a), mask);
    if mode.vectors {
        let [d, k] = vectors(c, mode, r);
        for i in 0..3 {
            put_over(&mut out.dir[i], o, d[i], mask);
            put_or_zero(&mut out.k_body[i], o, k[i], mask);
        }
    }
}
/// `(cos 2 chi, sin 2 chi)`
#[inline(always)]
pub(crate) fn polarisation<V: Vector>(r: &Star4<V>, ip: V) -> [V; 2] {
    // (pa^2 - pb^2, 2 pa pb)/(pa^2 + pb^2)
    let h = r.pa.add(r.pa).mul(ip);
    [h.fms(r.pa, V::lit(1.0)), h.mul(r.pb)]
}
/// Body longitude = primed longitude + offset + spin during the extra delay,
/// wrapped to `[-pi, pi]`.
#[inline(always)]
pub(crate) fn longitude<V: Vector>(c: &Wides<V>, r: &Star4<V>, a: &Angles<V>) -> V {
    let lon = r.late.fma(V::wide(&c.phase), a.azimuth.add(V::wide(&c.lon0)));
    lon.mul(V::wide(&c.lit.inv_tau)).round().fnma(V::wide(&c.lit.tau), lon)
}
/// `dir` and `k_body`: the primed axes turned by `lon0 + turn`.
#[inline(always)]
pub(crate) fn vectors<V: Vector>(c: &Wides<V>, mode: Mode, r: &Star4<V>) -> [[V; 3]; 2] {
    let (sd, cd) = sin_cos_small(r.late.mul(V::wide(&c.phase)), mode.spin);
    let (s0, c0) = (V::wide(&c.lon0_sc[0]), V::wide(&c.lon0_sc[1]));
    let (sn, cs) = (sd.fma(c0, cd.mul(s0)), sd.fnma(s0, cd.mul(c0)));
    let [kx, ky, kz] = r.k;
    [
        [r.x.fms(cs, r.y.mul(sn)), r.y.fma(cs, r.x.mul(sn)), r.z],
        [kx.fms(cs, ky.mul(sn)), ky.fma(cs, kx.mul(sn)), kz],
    ]
}
#[inline(always)]
fn put_or_zero<V: Vector>(a: &mut [V::S; RUN], o: usize, v: V, mask: Option<V>) {
    let v = match mask {
        Some(m) => v.and(m),
        None => v,
    };
    v.store(&mut a[o..]);
}
#[inline(always)]
fn put_over<V: Vector>(a: &mut [V::S; RUN], o: usize, v: V, mask: Option<V>) {
    let v = match mask {
        Some(m) => v.select(m, V::load(&a[o..])),
        None => v,
    };
    v.store(&mut a[o..]);
}

/// Largest turn of the star during the light-time spread of its disc, rad. The
/// first omitted term of the cosine is `1.2^20/20! = 1.6e-17`.
pub(crate) const SPAN_MAX: f64 = 1.2;
/// `(sin d, cos d)`: Taylor to rounding for the spans of [`Spin`].
#[inline(always)]
pub(crate) fn sin_cos_small<V: Vector>(d: V, spin: Spin) -> (V, V) {
    let s = V::lit;
    let q = d.mul(d);
    let (mut a, mut b) = (s(1.0), s(1.0));
    let mut n = match spin {
        Spin::Slow => 2,
        Spin::Medium => 4,
        Spin::Fast => 18,
    };
    while n >= 2 {
        let nf = n as f64;
        b = b.fma(q.mul(s(-1.0 / (nf * (nf - 1.0)))), s(1.0));
        a = a.fma(q.mul(s(-1.0 / (nf * (nf + 1.0)))), s(1.0));
        n -= 2;
    }
    (a.mul(d), b)
}

/// `(cos sqrt q, sin(sqrt q)/sqrt q)` for `0 <= q <= pi^2`, Taylor to q^14.
#[inline(always)]
fn cos_sinc_sqrt<V: Vector>(q: V) -> (V, V) {
    let s = V::lit;
    let (mut a, mut b) = (s(1.0), s(1.0));
    let mut n = 28;
    while n >= 2 {
        let nf = n as f64;
        b = b.fma(q.mul(s(-1.0 / (nf * (nf - 1.0)))), s(1.0));
        a = a.fma(q.mul(s(-1.0 / (nf * (nf + 1.0)))), s(1.0));
        n -= 2;
    }
    (b, a)
}

pub(crate) const TAN_PI_8: f64 = 0.414_213_562_373_095_05;

#[derive(Clone, Copy)]
pub(crate) struct AtanFlags<V> {
    pub big: V,
    pub swap: V,
    pub neg_x: V,
    pub sign: V,
}
/// `atan2(y, x)` reduced to `atan(num/den) + constants`, `|num/den| <= tan(pi/8)`.
#[inline(always)]
fn atan_reduce<V: Vector>(y: V, x: V) -> (V, V, AtanFlags<V>) {
    let s = V::lit;
    let sgn = s(-0.0);
    let (ax, ay) = (x.and_not(sgn), y.and_not(sgn));
    let swap = ay.gt(ax);
    // the pole of the body axes has no longitude: a tiny floor makes it 0
    let floor = if V::S::FRACTION == 52 { 1e-60 } else { 1e-18 };
    let (mx, mn) = (ax.max(ay).max(s(floor)), ax.min(ay));
    let big = mn.gt(mx.mul(s(TAN_PI_8)));
    let (num, den) = atan_quotient(mx, mn, big);
    (num, den, AtanFlags { big, swap, neg_x: x.and(sgn), sign: y.and(sgn) })
}
#[inline(always)]
pub(crate) fn atan_quotient<V: Vector>(mx: V, mn: V, big: V) -> (V, V) {
    (mn.sub(mx.and(big)), mx.add(mn.and(big)))
}
#[inline(always)]
pub(crate) fn atan_finish<V: Vector>(t: V, f: AtanFlags<V>, c: &Atan) -> V {
    let s = V::lit;
    let z = t.mul(t);
    let p = if V::S::FRACTION == 52 { horner(z, &c.double) } else { horner(z, &c.single) };
    let a = t.fma(p, s(FRAC_PI_4).and(f.big));
    let a = s(FRAC_PI_2).sub(a).select(f.swap, a);
    let a = s(PI).sub(a).select(f.neg_x, a);
    a.xor(f.sign)
}

#[inline(always)]
fn horner<V: Vector, const N: usize>(z: V, c: &[f64; N]) -> V {
    let mut p = V::lit(c[0]);
    let mut i = 1;
    while i < N {
        p = p.fma(z, V::lit(c[i]));
        i += 1;
    }
    p
}

fn atan_coefficients<const N: usize>() -> [f64; N] {
    // interpolate atan(sqrt z)/sqrt z at Chebyshev points of [0, tan^2(pi/8)]
    // in double-double; DERIVATION.md bounds the error by 2.4e-15 (N = 12) and 4e-9 (N = 7)
    let top = TAN_PI_8 * TAN_PI_8;
    let n = N;
    let x: Vec<Dd> = (0..n)
        .map(|j| Dd::new(0.5 * top * (1.0 + (std::f64::consts::PI * (j as f64 + 0.5) / n as f64).cos())))
        .collect();
    use crate::real::Real;
    // divided differences, then expansion to monomials
    let mut d: Vec<Dd> = x.iter().map(|&z| z.sqrt().atan2(Dd::new(1.0)) / z.sqrt()).collect();
    for k in 1..n {
        for j in (k..n).rev() {
            d[j] = (d[j] - d[j - 1]) / (x[j] - x[j - k]);
        }
    }
    let mut p = vec![Dd::new(0.0); n];
    for k in (0..n).rev() {
        for i in (0..n).rev() {
            let lower = if i > 0 { p[i - 1] } else { Dd::new(0.0) };
            p[i] = lower - p[i] * x[k];
        }
        p[0] = p[0] + d[k];
    }
    std::array::from_fn(|i| p[n - 1 - i].hi)
}

impl Run32 {
    /// Round a double-precision run.
    pub(crate) fn round_from(&mut self, r: &Run) {
        let f = |a: &[f64; RUN]| a.map(|x| x as f32);
        *self = Run32 {
            hit: r.hit.map(|h| h as u32),
            dir: [f(&r.dir[0]), f(&r.dir[1]), f(&r.dir[2])],
            g: f(&r.g),
            colat: f(&r.colat),
            lon: f(&r.lon),
            cos_em: f(&r.cos_em),
            k_body: [f(&r.k_body[0]), f(&r.k_body[1]), f(&r.k_body[2])],
            delay: f(&r.delay),
            pol: [f(&r.pol[0]), f(&r.pol[1])],
            len: r.len,
            hits: r.hits,
            clean: r.clean,
        };
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The fast paths are taken where, and only where, their series are exact:
    /// `s^4/8` and `span^4/24` against a tenth of the unit roundoff, then 5e-3.
    #[test]
    fn spin_mode_follows_the_series() {
        use Spin::*;
        let edge = |u: f64, k: f64| (0.1 * u * k).powf(0.25);
        let (d, f) = (f64::EPSILON / 2.0, f32::EPSILON as f64 / 2.0);
        assert_eq!((<f64 as Scalar>::U, <f32 as Scalar>::U), (d, f));
        for (s, span, double, single) in [
            (0.0, 0.0, Slow, Slow),
            (4.4e-5, 4.5e-5, Slow, Slow), // obs.rxj1856-spin-period, 12 km
            (0.999 * edge(d, 8.0), 0.0, Slow, Slow),
            (1.001 * edge(d, 8.0), 0.0, Medium, Slow),
            (-1.001 * edge(d, 8.0), 0.0, Medium, Slow),
            (0.0, 0.999 * edge(d, 24.0), Slow, Slow),
            (0.0, 1.001 * edge(d, 24.0), Medium, Slow),
            (5e-3, 5e-3, Medium, Slow),
            (5.001e-3, 0.0, Fast, Slow),
            (0.0, 5.001e-3, Fast, Slow),
            (0.999 * edge(f, 8.0), 0.0, Fast, Slow),
            (1.001 * edge(f, 8.0), 0.0, Fast, Fast),
            (0.0, 1.001 * edge(f, 24.0), Fast, Fast),
            (0.5, 0.5, Fast, Fast),
        ] {
            assert_eq!((Spin::of::<f64>(s, span), Spin::of::<f32>(s, span)), (double, single), "s = {s:e}, span = {span:e}");
        }
    }

    /// The short series at the ends of their ranges, against `f64` functions.
    #[test]
    fn series_of_sine_and_cosine() {
        use crate::simd::Portable;
        fn at<S: Scalar>(f: impl Fn(Portable<S, 4>) -> (Portable<S, 4>, Portable<S, 4>), x: f64) -> [f64; 2] {
            let (a, b) = f(Portable::splat(S::of(x)));
            [a, b].map(|v| {
                let mut out = [S::of(0.0); 4];
                v.store(&mut out);
                out[1].val()
            })
        }
        fn check<S: Scalar>(tol: f64) {
            let mut worst = [0f64; 2];
            let slow = (0.1 * S::U * 24.0).powf(0.25);
            for (spin, end) in [(Spin::Slow, slow), (Spin::Medium, 5e-3), (Spin::Fast, SPAN_MAX)] {
                for i in 0..=20 {
                    let d = S::of(end * i as f64 / 20.0);
                    let [s, c] = at::<S>(|v| sin_cos_small(v, spin), d.val());
                    // sin d to the rounding of d, that is relative
                    worst[0] = worst[0].max((s - d.val().sin()).abs() / end.min(1.0)).max((c - d.val().cos()).abs());
                }
            }
            for i in 0..=200 {
                let q = S::of(9.8696 * i as f64 / 200.0);
                let x = q.val().sqrt();
                let [c, s] = at::<S>(cos_sinc_sqrt, q.val());
                worst[1] = worst[1].max((c - x.cos()).abs()).max((s - if i == 0 { 1.0 } else { x.sin() / x }).abs());
            }
            println!("sin, cos of small angles {:.1e}; cos sqrt q, sin(sqrt q)/sqrt q {:.1e}; tol {tol:.1e}, 4 tol", worst[0], worst[1]);
            assert!(worst[0] <= tol && worst[1] <= 4.0 * tol);
        }
        check::<f64>(2.5e-16);
        check::<f32>(1.3e-7);
    }
}
