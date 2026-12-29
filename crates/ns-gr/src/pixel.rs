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
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};
use std::sync::LazyLock;

pub const RUN: usize = 64;

/// `atan(sqrt z)/sqrt z` on `[0, tan^2(pi/8)]`, degree 11, highest first.
static ATAN: LazyLock<[f64; ATAN_N]> = LazyLock::new(atan_coefficients);
const ATAN_N: usize = 12;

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
    /// `nu_cam/nu_inf = |n| / (E sqrt(1 - v_c))`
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
    /// `sqrt(1 + t) = 1 + t (bin[0] + t (bin[1] + ...))`
    pub bin: [T; 6],
    /// `atan t = t + t^3 (atan[0] + t^2 (atan[1] + ...))`
    pub atan: [T; 4],
    pub anchor_tan: T,
    pub tau: T,
    pub inv_tau: T,
}
pub(crate) const LITERALS: Literals<f64> = Literals {
    one: 1.0,
    bin: [0.5, -0.125, 1.0 / 16.0, -5.0 / 128.0, 7.0 / 256.0, -21.0 / 1024.0],
    atan: [-1.0 / 3.0, 0.2, -1.0 / 7.0, 1.0 / 9.0],
    anchor_tan: ANCHOR_TAN,
    tau: TAU,
    inv_tau: 1.0 / TAU,
};
type Wides<V> = Consts<Wide<<V as Vector>::S>>;

/// Keeps the products of the polarisation (sixth power of the distance from
/// the centre) inside the range of `f32`.
pub(crate) const POL_SCALE: f64 = (1u64 << 30) as f64;

impl Consts<f64> {
    pub fn cast<S: Scalar>(&self) -> Consts<Wide<S>> {
        let f = Wide::<S>::of;
        let l = &self.lit;
        Consts {
            form: self.form.map(|a| a.map(f)),
            near: self.near.map(f),
            kappa2: f(self.kappa2),
            irt_fc: f(self.irt_fc),
            axes: self.axes.map(|a| a.map(f)),
            st: f(self.st),
            ct: f(self.ct),
            lon0: f(self.lon0),
            lon0_sc: self.lon0_sc.map(f),
            lk: f(self.lk),
            lk_st: f(self.lk_st),
            lk_ct: f(self.lk_ct),
            er: f(self.er),
            s: f(self.s),
            s_lk_st: f(self.s_lk_st),
            sq: f(self.sq),
            half_sq: f(self.half_sq),
            phase: f(self.phase),
            delay0: f(self.delay0),
            delay1: f(self.delay1),
            legs: self.legs.map(|a| a.map(f)),
            u_star0: f(self.u_star0),
            u_star_max: Wide([S::of(self.u_star_max).next_down(); 8]),
            y_sky0: f(self.y_sky0),
            u_sky_min: f(self.u_sky_min),
            u_sky_max: Wide([S::of(self.u_sky_max).next_down(); 8]),
            invf: f(self.invf),
            lit: Literals {
                one: f(l.one),
                bin: l.bin.map(f),
                atan: l.atan.map(f),
                anchor_tan: f(l.anchor_tan),
                tau: f(l.tau),
                inv_tau: f(l.inv_tau),
            },
        }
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
    /// `n_right` and `|n|`
    pub x: V,
    pub l: V,
    /// `K_in, q_1, q_2, E`
    pub k: [V; 4],
    /// `n_up^2 + n_fwd^2`
    pub h2: V,
    /// coefficients on `(q_2, -q_1)` of `n_up l_u + n_fwd l_f` and `n_fwd l_u - n_up l_f`,
    /// `l` the camera components of the orbit-plane normal
    pub along: [V; 2],
    pub across: [V; 2],
}

pub(crate) trait Source<V: Vector> {
    /// Pixels `i..i + N` of the run; `pos` holds the same numbers as lanes.
    fn sight(&self, i: usize, pos: V, c: &Wides<V>) -> Sight<V>;
}

/// What a row of pinhole pixels has in common.
#[inline(always)]
fn row_constants(c: &Consts<f64>, y: f64) -> ([f64; 4], f64, [f64; 2], [f64; 2]) {
    let (m, g) = (&c.form, &c.legs);
    (
        [m[0][1] * y + m[0][2], m[1][1] * y + m[1][2], m[2][1] * y + m[2][2], m[3][1] * y + m[3][2]],
        y * y + 1.0,
        [g[1][0] * y + g[2][0], g[1][1] * y + g[2][1]],
        [g[1][0] - g[2][0] * y, g[1][1] - g[2][1] * y],
    )
}
/// `q_1` is moved off zero by an amount far below its rounding: a ray through
/// the exact centre then has a plane, the one the reference uses.
const NUDGE: f64 = 1e-30;
/// The same for `f32`, a hundred-millionth of the star's radius.
const NUDGE32: f64 = 1e-8;

/// A row of pinhole pixels in `f64`.
pub(crate) struct Row {
    x0: f64,
    c: [f64; 4],
    h2: f64,
    along: [f64; 2],
    across: [f64; 2],
}
impl Row {
    /// `x0`, `y`: image position of the first pixel in focal lengths.
    #[inline(always)]
    pub fn new(c: &Consts<f64>, x0: f64, y: f64) -> Row {
        let (c, h2, along, across) = row_constants(c, y);
        Row { x0, c, h2, along, across }
    }
}
impl<V: Vector<S = f64>> Source<V> for Row {
    #[inline(always)]
    fn sight(&self, _: usize, pos: V, c: &Wides<V>) -> Sight<V> {
        let (s, w) = (V::splat, V::wide);
        let x = pos.fma(w(&c.invf), s(self.x0));
        let l = x.fma(x, s(self.h2)).sqrt();
        let (m, r) = (&c.form, &self.c);
        let k = [
            x.fma(w(&m[0][0]), l.fma(w(&m[0][3]), s(r[0]))),
            x.fma(w(&m[1][0]), l.fma(w(&m[1][3]), s(r[1]))).add(V::lit(NUDGE)),
            x.fma(w(&m[2][0]), l.fma(w(&m[2][3]), s(r[2]))),
            x.fma(w(&m[3][0]), l.fma(w(&m[3][3]), s(r[3]))),
        ];
        let (a, b) = (self.along, self.across);
        Sight { x, l, k, h2: s(self.h2), along: [s(a[0]), s(a[1])], across: [s(b[0]), s(b[1])] }
    }
}

/// A row of pinhole pixels in `f32`: everything at the middle of the run is
/// computed in `f64`, the pixels only add the change from there. So the
/// position on the star's disc keeps the relative precision of `f32` however
/// small the star is on the sky.
pub(crate) struct Row32 {
    /// position, `|n|`, `2 x`, `1/|n|^2` in the middle of the run
    x: f32,
    l: f32,
    x2: f32,
    il2: f32,
    /// half a run in focal lengths
    half: f32,
    k: [f32; 4],
    h2: f32,
    along: [f32; 2],
    across: [f32; 2],
}
/// Largest relative change of `|n|^2` between the middle and the end of a run
/// that the series of [`Row32`] takes: the first omitted term is below 1e-9.
pub(crate) const ROW32_MAX: f64 = 0.1;
impl Row32 {
    #[inline(always)]
    pub fn new(c: &Consts<f64>, x0: f64, y: f64) -> Row32 {
        let (r, h2, along, across) = row_constants(c, y);
        // the lanes subtract the rounded product, so the middle is where that puts it
        let half = ((RUN / 2) as f64 * c.invf) as f32;
        let x = x0 + half as f64;
        let l2 = x * x + h2;
        let l = l2.sqrt();
        let m = &c.form;
        let mut k = [0.0f32; 4];
        for j in 0..4 {
            k[j] = (m[j][0] * x + r[j] + m[j][3] * l) as f32;
        }
        k[1] += NUDGE32 as f32;
        Row32 {
            x: x as f32,
            l: l as f32,
            x2: (2.0 * x) as f32,
            half,
            il2: (1.0 / l2) as f32,
            k,
            h2: h2 as f32,
            along: [along[0] as f32, along[1] as f32],
            across: [across[0] as f32, across[1] as f32],
        }
    }
}
impl<V: Vector<S = f32>> Source<V> for Row32 {
    #[inline(always)]
    fn sight(&self, _: usize, pos: V, c: &Wides<V>) -> Sight<V> {
        let (s, w) = (V::splat, V::wide);
        let d = pos.fms(w(&c.invf), s(self.half));
        // |n| = l sqrt(1 + t), binomial series to t^6
        let t = d.mul(d.add(s(self.x2))).mul(s(self.il2));
        let b = &c.lit.bin;
        let p = t.fma(w(&b[5]), w(&b[4])).fma(t, w(&b[3])).fma(t, w(&b[2])).fma(t, w(&b[1])).fma(t, w(&b[0]));
        let dl = p.mul(t).mul(s(self.l));
        let (m, k) = (&c.form, &self.k);
        let k = [
            d.fma(w(&m[0][0]), dl.fma(w(&m[0][3]), s(k[0]))),
            d.fma(w(&m[1][0]), dl.fma(w(&m[1][3]), s(k[1]))),
            d.fma(w(&m[2][0]), dl.fma(w(&m[2][3]), s(k[2]))),
            d.fma(w(&m[3][0]), dl.fma(w(&m[3][3]), s(k[3]))),
        ];
        let (a, b) = (self.along, self.across);
        Sight {
            x: d.add(s(self.x)),
            l: dl.add(s(self.l)),
            k,
            h2: s(self.h2),
            along: [s(a[0]), s(a[1])],
            across: [s(b[0]), s(b[1])],
        }
    }
}

/// Unit sight vectors in camera axes.
pub(crate) struct Sights(pub [[f64; RUN]; 3]);
impl<V: Vector<S = f64>> Source<V> for Sights {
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
        Sight {
            x,
            l: V::lit(1.0),
            k,
            h2: y.fma(y, f.mul(f)),
            along: [y.fma(w(&g[1][0]), f.mul(w(&g[2][0]))), y.fma(w(&g[1][1]), f.mul(w(&g[2][1])))],
            across: [y.fnma(w(&g[2][0]), f.mul(w(&g[1][0]))), y.fnma(w(&g[2][1]), f.mul(w(&g[1][1])))],
        }
    }
}
/// Unit sight vectors of image positions in focal lengths.
#[inline(always)]
pub(crate) fn project<V: Vector<S = f64>>(x: &[f64; RUN], y: &[f64; RUN], equidistant: bool, out: &mut Sights) {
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
    /// `phase x delay`
    pub turn: V,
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

/// `cos alpha`, `1/E`, `1/G`; `E_em = gamma_s G`.
#[inline(always)]
pub(crate) fn emission<V: Vector>(p: &Sight<V>, num: V, c: &Wides<V>) -> [V; 3] {
    let [_, _, q2, e] = p.k;
    let g = e.fma(V::wide(&c.er), q2.mul(V::wide(&c.s_lk_st)));
    let inv = V::wide(&c.lit.one).div(e.mul(g));
    let ie = inv.mul(g);
    [num.sqrt().mul(ie), ie, inv.mul(e)]
}

#[inline(always)]
fn star_group<V: Vector, const N: usize, const CLAMP: bool>(m: &Maps<V::S, N>, mode: Mode, p: &Sight<V>, num: V, kk: V) -> Star4<V> {
    let c = &m.c;
    let num = if CLAMP { num.max(V::lit(0.0)) } else { num };
    let a = emission(p, num, c);
    let u0 = V::wide(&c.u_star0);
    let mut u = a[0].add(u0);
    if CLAMP {
        // sky lanes carry anything, even E < 0
        u = u.max(u0).min(V::wide(&c.u_star_max));
    }
    star(c, mode, p, kk, a, m.star.eval(u))
}

/// Everything about the emitting point but the angles.
#[inline(always)]
pub(crate) fn star<V: Vector>(
    c: &Wides<V>, mode: Mode, p: &Sight<V>, kk: V, [w, ie, ig]: [V; 3], [cp, sp, tt]: [V; 3],
) -> Star4<V> {
    let s = V::wide;
    let Sight { x: nx, l, k: [_, q1, q2, e], h2, along, across } = *p;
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
    let er = e.mul(s(&c.er));
    let wr = er.mul(w);

    // polarisation: e_perp = ce L + sn L x p at the surface, L appears at
    // angle zeta on the camera sky; chi = zeta - eta
    let es = er.mul(s(&c.s));
    let ce = kk.fma(s(&c.lk), es.mul(q2).mul(s(&c.st)));
    let sn = wr.mul(s(&c.s)).mul(cp.mul(q1).fma(s(&c.st), se.mul(kk).mul(s(&c.ct))));
    let lr = q2.fms(s(&c.legs[0][0]), q1.mul(s(&c.legs[0][1])));
    let az = h2.fms(lr, nx.mul(q2.fms(along[0], q1.mul(along[1]))));
    let bz = l.mul(q2.fms(across[0], q1.mul(across[1])));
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
        let f2 = lz.fma(f1, es).mul(ig);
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
        cos_em: wr.mul(rg),
        delay: tt.fma(s(&c.delay1), s(&c.delay0)),
        pa,
        pb,
        pn: pa.fma(pa, pb.mul(pb)).max(V::lit(1e-37)),
        x,
        y,
        z,
        rho: rho2.sqrt(),
        turn: tt.mul(s(&c.phase)),
        k,
    }
}

/// A vector with its known azimuth and colatitude, all lanes equal:
/// `(x, y, atan2(y, x), rho, z, atan2(rho, z))`.
type Anchor<V> = [V; 6];
/// Largest tangent of the angle to the anchor on the short path.
pub(crate) const ANCHOR_TAN: f64 = 0.05;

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
/// Negative where one of the two tangents exceeds `ANCHOR_TAN`.
#[inline(always)]
fn slack<V: Vector>(r: &[V; 4], c: &Wides<V>) -> V {
    let (t, sign) = (V::wide(&c.lit.anchor_tan), V::lit(-0.0));
    r[0].fms(t, r[1].and_not(sign)).min(r[2].fms(t, r[3].and_not(sign)))
}
/// `(n1/d1, n2/d2, 1/n)`; one shared division when the range allows it.
#[inline(always)]
fn quotients<V: Vector>(n1: V, d1: V, n2: V, d2: V, pn: V, c: &Wides<V>) -> [V; 3] {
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
pub(crate) fn any_angles<V: Vector>(p: &Star4<V>, atan: &[f64; ATAN_N], c: &Wides<V>) -> Angles<V> {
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
fn angles<V: Vector>(p: &Star4<V>, anchor: &mut Option<Anchor<V>>, atan: &[f64; ATAN_N], c: &Wides<V>) -> Angles<V> {
    if let Some(a) = *anchor {
        let r = from_anchor(p, a);
        if slack(&r, c).bits() == 0 {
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
/// in `f64`, `t^7/7 < 3e-9 t` in `f32`.
#[inline(always)]
fn atan_short<V: Vector>(t: V, a: V, c: &Wides<V>) -> V {
    let (s, k) = (V::wide, &c.lit.atan);
    let z = t.mul(t);
    let p = if V::S::FRACTION == 52 {
        z.fma(s(&k[3]), s(&k[2])).fma(z, s(&k[1])).fma(z, s(&k[0]))
    } else {
        z.fma(s(&k[1]), s(&k[0]))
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
    [r.pa.sub(r.pb).mul(r.pa.add(r.pb)).mul(ip), r.pa.add(r.pa).mul(r.pb).mul(ip)]
}
/// Body longitude = primed longitude + offset + spin during the extra delay,
/// wrapped to `[-pi, pi]`.
#[inline(always)]
pub(crate) fn longitude<V: Vector>(c: &Wides<V>, r: &Star4<V>, a: &Angles<V>) -> V {
    let lon = a.azimuth.add(r.turn.add(V::wide(&c.lon0)));
    lon.mul(V::wide(&c.lit.inv_tau)).round().fnma(V::wide(&c.lit.tau), lon)
}
/// `dir` and `k_body`: the primed axes turned by `lon0 + turn`.
#[inline(always)]
pub(crate) fn vectors<V: Vector>(c: &Wides<V>, mode: Mode, r: &Star4<V>) -> [[V; 3]; 2] {
    let (sd, cd) = sin_cos_small(r.turn, mode.spin);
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

/// `(sin d, cos d)`: Taylor to rounding for the spans of [`Spin`].
#[inline(always)]
fn sin_cos_small<V: Vector>(d: V, spin: Spin) -> (V, V) {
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

const TAN_PI_8: f64 = 0.414_213_562_373_095_05;

#[derive(Clone, Copy)]
struct AtanFlags<V> {
    big: V,
    swap: V,
    neg_x: V,
    sign: V,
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
    let num = mn.sub(mx.and(big));
    let den = mx.add(mn.and(big));
    (num, den, AtanFlags { big, swap, neg_x: x.and(sgn), sign: y.and(sgn) })
}
#[inline(always)]
fn atan_finish<V: Vector>(t: V, f: AtanFlags<V>, c: &[f64; ATAN_N]) -> V {
    let s = V::lit;
    let z = t.mul(t);
    let mut p = s(c[0]);
    let mut i = 1;
    while i < ATAN_N {
        p = p.fma(z, s(c[i]));
        i += 1;
    }
    let a = t.fma(p, s(FRAC_PI_4).and(f.big));
    let a = s(FRAC_PI_2).sub(a).select(f.swap, a);
    let a = s(PI).sub(a).select(f.neg_x, a);
    a.xor(f.sign)
}

fn atan_coefficients() -> [f64; ATAN_N] {
    // interpolate atan(sqrt z)/sqrt z at Chebyshev points of [0, tan^2(pi/8)]
    // in double-double; DERIVATION.md bounds the error by 2.4e-15
    let top = TAN_PI_8 * TAN_PI_8;
    let n = ATAN_N;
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
