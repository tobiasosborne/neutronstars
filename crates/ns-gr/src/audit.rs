//! Rounding bounds of the pixel kernel, by running the kernel itself.
//! DERIVATION.md, "The certificate".
//!
//! [`Iv`] is a kernel scalar that stands for a number in the format `F`: an
//! interval that holds the exact value, and a bound on the distance of the
//! computed value from it. Every operation applies the standard model
//! `fl(x op y) = (x op y)(1 + d), |d| <= u`. The generic functions of
//! `pixel.rs` and `maps.rs` run on it unchanged, on boxes that cover all pixels.
//!
//! What the boxes cannot see is supplied by lemmas, one per function below.
use crate::bound::{self, N32, N64};
use crate::camera::Camera;
use crate::exact::{self, Ends};
use crate::frame::{Frame, RUN, Spin};
use crate::pixel::*;
use crate::real::{Dd, Real};
use crate::simd::{Op, Portable, Scalar, Vector, Wide};
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::ops::{Add, Div, Mul, Neg, Sub};

/// The arithmetic of the bounds is `f64` itself; every result is widened by
/// more than its own rounding.
const WIDEN: f64 = 4e-16;

#[derive(Clone, Copy, Debug)]
pub(crate) struct Iv<const F: u32> {
    pub lo: f64,
    pub hi: f64,
    /// `|computed - exact| <= err`
    pub err: f64,
    /// 0 a number, 1 a mask that is false, 2 one that is true
    mask: u8,
}
impl<const F: u32> Iv<F> {
    const UNIT: f64 = 1.0 / (1u64 << (F + 1)) as f64;
    /// Below this, products lose relative precision.
    const TINY: f64 = if F == 52 { f64::MIN_POSITIVE } else { f32::MIN_POSITIVE as f64 };
    /// Above this, they are lost.
    const HUGE: f64 = if F == 52 { f64::MAX } else { f32::MAX as f64 };

    pub fn new(lo: f64, hi: f64, err: f64) -> Self {
        assert!(lo <= hi && err >= 0.0 && err.is_finite(), "interval [{lo}, {hi}] with error {err}");
        assert!(lo.abs().max(hi.abs()) + err < Self::HUGE, "[{lo:e}, {hi:e}] leaves the range of the format");
        Iv { lo, hi, err, mask: 0 }
    }
    /// A number that is held exactly.
    pub fn exact(lo: f64, hi: f64) -> Self {
        Iv::new(lo, hi, 0.0)
    }
    /// A constant that was rounded to `f64` and then to `F`.
    fn constant(x: f64) -> Self {
        let e = 0.5 * f64::EPSILON * x.abs();
        Iv::new(x - e, x + e, e + if F == 52 { 0.0 } else { (x - x as f32 as f64).abs() })
    }
    pub fn mag(self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }
    /// The same number, known to lie in `[lo, hi]` as well.
    fn within(self, lo: f64, hi: f64) -> Self {
        Iv::new(self.lo.max(lo).min(hi), self.hi.min(hi).max(lo), self.err)
    }
    fn plus(self, err: f64) -> Self {
        Iv { err: self.err + err, ..self }
    }
    /// Exact result in `[lo, hi]`, error `e` before the final rounding.
    fn round(lo: f64, hi: f64, e: f64) -> Self {
        let w = WIDEN * lo.abs().max(hi.abs());
        let (lo, hi) = (lo - w, hi + w);
        let u = Self::UNIT;
        Iv::new(lo, hi, (e * (1.0 + u) + u * lo.abs().max(hi.abs()) + Self::TINY * u) * (1.0 + WIDEN))
    }
    fn times(self, o: Self) -> ([f64; 2], f64) {
        let p = [self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi];
        let r = [p.iter().fold(f64::MAX, |a, b| a.min(*b)), p.iter().fold(f64::MIN, |a, b| a.max(*b))];
        (r, self.mag() * o.err + o.mag() * self.err + self.err * o.err)
    }
    fn truth(self) -> bool {
        assert!(self.mask > 0, "{self:?} is not a mask");
        self.mask == 2
    }
    fn flag(b: bool) -> Self {
        Iv { lo: 0.0, hi: 0.0, err: 0.0, mask: 1 + b as u8 }
    }
    fn is_sign_bit(self) -> bool {
        self.mask == 0 && self.lo == 0.0 && self.hi == 0.0 && self.lo.is_sign_negative()
    }
}
impl<const F: u32> PartialEq for Iv<F> {
    fn eq(&self, o: &Self) -> bool {
        (self.lo, self.hi, self.err, self.mask) == (o.lo, o.hi, o.err, o.mask)
    }
}
impl<const F: u32> PartialOrd for Iv<F> {
    /// The branch of the middle of the box. The boxes are cut where branches
    /// change; within rounding of a cut both branches are right, and each is
    /// audited up to the cut.
    fn partial_cmp(&self, o: &Self) -> Option<std::cmp::Ordering> {
        self.val().partial_cmp(&o.val())
    }
}
macro_rules! operator {
    ($($t:ident $f:ident $op:expr;)*) => {$(
        impl<const F: u32> $t for Iv<F> {
            type Output = Self;
            fn $f(self, o: Self) -> Self { self.arith(o, $op) }
        }
    )*};
}
operator! { Add add Op::Add; Sub sub Op::Sub; Mul mul Op::Mul; Div div Op::Div; }
impl<const F: u32> Neg for Iv<F> {
    type Output = Self;
    fn neg(self) -> Self {
        Iv { lo: -self.hi, hi: -self.lo, ..self }
    }
}
impl<const F: u32> Scalar for Iv<F> {
    type Mask = u8;
    const HIT: u8 = 1;
    const MISS: u8 = 0;
    const FRACTION: u32 = F;
    const U: f64 = Self::UNIT;
    /// A literal: exact if it is a short binary fraction, otherwise (multiples of
    /// pi, thirds) an `f64` within half a unit of what is meant.
    fn of(x: f64) -> Self {
        let short = x.to_bits() & 0xF_FFFF == 0;
        let e = if short { 0.0 } else { 0.5 * f64::EPSILON * x.abs() };
        Iv::new(x, x, e + if F == 52 { 0.0 } else { (x - x as f32 as f64).abs() })
    }
    fn val(self) -> f64 {
        0.5 * (self.lo + self.hi)
    }
    fn key(self, _: u32) -> i64 {
        panic!("the audit picks the pieces of the maps itself")
    }
    fn from_key(_: i64, _: u32) -> Self {
        panic!("the audit picks the pieces of the maps itself")
    }
    fn next_down(self) -> Self {
        self.plus(2.0 * Self::UNIT * self.mag())
    }
    fn madd(self, a: Self, b: Self) -> Self {
        let ([lo, hi], e) = self.times(a);
        // the sum may cancel: widen the product by its own rounding first
        let w = WIDEN * lo.abs().max(hi.abs());
        Self::round(lo - w + b.lo, hi + w + b.hi, e + b.err)
    }
    fn square(self) -> Self {
        let p = self * self;
        let least = nearest_zero((self.lo, self.hi)).powi(2) * (1.0 - WIDEN);
        Iv { lo: p.lo.max(least), ..p }
    }
    /// Root of an exact value `>= 0`.
    fn root(self) -> Self {
        let (lo, hi) = (self.lo.max(0.0).sqrt(), self.hi.max(0.0).sqrt());
        // |sqrt a - sqrt b| = |a - b|/(sqrt a + sqrt b)
        let e = if self.err == 0.0 { 0.0 } else { (self.err / lo).min(self.err.sqrt()) };
        Self::round(lo, hi, e)
    }
    /// The integer that the program obtains; it is what it is.
    fn round_even(self) -> Self {
        Iv::exact((self.lo - self.err).round_ties_even(), (self.hi + self.err).round_ties_even())
    }
    fn arith(self, o: Self, op: Op) -> Self {
        match op {
            Op::Add => Self::round(self.lo + o.lo, self.hi + o.hi, self.err + o.err),
            Op::Sub => Self::round(self.lo - o.hi, self.hi - o.lo, self.err + o.err),
            Op::Mul => {
                let ([lo, hi], e) = self.times(o);
                Self::round(lo, hi, e)
            }
            Op::Div => {
                let least = if o.lo > 0.0 { o.lo } else { -o.hi };
                assert!(least > o.err, "division of {self:?} by {o:?}");
                let q = [self.lo / o.lo, self.lo / o.hi, self.hi / o.lo, self.hi / o.hi];
                let (lo, hi) = (q.iter().fold(f64::MAX, |a, b| a.min(*b)), q.iter().fold(f64::MIN, |a, b| a.max(*b)));
                let e = (self.err + lo.abs().max(hi.abs()) * o.err) / (least - o.err);
                Self::round(lo, hi, e)
            }
            Op::And if self.mask > 0 => if self.truth() { o } else { Iv::exact(0.0, 0.0) },
            Op::And => if o.truth() { self } else { Iv::exact(0.0, 0.0) },
            Op::AndNot => {
                assert!(o.is_sign_bit(), "only |x| is audited");
                let lo = if self.lo > 0.0 { self.lo } else { (-self.hi).max(0.0) };
                Iv::new(lo, self.mag(), self.err)
            }
            Op::Xor if o.is_sign_bit() => -self,
            Op::Xor => {
                assert!(o.lo == 0.0 && o.hi == 0.0 && o.mask == 0, "xor with {o:?}");
                self
            }
            Op::Min => Iv::new(self.lo.min(o.lo), self.hi.min(o.hi), self.err.max(o.err)),
            Op::Max => Iv::new(self.lo.max(o.lo), self.hi.max(o.hi), self.err.max(o.err)),
        }
    }
    fn mask(b: bool) -> Self {
        Self::flag(b)
    }
    fn negative(self) -> bool {
        self.truth()
    }
    fn bounds(self) -> [f64; 3] {
        [self.lo, self.hi, self.err]
    }
    fn with_bounds([lo, hi, err]: [f64; 3]) -> Self {
        Self::round(lo, hi, err)
    }
}

/// One lane.
type Lane<const F: u32> = Portable<Iv<F>, 1>;
fn lane<const F: u32>(x: Iv<F>) -> Lane<F> {
    Lane::splat(x)
}
fn get<const F: u32>(x: Lane<F>) -> Iv<F> {
    let mut y = [Iv::exact(0.0, 0.0)];
    x.store(&mut y);
    y[0]
}
fn length(e: &[f64]) -> f64 {
    e.iter().map(|x| x * x).sum::<f64>().sqrt()
}
fn constants<const F: u32>(c: &Consts<f64>) -> Consts<Iv<F>> {
    let mut k = c.map(|x| Iv::constant(*x));
    // powers of two
    k.lit.one = Iv::exact(1.0, 1.0);
    k.u_star0 = Iv::exact(c.u_star0, c.u_star0);
    k
}
fn wide<const F: u32>(c: &Consts<Iv<F>>) -> Consts<Wide<Iv<F>>> {
    c.map(|x| Wide([*x; 8]))
}
/// Cosine and sine over an angle interval shorter than a quarter turn.
fn cos_sin(a: f64, b: f64) -> [[f64; 2]; 2] {
    let f = |shift: f64| {
        let g = |x: f64| (x - shift).cos();
        let (mut lo, mut hi) = (g(a).min(g(b)), g(a).max(g(b)));
        // an extremum inside
        let k = ((a - shift) / PI).ceil();
        if k * PI <= b - shift {
            if k.rem_euclid(2.0) == 0.0 { hi = 1.0 } else { lo = -1.0 }
        }
        [(lo - WIDEN).max(-1.0), (hi + WIDEN).min(1.0)]
    };
    [f(0.0), f(FRAC_PI_2)]
}

/// Errors of the angles as functions of the computed position, rad. The same
/// for every frame.
#[derive(Clone, Copy, Debug)]
pub(crate) struct AngleErrors {
    /// one full arc tangent
    pub full: f64,
    /// one step from an anchor
    pub step: f64,
    /// steps in a run
    pub steps: usize,
    /// `(cos 2 chi, sin 2 chi)` as a function of the computed pair
    pub doubling: f64,
}
impl AngleErrors {
    pub fn total(&self) -> f64 {
        self.full + self.step * self.steps as f64
    }
}
/// Error of the polynomials for `atan t / t` on `|t| <= tan(pi/8)`, relative to
/// `t`: interpolation (DERIVATION.md) plus the rounding of the coefficients.
const ATAN_64: f64 = 2.4e-15 + 1.3e-16;
const ATAN_32: f64 = 4e-9;

/// `c`: only the literals are used.
fn angle_errors<const F: u32>(c: &Consts<Wide<Iv<F>>>, lanes: usize) -> AngleErrors {
    let one = Iv::exact(1.0, 1.0);
    let l = lane::<F>;
    // a quotient of two numbers of order one, next to another one; quotients
    // are homogeneous, so scale does not matter
    let approx = if F == 52 { ATAN_64 } else { ATAN_32 };
    let mut full = 0f64;
    let pn = Iv::new(1.0, 1.0, 2.0 * Iv::<F>::UNIT);
    let mut ip = one;
    for big in [false, true] {
        for i in 0..16 {
            // angle to the nearer axis; the branch is taken up to rounding
            let a = |i: usize| (big as usize as f64 + i as f64 / 16.0) * PI / 8.0;
            let [cx, sx] = cos_sin((a(i) - 1e-6).max(0.0), a(i + 1) + 1e-6);
            let (mx, mn) = (Iv::exact(cx[0], cx[1]), Iv::exact(sx[0], sx[1]));
            let (n, d) = atan_quotient(l(mx), l(mn), l(Iv::flag(big)));
            let q = quotients(n, d, n, d, l(pn), c);
            ip = get(q[2]);
            let t = get(q[0]).within(-0.4143, 0.4143);
            for (swap, neg) in [(false, false), (false, true), (true, false), (true, true)] {
                let f = AtanFlags { big: l(Iv::flag(big)), swap: l(Iv::flag(swap)), neg_x: l(Iv::flag(neg)), sign: l(Iv::of(0.0)) };
                full = full.max(get(atan_finish(l(t), f, &ATAN)).err + approx * t.mag());
            }
        }
    }
    // One step: unit vectors at r (anchor) and r + d. Exact cosine and sine of
    // d are known better than from the boxes.
    let limit = if F == 52 { ANCHOR_TAN } else { ANCHOR_TAN32 };
    let top = limit.atan() * (1.0 + 1e-5);
    let omitted = if F == 52 { limit.powi(11) / 11.0 } else { limit.powi(9) / 9.0 };
    let mut step = 0f64;
    for i in 0..32 {
        let (r0, r1) = (PI * (i as f64 / 16.0 - 1.0), PI * ((i + 1) as f64 / 16.0 - 1.0));
        let [ca, sa] = cos_sin(r0, r1).map(|x| l(Iv::exact(x[0], x[1])));
        let [cb, sb] = cos_sin(r0 - top, r1 + top).map(|x| l(Iv::exact(x[0], x[1])));
        let zero = l(Iv::exact(0.0, 0.0));
        let p = Star4 { g: zero, cos_em: zero, delay: zero, pa: zero, pb: zero, pn: zero, x: cb, y: sb, z: cb, rho: sb, late: zero, k: [zero; 3] };
        let angle = l(Iv::exact(r0, r1));
        let anchor = [ca, sa, angle, sa, ca, angle];
        let r = from_anchor(&p, anchor).map(get);
        let near_one = |x: Iv<F>| l(x.within(top.cos(), 1.0));
        let small = |x: Iv<F>| l(x.within(-top.sin(), top.sin()));
        let r = [near_one(r[0]), small(r[1]), near_one(r[2]), small(r[3])];
        let out = short_angles(l(pn), r, &anchor, c);
        ip.err = ip.err.max(get(out.ip).err);
        step = step.max(get(out.azimuth).err).max(get(out.colat).err);
    }
    step += omitted;
    let mut doubling = 0f64;
    for i in 0..32 {
        let [pa, pb] = cos_sin(PI * i as f64 / 16.0, PI * (i + 1) as f64 / 16.0).map(|x| l(Iv::exact(x[0], x[1])));
        let zero = l(Iv::exact(0.0, 0.0));
        let p = Star4 { g: zero, cos_em: zero, delay: zero, pa, pb, pn: l(pn), x: zero, y: zero, z: zero, rho: zero, late: zero, k: [zero; 3] };
        let e = polarisation(&p, l(ip.within(1.0, 1.0))).map(|x| get(x).err);
        doubling = doubling.max(length(&e));
    }
    AngleErrors { full, step, steps: RUN / lanes - 1, doubling }
}

/// Errors of the sight stage for unit camera distance `|n| = 1`, divided by the
/// smallest static energy `gamma (1 - v)`.
#[derive(Clone, Copy, Debug, Default)]
struct SightErrors {
    /// of `(q_1, q_2)`, `E`, `K_in`
    q: f64,
    e: f64,
    k_in: f64,
    /// of `|n|`, relative
    l: f64,
    /// of the polarisation coefficients `az`, `bz` in units of `POL_SCALE`, and
    /// their sizes
    leg: [f64; 2],
    size: [f64; 2],
}
impl SightErrors {
    fn max(self, o: SightErrors) -> SightErrors {
        let m = |a: [f64; 2], b: [f64; 2]| [a[0].max(b[0]), a[1].max(b[1])];
        SightErrors {
            q: self.q.max(o.q),
            e: self.e.max(o.e),
            k_in: self.k_in.max(o.k_in),
            l: self.l.max(o.l),
            leg: m(self.leg, o.leg),
            size: m(self.size, o.size),
        }
    }
    /// `lost`: error of `|n|` that the arithmetic does not see; `m3`: its
    /// coefficients in `K_in, q_1, q_2, E`.
    fn of<const F: u32>(s: &Sight<Lane<F>>, l_lo: f64, e_lo: f64, lost: f64, m3: [f64; 4]) -> SightErrors {
        let k = [0, 1, 2, 3].map(|j| (get(s.k[j]).err + m3[j].abs() * lost) / (l_lo * e_lo));
        let two = |a: [Lane<F>; 2], f: fn(Iv<F>) -> f64, unit: f64| length(&a.map(|x| f(get(x)))) / (unit * POL_SCALE);
        SightErrors {
            q: k[1].hypot(k[2]),
            e: k[3],
            k_in: k[0],
            l: (get(s.l).err + lost) / l_lo,
            leg: [two(s.az, |x| x.err, l_lo * l_lo), two(s.bz, |x| x.err, l_lo)],
            size: [two(s.az, |x| x.mag(), l_lo * l_lo), two(s.bz, |x| x.mag(), l_lo)],
        }
    }
}
/// `v` and `gamma` of the camera.
fn speed(cam: &Camera) -> (f64, f64) {
    (crate::vec3::norm(cam.ev.velocity), cam.ev.gamma)
}
/// Cuts `[a, b]` in `n` equal parts.
fn parts(a: f64, b: f64, n: usize) -> impl Iterator<Item = (f64, f64)> {
    (0..n).map(move |i| (a + (b - a) * i as f64 / n as f64, a + (b - a) * (i + 1) as f64 / n as f64))
}
fn nearest_zero((a, b): (f64, f64)) -> f64 {
    if a > 0.0 { a } else { (-b).max(0.0) }
}

/// Sight stage for unit vectors of any direction, which [`Frame::trace_sights`],
/// [`Frame::trace_points`] and equidistant rows use.
///
/// Relative error of the components, first two cases:
/// - a given vector is divided by its length: 2.5 u for the length, 1 u;
/// - a pinhole position has 3 u (difference, `invf`, product), so `q + 1` has at
///   most 9 u, `k = 1/sqrt(q + 1)` 6.5 u and `x k` 10.5 u.
/// - an equidistant position is a sum of two such numbers below `3 pi`
///   (`x0 + i invf`) with less than `6 pi u`; the rest is audited.
fn sight_errors_anywhere(f: &Frame, e_lo: f64) -> SightErrors {
    type D = Iv<52>;
    const U: f64 = Iv::<52>::UNIT;
    let c = wide(&constants::<52>(&f.c));
    let m3 = [0, 1, 2, 3].map(|j| f.c.form[j][3]);
    // one box per lane
    let mut out = SightErrors::default();
    let mut add = |n: Sights<D>, len: usize| {
        let n = Sights(n.0.map(|a| a.map(|x| x.within(-1.0, 1.0))));
        for i in 0..len {
            out = out.max(SightErrors::of(&n.sight(i, lane(D::exact(0.0, 0.0)), &c), 1.0, e_lo, 0.0, m3));
        }
    };
    let none = D::exact(0.0, 0.0);
    let boxes = |a: f64, b: f64, n: usize, c: f64, d: f64, m: usize| -> Vec<[(f64, f64); 2]> {
        parts(a, b, n).flat_map(|x| parts(c, d, m).map(move |y| [x, y])).collect()
    };
    for some in boxes(0.0, PI, 16, 0.0, TAU, 16).chunks(RUN) {
        let mut n = Sights([[none; RUN]; 3]);
        for (i, [t, p]) in some.iter().enumerate() {
            let ([ct, st], [cp, sp]) = (cos_sin(t.0, t.1), cos_sin(p.0, p.1));
            let side = |a: [f64; 2]| [(a[0] * st[1]).min(a[0] * st[0]), (a[1] * st[1]).max(a[1] * st[0])];
            for (k, a) in [side(cp), side(sp), ct].into_iter().enumerate() {
                n.0[k][i] = D::new(a[0], a[1], 11.0 * U * a[0].abs().max(a[1].abs()));
            }
        }
        add(n, some.len());
    }
    if f.equidistant {
        let near = |[x, y]: &[(f64, f64); 2]| nearest_zero(*x).hypot(nearest_zero(*y)) <= PI * (1.0 + 1e-9);
        let all: Vec<_> = boxes(-PI, PI, 32, -PI, PI, 32).into_iter().filter(near).collect();
        for some in all.chunks(RUN) {
            let (mut x, mut y) = ([none; RUN], [none; RUN]);
            for (i, [a, b]) in some.iter().enumerate() {
                (x[i], y[i]) = (D::new(a.0, a.1, 6.0 * PI * U), D::new(b.0, b.1, 6.0 * PI * U));
            }
            let mut n = Sights([[none; RUN]; 3]);
            project::<Lane<52>>(&x, &y, true, &mut n);
            add(n, some.len());
        }
    }
    out
}

/// Sight stage of a frame, `(star pixels, sky pixels)`: the rows of the image
/// and, in double precision, any other sight line.
fn sight_errors(f: &Frame, single: bool) -> (SightErrors, SightErrors) {
    type D = Iv<52>;
    let (beta, gamma) = speed(&f.cam);
    // gamma (1 - beta) without cancellation
    let e_lo = 1.0 / (gamma * (1.0 + beta)) * (1.0 - 1e-15);
    let cd = constants::<52>(&f.c);
    let cw = wide(&cd);
    let cs = single.then(|| wide(&constants::<23>(&f.c)));
    let (hx, hy, run) = (f.cam.cx, f.cam.cy, RUN as f64);
    let m3 = [0, 1, 2, 3].map(|j| f.c.form[j][3]);
    let invf = f.c.invf;
    let pos = Iv::exact(0.0, run - 1.0);
    let mut out = (SightErrors::default(), SightErrors::default());
    if !single {
        let e = sight_errors_anywhere(f, e_lo);
        out = (e, e);
    }
    for (y0, y1) in parts(-hy, hy, 8) {
        let y = D::exact(y0, y1) * cd.invf;
        // x0: first pixel of a run
        for (x0, x1) in parts(-hx, hx, 8) {
            let l_lo = 1f64.hypot(nearest_zero((x0, x1 + run)) * invf).hypot(nearest_zero((y0, y1)) * invf);
            let x = D::exact(x0, x1) * cd.invf;
            if let Some(cs) = &cs {
                let half = 0.5 * run * invf;
                // remainder of the series of |n|, DERIVATION.md
                let lost = 1.0 / 7.0 * (half / l_lo).powi(7) * l_lo * 1.11;
                let row = Row32::<Iv<23>>::new(&cd, x, y);
                let far = SightErrors::of(&row.sight(0, lane(pos.cast()), cs), l_lo, e_lo, lost, m3);
                // on a star pixel |q| <= E, so the middle of its run is not far
                let mut near = Row32::<Iv<23>>::new(&cd, x, y);
                let long = Row32::<D>::new(&cd, x, y);
                let e_hi = gamma * (1.0 + beta) * (l_lo + (x1 - x0 + 2.0 * run).hypot(y1 - y0) * invf);
                for j in [1, 2] {
                    let size = e_hi + 1.01 * half * (f.c.form[j][0].abs() + m3[j].abs());
                    let size = size.min(long.k[j].mag());
                    // rounded to f32, and once more by the nudge
                    near.k[j] = Iv::with_bounds([-size, size, long.k[j].err]).plus(Iv::<23>::U * size);
                }
                out.0 = out.0.max(SightErrors::of(&near.sight(0, lane(pos.cast()), cs), l_lo, e_lo, lost, m3));
                out.1 = out.1.max(far);
                continue;
            }
            if !f.equidistant {
                let s = Row::new(&cd, x, y).sight(0, lane(pos), &cw);
                let e = SightErrors::of(&s, l_lo, e_lo, 0.0, m3);
                out = (out.0.max(e), out.1.max(e));
            }
        }
    }
    let nudge = if single { NUDGE32 } else { NUDGE } / e_lo;
    out.0.q += nudge;
    out.1.q += nudge;
    out
}

/// Errors of the compiled polynomials at the points where they interpolate,
/// against double-double, times the Lebesgue constant: with the truncation
/// theorem this bounds the error of the polynomials everywhere.
struct NodeErrors {
    /// per piece: rad, and `r_g/c` for the delay
    star: Vec<(f64, f64)>,
    sky: Vec<f64>,
}
fn node_errors<S: Scalar, const N: usize>(f: &Frame, m: &Maps<S, N>, fit: &crate::maps::Fitter<N>) -> NodeErrors {
    let of = Dd::new;
    let one = of(1.0);
    let ends = Ends::new(f.star.rg, f.star.radius, f.cam.ev.r);
    let kappa = Ends::rtq(ends.vc) / Ends::rtq(ends.vr);
    let lebesgue = fit.lebesgue();
    let poly = |c: &[f64; N], t: f64| c.iter().rev().fold(of(0.0), |p, a| p * of(t) + of(*a));
    let arg = |mid: f64, inv: f64, t: f64| of(mid) + of(t) / of(inv);
    let star = (0..m.star.len())
        .map(|i| {
            let ((a, _), (mid, inv, c)) = (m.star.interval(i), m.star.piece(i));
            let sa_max = (1.0 - (a - f.u0).max(0.0).powi(2)).sqrt();
            let mut e = (0f64, 0f64, 0f64);
            for t in fit.nodes {
                let w = arg(mid, inv, t) - of(f.u0);
                let w = if w.hi > 1.0 { one } else { w };
                let sa = ((one - w) * (one + w)).sqrt();
                let (s, co) = exact::psi(&ends, sa, w).sin_cos();
                let ratio = if sa.hi > 1e-12 { s / sa } else { ends.dv / Ends::rtq(ends.vr) };
                e.0 = e.0.max((poly(&c[0], t) - co).hi.abs());
                e.1 = e.1.max((poly(&c[1], t) - ratio).hi.abs());
                e.2 = e.2.max((poly(&c[2], t) - exact::late_rg(&ends, sa, w)).hi.abs());
            }
            (lebesgue * e.0.hypot(e.1 * sa_max), lebesgue * e.2)
        })
        .collect();
    let sky = (0..m.sky.len())
        .map(|i| {
            let ((a, b), (mid, inv, c)) = (m.sky.interval(i), m.sky.piece(i));
            let y0 = f.c.y_sky0;
            let (ya, yb) = (a + y0, (b + y0).min(2.0));
            let s_max = if ya < 1.0 && yb > 1.0 { 1.0 } else { (ya * (2.0 - ya)).max(yb * (2.0 - yb)).sqrt() };
            let mut e = (0f64, 0f64);
            for t in fit.nodes {
                let y = arg(mid, inv, t) + of(y0);
                let y = if y.hi > 2.0 { of(2.0) } else { y };
                let sx = (y * (of(2.0) - y)).sqrt();
                let (cc, ss) = if sx.hi < 1e-12 && y.hi > 1.0 {
                    (one, ends.vc / Ends::rtq(ends.vc))
                } else {
                    let (s, c) = exact::sweep(ends.vc, sx, one - y).sin_cos();
                    (c, s / sx)
                };
                e.0 = e.0.max((poly(&c[0], t) - cc).hi.abs());
                e.1 = e.1.max((poly(&c[1], t) - ss * kappa).hi.abs() / kappa.hi);
            }
            lebesgue * e.0.hypot(e.1 * s_max)
        })
        .collect();
    NodeErrors { star, sky }
}

/// What [`Frame::trace_run`] guarantees. For every pixel there is a sight line
/// within `shift_star` (`shift_sky`) of the nominal one, in rad on the camera
/// sky, for which every output is the exact one up to the errors below. All
/// numbers are proven upper bounds for this frame, over all its pixels.
#[derive(Clone, Copy, Debug, Default)]
pub struct Certificate {
    pub shift_star: f64,
    pub shift_sky: f64,
    /// `dir` and `k_body`, rad, star and sky
    pub direction: f64,
    /// `colat`, and `lon` times `sin(colat)`, rad
    pub angles: f64,
    pub cos_em: f64,
    pub g_rel: f64,
    /// s
    pub delay: f64,
    /// The error of `(cos 2 chi, sin 2 chi)` is at most this over
    /// `sqrt(1 - cos_em^2) sqrt(1 - n_right^2)`: `chi` has no meaning for light
    /// that leaves along the normal, or for a sight line along image right.
    pub pol: f64,
    /// the part of `direction` that comes from the theorem on interpolation
    pub truncation: f64,
    /// the part that comes from the coefficients
    pub coefficients: f64,
}

fn certify<S: Scalar, const F: u32, const N: usize>(
    f: &Frame, m: &Maps<S, N>, fit: &crate::maps::Fitter<N>, single: bool, truncation: f64, lanes: usize,
) -> Certificate {
    let (star_in, sky_in) = sight_errors(f, single);
    let nodes = node_errors(f, m, fit);
    let c = wide(&constants::<F>(&f.c));
    let angle = angle_errors::<F>(&c, lanes);
    let (beta, gamma) = speed(&f.cam);
    let u = Iv::<F>::U;
    let l = lane::<F>;
    let one = Iv::<F>::exact(1.0, 1.0);
    let kappa = f.kappa;
    // relative change of E with the static direction: gamma beta/(gamma (1 - beta))
    let drift = beta * (1.0 + beta) * gamma * gamma;
    let mode = Mode { spin: m.spin, vectors: true, near: f.near };
    // series in the spin, see `Spin::of`
    let series = if m.spin == Spin::Fast { 2e-17 } else { u };
    let spin = f.c.s.abs();
    let tilt = (1.0 + spin + spin * spin) / (1.0 - spin);
    let mut out = Certificate { truncation, ..Certificate::default() };

    let map = m.star.cast::<Iv<F>>();
    let mut shift = 0f64;
    for i in 0..map.len() {
        let (a, b) = m.star.interval(i);
        let (w0, w1) = ((a - f.u0).max(0.0), (b - f.u0).min(1.0));
        let map_error = truncation + nodes.star[i].0;
        let late_error = truncation / f.x_r + nodes.star[i].1;
        out.coefficients = out.coefficients.max(nodes.star[i].0);
        // boxes in sin(alpha), geometric toward the centre. Closer than the
        // last one all errors are at most those of the last one: the only
        // error that grows is that of sin(psi)/sin(alpha), and it meets q
        let s_top = (1.0 - w0 * w0).sqrt();
        let mut boxes = vec![];
        if w1 < 0.999 {
            boxes.push((w0, w1, (1.0 - w1 * w1).sqrt(), s_top));
        } else {
            let mut s1 = s_top;
            while s1 > 1e-9 {
                let s0 = 0.8 * s1;
                boxes.push(((1.0 - s1 * s1).sqrt(), (1.0 - s0 * s0).sqrt(), s0, s1));
                s1 = s0;
            }
        }
        for (w0, w1, s0, s1) in boxes {
            for (p0, p1) in parts(0.0, TAU, 16) {
                let [cp, sp] = cos_sin(p0, p1).map(|x| Iv::<F>::exact(x[0], x[1]));
                let times = |x: Iv<F>| Iv::<F>::exact((x.lo * s0).min(x.lo * s1), (x.hi * s0).max(x.hi * s1));
                let (q1, q2) = (times(cp), times(sp));
                let kin = |w: f64| (kappa * kappa * w * w + f.delta2).sqrt();
                let e = star_in.q + star_in.e;
                // K_in against the one that belongs to q/E
                let slip = star_in.k_in + star_in.e + kappa * kappa * s1 / kin(w0) * e;
                let cos_lo = kin(w0);
                let k_in = Iv::exact(kin(w0), kin(w1).min(1.0 + 1e-15)).plus(if f.near { slip } else { 0.0 });
                let leg = |k: usize, d: f64| {
                    let size = star_in.size[k];
                    l(Iv::new(-size, size, star_in.leg[k] + 2.0 * d * size))
                };
                let sight = |q1, q2, d| Sight {
                    l: l(Iv::new(1.0, 1.0, star_in.l)),
                    k: [l(k_in), l(q1), l(q2), l(one)],
                    az: [leg(0, d); 2],
                    bz: [leg(1, d); 2],
                };
                let (num, kk) = classify(&sight(q1, q2, 0.0), &c, f.near);
                let (nu, kk_err) = (get(num).err, get(kk).err);
                let (w2, s2) = (Iv::<F>::exact(w0 * w0, w1 * w1), [s0 * s0, s1 * s1]);
                // near the limb the displaced sight line is the one with this
                // cos(alpha) and the azimuth of this q, elsewhere the one with
                // this q/E. `turn`: its angle to the true one. sin(xi) = kappa |q|/E,
                // so a radial step d takes kappa d/cos(xi), one across kappa d
                let (turn, num, eta) = if w0 >= 0.5 {
                    (e / (cos_lo / kappa - 2.0 * e), w2.plus(nu), 0.0)
                } else if f.near {
                    // cos(alpha) comes from K_in/E = cos(xi) alone; the products
                    // that turn one into the other add below 3.1 u cos(xi)
                    let cos_hi = kin(w1).min(1.0);
                    let dk = star_in.k_in + (star_in.e + 3.1 * u) * cos_hi;
                    let square = dk * (2.0 * cos_hi + dk) / (kappa * kappa);
                    let radial = square / (2.0 * s0 - square);
                    ((dk / (kappa * s0 - dk)).hypot(kappa * e), w2, (radial + e) / s0)
                } else {
                    let radial = nu / (2.0 * s0 - nu);
                    let d = radial + e;
                    (d / (cos_lo / kappa - 2.0 * d), w2, radial / s0)
                };
                assert!(turn >= 0.0 && turn.is_finite(), "no bound for sight lines at cos(alpha) = {w0}: {star_in:?}");
                shift = shift.max(turn);
                let camera = turn * gamma * (1.0 + beta);
                let kk = Iv::new(s2[0], s2[1], kk_err + 2.0 * eta * s2[1] * (1.0 + eta));
                let p = sight(q1.plus(eta * q1.mag()), q2.plus(eta * q2.mag()), camera);
                let mut a = emission(&p, l(num), &c);
                a[0] = l(get(a[0]).within(w0, w1));
                a[1] = l(get(a[1]).within(1.0, 1.0));
                let arg = get(a[0].fma(a[1], V::<F>::wide(&c.u_star0)));
                // the clamp of mixed vectors moves the last argument by an ulp
                let arg = arg.within(w0 + f.u0, w1 + f.u0).plus(2.0 * u);
                let [y0, y1, y2] = map.horner(i as i64 + 1, l(arg)).map(get);
                let assemble = |e: f64| {
                    let y = [y0.within(-1.0, 1.0).plus(e), y1.plus(e / s0), y2.plus(late_error)];
                    let mut r = star(&c, mode, &p, l(kk), a, y.map(l));
                    let unit = |x: Lane<F>| l(get(x).within(-1.0, 1.0));
                    (r.x, r.y, r.z) = (unit(r.x), unit(r.y), unit(r.z));
                    r
                };
                // The position is an isometric image of (cos psi, sin(alpha)
                // (sin psi/sin alpha)), and k' is linear in it: with
                // E_em >= E_R (1 - s) its norm is at most `tilt`. So the error
                // of the map passes through once, not once per component.
                let r = assemble(0.0);
                let e3 = |v: [Lane<F>; 3]| length(&v.map(|x| get(x).err)) + series;
                let [dir, k] = vectors(&c, mode, &r);
                out.direction = out.direction.max(e3(dir) + map_error).max(e3(k) + tilt * map_error);
                let place = e3([r.x, r.y, r.z]) + map_error;
                // a displacement p at distance rho from the spin axis turns the
                // longitude by at most asin(p/rho), or pi if p > rho
                let place = PI * place;
                // rho = hypot(x, y)(1 + 2 u)
                let azimuth = l(Iv::exact(-PI, PI));
                let lon = get(longitude(&c, &r, &Angles { colat: azimuth, azimuth, ip: azimuth })).err;
                out.angles = out.angles.max(place + 2.0 * u + angle.total() + lon);
                let r = assemble(map_error);
                out.cos_em = out.cos_em.max(get(r.cos_em).err + series);
                out.delay = out.delay.max(get(r.delay).err);
                let g = get(r.g);
                out.g_rel = out.g_rel.max(g.err / g.lo + star_in.e + drift * turn + series);
                // |(az, bz)| = |q| sqrt(1 - n_right^2), |(ce, sn)| = |q| G sin(alpha_em)
                let chi = length(&[r.pa, r.pb].map(|x| get(x).err)) * get(a[2]).hi / (POL_SCALE * s0 * s0);
                out.pol = out.pol.max(2.0 * chi + angle.doubling);
            }
        }
    }
    out.shift_star = shift * gamma * (1.0 + beta);

    let map = m.sky.cast::<Iv<F>>();
    let mut shift = 0f64;
    // change of xi when 1 - cos(xi) changes by dy, xi in a box with sin >= s0:
    // dy >= h (s0 - h), and dy >= 1 - cos h as long as xi <= pi/2; used for
    // Y < 1.6, where s0 < 0.8 means xi < pi/2
    let turn_of = |dy: f64, s0: f64| {
        assert!(dy < 0.08, "no bound for sky sight lines: 1 - cos(xi) is uncertain by {dy}");
        let z = dy / (s0 * s0);
        if z <= 0.125 { dy / s0 * (1.0 + 1.4 * z) } else { 1.12 * (2.0 * dy).sqrt() }
    };
    // from here on the sight line is found from q, not from Y
    const BACK: f64 = 1.6;
    for i in 0..map.len() {
        let (a, b) = m.sky.interval(i);
        let y0 = f.c.y_sky0;
        let map_error = truncation + nodes.sky[i];
        out.coefficients = out.coefficients.max(nodes.sky[i]);
        let (first, last) = (a + y0, (b + y0).min(2.0));
        let mut cuts = vec![first];
        cuts.extend([1.0, BACK].into_iter().filter(|y| *y > first && *y < last));
        if last > 2.0 - 1e-12 {
            // geometric toward the antipode
            let mut z = 2.0 - cuts[cuts.len() - 1];
            while z > 1e-13 {
                z *= 0.64;
                cuts.push(2.0 - z);
            }
            // closer than this the errors are at most those of the last box:
            // only that of sin(Phi)/sin(xi) grows, and it meets q
        } else {
            cuts.push(last);
        }
        for z in cuts.windows(2) {
            let (ya, yb) = (z[0], z[1]);
            if ya >= yb {
                continue;
            }
            let sin = |y: f64| (y * (2.0 - y)).max(0.0).sqrt();
            let (s0, s1) = (sin(ya).min(sin(yb)), if ya < 1.0 && yb > 1.0 { 1.0 } else { sin(ya).max(sin(yb)) });
            let (inward, cos) = (yb <= 1.0, (1.0 - ya).abs().max((1.0 - yb).abs()));
            for (p0, p1) in parts(0.0, TAU, 8) {
                let [cp, sp] = cos_sin(p0, p1).map(|x| Iv::<F>::exact(x[0], x[1]));
                let times = |x: Iv<F>| Iv::<F>::exact((x.lo * s0).min(x.lo * s1) / kappa, (x.hi * s0).max(x.hi * s1) / kappa);
                let (q1, q2) = (times(cp), times(sp));
                let q = s1 / kappa;
                let exact = Sight { l: l(one), k: [l(Iv::exact(1.0 - yb, 1.0 - ya)), l(q1), l(q2), l(one)], az: [l(one); 2], bz: [l(one); 2] };
                let mut rough = exact;
                for (k, e) in rough.k.iter_mut().zip([sky_in.k_in, sky_in.q, sky_in.q, sky_in.e]) {
                    *k = l(get(*k).plus(e));
                }
                // the ways to compute Y: all lanes on one side, or mixed
                for mixed in [false, true] {
                    let argument = |p: &Sight<Lane<F>>| {
                        let kk = Iv::new((s0 / kappa).powi(2), q * q, get(classify(p, &c, false).1).err);
                        sky_argument(p, l(kk), &c, inward || mixed, inward && !mixed).map(get)
                    };
                    let dy = argument(&rough)[1].err;
                    let [ie, arg] = argument(&exact);
                    let slip = sky_in.q + sky_in.e * q;
                    let (d, eta, du) = if inward {
                        // Y = kappa^2 q^2/(E (E + K_in)): it differs from the one
                        // of a sight line with this q only through K_in
                        let c0 = 1.0 - yb;
                        let k_slip = |c: f64| c * (sky_in.k_in + sky_in.e) + kappa * s1 * slip;
                        (turn_of(dy, s0), q * (k_slip(1.0 - ya) / (1.0 + c0).powi(2) + 5.0 * u), 0.0)
                    } else if ya < BACK {
                        // Y = 1 - K_in/E; across the plane of the ray q decides
                        let d = turn_of(dy, s0);
                        (d.hypot(kappa * slip), slip + cos * d / kappa, 0.0)
                    } else {
                        let d = kappa * slip / (BACK - 1.0);
                        (d, 0.0, dy + s1 * d)
                    };
                    shift = shift.max(d);
                    let mut p = exact;
                    p.k[1] = l(q1.plus(eta));
                    p.k[2] = l(q2.plus(eta));
                    let arg = Iv { err: du + 3.0 * u * arg.mag(), ..arg };
                    let arg = arg.within((ya - y0).max(a), (yb - y0).min(b));
                    let [cc, ss] = map.horner(i as i64 + 1, l(arg)).map(get);
                    let ie = l(ie.within(1.0, 1.0));
                    let (dir, g) = sky(&c, &p, ie, l(cc.within(-1.0, 1.0).plus(map_error)), l(ss.plus(map_error * kappa / s0)));
                    out.direction = out.direction.max(length(&dir.map(|x| get(x).err)));
                    let g = get(g);
                    out.g_rel = out.g_rel.max(g.err / g.lo + sky_in.e + sky_in.l + drift * d);
                }
            }
        }
    }
    out.shift_sky = shift * gamma * (1.0 + beta);
    out
}
type V<const F: u32> = Lane<F>;

impl Frame {
    /// Proven error bounds of [`Frame::trace_run`], [`Frame::trace_points`] and
    /// [`Frame::trace_sights`] for this frame and all its pixels. Takes a
    /// fraction of a second: it repeats the setup in double-double.
    pub fn certificate(&self) -> Certificate {
        certify::<f64, 52, N64>(self, self.maps(), &crate::frame::FITTER64, false, bound::TRUNCATION_64, 8)
    }
    /// The same for [`Frame::trace_run32`].
    pub fn certificate32(&self) -> Certificate {
        if self.narrow && !self.equidistant {
            return certify::<f32, 23, N32>(self, self.maps_f32(), &crate::frame::FITTER32, true, bound::TRUNCATION_32, 32);
        }
        // computed in f64 and rounded
        let (c, u) = (self.certificate(), f32::EPSILON as f64 / 2.0);
        let ends = self.ends;
        let longest = (exact::radial_time_rg(&ends) + exact::late_rg(&ends, 1.0, 0.0)) * self.c.delay1;
        Certificate {
            direction: c.direction + u,
            angles: c.angles + u * PI,
            cos_em: c.cos_em + u,
            g_rel: c.g_rel + u,
            delay: c.delay + u * longest,
            pol: c.pol + u,
            ..c
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::orbit::Orbit;
    use crate::star::Star;

    struct Rng(u64);
    impl Rng {
        fn u(&mut self) -> f64 {
            self.0 = self.0.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
            (self.0 >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    /// Random programs of the audited operations in `f32`, next to the same
    /// program in `f64` on the exact inputs.
    #[test]
    fn the_audit_scalar_encloses_what_f32_computes() {
        type I = Iv<23>;
        let mut rng = Rng(3);
        let (mut n, mut used) = (0, 0f64);
        for _ in 0..20_000 {
            // (exact, computed, bound)
            let mut v: Vec<(f64, f32, I)> = (0..4)
                .map(|_| {
                    let (x, w) = (4.0 * rng.u() - 2.0, 0.3 * rng.u());
                    let e = 1e-6 * rng.u();
                    let y = (x + e * (1.99 * rng.u() - 1.0)) as f32;
                    (x, y, I::new(x - w * rng.u(), x + w * rng.u(), e.max((y as f64 - x).abs())))
                })
                .collect();
            for _ in 0..8 {
                let mut pick = || v[(rng.u() * v.len() as f64) as usize];
                let (a, b, c) = (pick(), pick(), pick());
                let far = b.2.lo > 0.1 || b.2.hi < -0.1;
                let new = match (rng.u() * 9.0) as usize {
                    0 => (a.0 + b.0, a.1 + b.1, a.2 + b.2),
                    1 => (a.0 - b.0, a.1 - b.1, a.2 - b.2),
                    2 => (a.0 * b.0, a.1 * b.1, a.2 * b.2),
                    3 if far => (a.0 / b.0, a.1 / b.1, a.2 / b.2),
                    4 => (a.0 * b.0 + c.0, a.1.mul_add(b.1, c.1), a.2.madd(b.2, c.2)),
                    5 if a.2.lo > 0.01 => (a.0.sqrt(), a.1.sqrt(), a.2.root()),
                    6 => (a.0.abs(), a.1.abs(), a.2.arith(I::of(-0.0), Op::AndNot)),
                    7 => (a.0.max(b.0), a.1.max(b.1), a.2.arith(b.2, Op::Max)),
                    8 => (a.0.min(b.0), a.1.min(b.1), a.2.arith(b.2, Op::Min)),
                    _ => (-a.0, -a.1, -a.2),
                };
                if new.0.abs() > 1e6 {
                    continue;
                }
                let (e, i) = ((new.1 as f64 - new.0).abs(), new.2);
                // the comparison program rounds as well
                let own = 1e-15 * (1.0 + new.0.abs());
                assert!(i.lo - own <= new.0 && new.0 <= i.hi + own, "{} not in {i:?}", new.0);
                assert!(e <= i.err + own, "error {e:e} above {i:?}");
                used = used.max(e / i.err);
                n += 1;
                v.push(new);
            }
        }
        println!("{n} operations, largest error {used:.3} of its bound");
        assert!(used > 0.8, "the bounds are loose");
    }

    /// `|(az, bz)| = |q| |n|^2 sqrt(1 - n_right^2)` and `|(ce, sn)| = |q| G sin(alpha_em)`,
    /// the two norms on which the bound of the polarisation rests.
    #[test]
    fn norms_of_the_polarisation_factors() {
        let star_ = Star::new(1.3271244e26 * 1.4, 1.1e6).with_spin([1.0, 0.1, 0.4], [0.0, 0.0, 1.0], 9000.0);
        let orbit = Orbit::new(&star_, 0.5, 3e6, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let cam = Camera::new(&star_, &orbit, 5e-5, crate::camera::Pointing::TrackStar { roll: 0.4 }, crate::camera::Projection::Pinhole { f_px: 700.0 }, 1920, 1080);
        let f = Frame::new(&star_, &cam);
        type L = Portable<f64, 1>;
        let one = |x: L| {
            let mut y = [0.0];
            x.store(&mut y);
            y[0]
        };
        let (m, mut rng, mut worst, mut n) = (f.maps(), Rng(5), 0f64, 0);
        while n < 500 {
            let (x, y) = (1.2 * rng.u() - 0.6, 1.2 * rng.u() - 0.6);
            let p = Source::<L>::sight(&Row::new(&f.c, x, y), 0, L::splat(0.0), &m.c);
            let (num, kk) = classify(&p, &m.c, false);
            if one(num) <= 0.0 || one(p.k[0]) < 0.0 {
                continue;
            }
            n += 1;
            let a = emission(&p, num, &m.c);
            let u = a[0].fma(a[1], L::splat(f.u0));
            let r = star(&m.c, Mode { spin: m.spin, vectors: true, near: false }, &p, kk, a, m.star.eval(u));
            let l2 = x * x + y * y + 1.0;
            let h = (1.0 - x * x / l2).sqrt();
            let want = POL_SCALE * one(kk) * l2 * h / one(a[2]) * (1.0 - one(r.cos_em).powi(2)).sqrt();
            worst = worst.max((one(r.pa).hypot(one(r.pb)) / want - 1.0).abs());
        }
        println!("norm of the polarisation pair against the lemma: {n} pixels, max rel error {worst:.1e}, tol 1e-11");
        assert!(worst < 1e-11);
    }
}
