//! The truncation theorem of the certified maps, and its machine check.
//!
//! DERIVATION.md, theorems 4 and 8. Everything geometric is built from
//!   `A(eta; x) = int_0^eta V'(x sin c / sin eta) dc`,
//! `V` the inverse of `v sqrt(1-v)`. All Taylor coefficients of `V'` are
//! positive, so on the straight path `c = t eta`, `eta = a + i b`,
//!   `|A - eta| <= |eta| int_0^1 g(x r(t)) dt`, `g = V' - 1`,
//!   `r(t)^2 = (sin^2 ta + sinh^2 tb)/|sin eta|^2`.
//! A degree-n Chebyshev interpolant of `f` on a piece errs by at most
//! `4 M r^-n / (r - 1)` when `|f| <= M` on the ellipse of parameter `r`.
//!
//! Pieces are cut in a variable `u` that is at most the distance to the
//! nearest singularity, `2^m` equal pieces per octave. A piece with centre at
//! distance `d` then has half length at most `d/(2^(m+1) + 1)` whatever the
//! frame. That leaves few parameters, the bounds are monotone in most of them,
//! and [`star_sup`] and [`sky_sup`] sweep the rest with boxes: every camera
//! radius from the surface to infinity at once. [`ROWS`] is the result; the
//! tests `proof_*` repeat the proof, others hold the bounds against exact complex
//! values of the maps and look for gaps between the boxes.
use std::f64::consts::{FRAC_PI_2, PI};

/// `3 sqrt(3)/2` is the critical impact parameter in r_g; this is its inverse.
pub const X_CRIT: f64 = 0.384_900_179_459_750_5;

/// `V(x)`: the smaller solution of `v sqrt(1 - v) = x`, 0 <= x < X_CRIT:
/// `v = 1/3 + (2/3) cos((t + 4 pi)/3)`, `sin(t/2) = x / X_CRIT`.
pub fn small_v(x: f64) -> f64 {
    assert!((0.0..X_CRIT).contains(&x), "x = {x} outside [0, {X_CRIT})");
    let t = 2.0 * (x / X_CRIT).asin();
    1.0 / 3.0 + 2.0 / 3.0 * ((t + 4.0 * PI) / 3.0).cos()
}

/// Upper bounds of `g = V' - 1`, `g2 = (V' - 1 - x)/x^2` and `V''`, all
/// increasing in x because all Taylor coefficients of `V'` are positive:
/// `V' = sqrt(1-v)/(1 - 3v/2)`, `V'' = (2 - 3v/2)/(2 (1 - 3v/2)^3)`.
fn excess(x: f64) -> [f64; 3] {
    if x < 1e-3 {
        // coefficients binom((3m-1)/2, m): 1, 1, 15/8, 4, 1155/128; the tail
        // for x < 1e-3 is below 25 x^5, included in the last coefficients
        let g2 = 1.875 + x * (4.0 + x * 9.1);
        return [x + x * x * g2, g2, 1.0 + x * (3.75 + x * (12.0 + x * 37.0))];
    }
    let v = small_v(x);
    let e = 1.0 - 1.5 * v;
    let g = ((1.0 - v).sqrt() / e - 1.0) * (1.0 + 1e-9);
    [g, (g - x) / (x * x) + 1e-8, (2.0 - 1.5 * v) / (2.0 * e * e * e) * (1.0 + 1e-9)]
}

/// Covers the rounding of the bound evaluation itself.
const SLOP: f64 = 1.0 + 1e-9;
/// Number of arcs of the half ellipse to start with.
const ARCS: usize = 16;

/// What is known about `eta` on one cell of the ellipse boundary.
struct Cell {
    /// bounds of `|cos eta|`, `|sin eta|^2` (up) and `Re cos eta`
    cos_hi: f64,
    sin2_hi: f64,
    re_lo: f64,
    re_hi: f64,
    /// `x <= x_hi` and `x^2/|sin eta|^2 <= k2`
    x_hi: f64,
    k2: f64,
    /// `|Im sin eta| <= skew |sin eta|`
    skew: f64,
}
/// `eta = a + i b`: bounds of `|Im A(eta; x)|` and of the path integral
/// `|eta| int g2(x r(t)) dt`.
struct Path {
    im: f64,
    d2: f64,
}
/// `|Im z|` from `|cos z|^2 + |sin z|^2 = cosh(2 Im z)`.
fn imaginary(cosh2: f64) -> f64 {
    let c = cosh2.max(1.0) * SLOP;
    0.5 * (c + (c * c - 1.0).sqrt()).ln()
}
/// Bound of `|Im sqrt(z)|/|sqrt(z)| = |sin(arg(z)/2)|` on a disc.
fn skew(re: f64, im: f64, rad: f64) -> f64 {
    let n = re.hypot(im);
    let arg = im.abs().atan2(re) + (rad / n).min(1.0).asin();
    (0.5 * arg.min(PI)).sin() * SLOP
}
impl Cell {
    /// `None` when the path may reach the critical ray.
    ///
    /// `A = int_0^1 eta V'(z) dt`, `z = x sin(t eta)/sin(eta)`. Positive
    /// coefficients give `|V'(z) - 1| <= g(|z|)` and `|Im V'(z)| <= |Im z|
    /// V''(|z|)`, so `|Im A| <= |b| + int |b| g + a |Im z| V''` and also
    /// `<= |b| + |eta| int g`. With `|Re sin eta|, |Im sin eta|/skew <= |sin eta|`,
    /// `|Im z| <= x/|sin eta| (|cos ta| sinh tb + skew |sin ta| cosh tb)`.
    fn path(&self) -> Option<Path> {
        let b = imaginary(self.cos_hi * self.cos_hi + self.sin2_hi);
        // cos a = Re(cos eta)/cosh b, 1 <= cosh b <= ch
        let ch = b.cosh();
        let a_hi = if self.re_lo >= 0.0 { (self.re_lo / ch).min(1.0).acos() } else { self.re_lo.max(-1.0).acos() } * SLOP;
        let a_lo = if self.re_hi >= 0.0 { self.re_hi.min(1.0).acos() } else { (self.re_hi / ch).max(-1.0).acos() } / SLOP;
        let mut sum = [0.0; 3];
        const T: usize = 16;
        for i in 0..T {
            let (t0, t1) = (i as f64 / T as f64, (i + 1) as f64 / T as f64);
            self.piece(t0, t1, [a_lo, a_hi, b], 0, &mut sum)?;
        }
        let abs = a_hi.hypot(b);
        let im = (b * sum[0] + a_hi * sum[2]).min(abs * sum[0]);
        Some(Path { im: (b + im) * SLOP, d2: abs * sum[1] * SLOP })
    }
    /// Upper Riemann sums of `g, g2, |Im z| V''` over `[t0, t1]`, halved where
    /// `g` is large.
    fn piece(&self, t0: f64, t1: f64, e: [f64; 3], depth: u32, sum: &mut [f64; 3]) -> Option<()> {
        let [a_lo, a_hi, b] = e;
        let (p, q) = (t0 * a_lo, t1 * a_hi);
        let s = if p <= FRAC_PI_2 && q >= FRAC_PI_2 { 1.0 } else { p.sin().max(q.sin()) };
        let c = p.cos().abs().max(q.cos().abs());
        let sh = (t1 * b).sinh();
        let mut y = (self.k2 * (s * s + sh * sh)).sqrt();
        if self.re_lo >= 0.0 {
            y = y.min(self.x_hi); // |sin(t eta)| grows with t while a <= pi/2
        }
        let y = y * SLOP;
        if !(y < X_CRIT * (1.0 - 1e-9)) {
            return None;
        }
        let [g, g2, v2] = excess(y);
        if g > 1.0 && depth < 4 {
            let t = 0.5 * (t0 + t1);
            self.piece(t0, t, e, depth + 1, sum)?;
            return self.piece(t, t1, e, depth + 1, sum);
        }
        let im = (self.k2.sqrt() * (c * sh + self.skew * s * (1.0 + sh * sh).sqrt())).min(y);
        for (a, x) in sum.iter_mut().zip([g, g2, im * v2]) {
            *a += x * (t1 - t0);
        }
        Some(())
    }
}

/// Truncation bound of an interpolant.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Truncation {
    /// rad: error of the unit vector `(cos, sin_0 (sin/sin_0))`
    pub direction: f64,
    /// error of the light-time delay in units of `b_max/c`
    pub delay: f64,
}
impl Truncation {
    fn max(self, o: Truncation) -> Truncation {
        Truncation { direction: self.direction.max(o.direction), delay: self.delay.max(o.delay) }
    }
}
const ZERO: Truncation = Truncation { direction: 0.0, delay: 0.0 };
/// Bound of all maps with parameters in `boxes`: `[c1, c2]` for the star,
/// `[sigma^2 .., P ..]` for the sky.
#[derive(Clone, Debug)]
pub struct Proof<const D: usize> {
    pub bound: Truncation,
    pub boxes: Vec<[f64; D]>,
}
impl<const D: usize> Proof<D> {
    const NONE: Self = Proof { bound: ZERO, boxes: Vec::new() };
    fn add(&mut self, t: Truncation, q: [f64; D]) {
        self.bound = self.bound.max(t);
        self.boxes.push(q);
    }
}

/// Theorem 4, for `r >= 1.2`, `n <= 10` and arguments up to `|t| = 1 + 4e-6`: the
/// midpoint of a piece is rounded to the format of the map, by at most `2^-24`
/// of its distance `<= 65` half lengths. There `T_k(t) <= cosh(2.83e-3 k)`, and
/// summing `2 r^-k (1 + T_k)` over `k >= n` costs a factor below 1.0006.
fn chebyshev(m: f64, r: f64, n: usize) -> f64 {
    assert!(r >= 1.2 && n <= 10, "ellipse {r}, degree {n}");
    4.0 * m * 1.0006 * SLOP * r.powi(-(n as i32)) / (r - 1.0)
}
/// Ellipse parameter whose major axis is `s` times the distance of the foci.
fn parameter(s: f64) -> f64 {
    s + (s * s - 1.0).max(0.0).sqrt()
}
/// Chooses ellipses inside the largest allowed one and remembers what worked.
struct Search {
    n: usize,
    target: f64,
    last: std::cell::Cell<usize>,
}
impl Search {
    fn new(n: usize, target: f64) -> Search {
        Search { n, target, last: std::cell::Cell::new(6) }
    }
    /// A bound not above the target from one of at most `tries` ellipses.
    /// `m(r, limit)` returns the maxima of the direction and the delay on the
    /// ellipse, or `None` when one exceeds `limit`.
    fn best(&self, tries: usize, r_max: f64, m: impl Fn(f64, f64) -> Option<(f64, f64)>) -> Option<Truncation> {
        const SIZES: [f64; 12] = [0.3, 0.4, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95];
        let near = |i: usize| (i as i64 - self.last.get() as i64).abs();
        let mut order: [usize; SIZES.len()] = std::array::from_fn(|i| i);
        order.sort_by_key(|&i| near(i));
        for i in order.into_iter().take(tries) {
            let r = SIZES[i] * r_max;
            if r <= 1.2 {
                continue;
            }
            if let Some((md, mt)) = m(r, self.target / chebyshev(1.0, r, self.n)) {
                self.last.set(i);
                return Some(Truncation { direction: chebyshev(md, r, self.n), delay: chebyshev(mt, r, self.n) });
            }
        }
        None
    }
}
/// Maxima over the ellipse `r` with foci +-1 (upper half; everything is
/// symmetric). `f(re, im, rad)` bounds the functions on the disc of that
/// centre and radius; arcs that miss `limit` are bisected.
fn on_ellipse(r: f64, limit: f64, f: impl Fn(f64, f64, f64) -> Option<(f64, f64)>) -> Option<(f64, f64)> {
    let (ax, by) = (0.5 * (r + 1.0 / r), 0.5 * (r - 1.0 / r));
    let mut out = (0f64, 0f64);
    let step = PI / ARCS as f64;
    let mut todo: Vec<(f64, f64)> = (0..ARCS).map(|i| ((i as f64 + 0.5) * step, 0.5 * step)).collect();
    while let Some((t, dt)) = todo.pop() {
        let (s, c) = t.sin_cos();
        // |d(ellipse)/dt| <= ax
        match f(ax * c, by * s, ax * dt) {
            Some((d, t)) if d.max(t) <= limit => out = (out.0.max(d), out.1.max(t)),
            _ => {
                let centre = f(ax * c, by * s, 0.0)?;
                if centre.0.max(centre.1) > limit || dt < step / 100.0 {
                    return None;
                }
                todo.extend([(t - 0.5 * dt, 0.5 * dt), (t + 0.5 * dt, 0.5 * dt)]);
            }
        }
    }
    Some(out)
}

/// Star coordinate of the critical ray on the second sheet, `-cos alpha`.
pub fn w_crit(x_r: f64) -> f64 {
    let q = x_r / X_CRIT;
    ((1.0 - q) * (1.0 + q)).sqrt()
}
/// Largest power of two not above `x`.
pub fn grade(x: f64) -> f64 {
    2f64.powi(x.log2().floor() as i32)
}
/// Start `u0` of the star map in `u = w + u0`, `w = cos alpha`: at most the
/// distance of `w = 0` to the critical ray and to the branch points
/// `w = +-i y`, `y = delta/kappa`, of `cos xi`.
pub fn star_start(x_r: f64, y: f64) -> f64 {
    grade(y.min(w_crit(x_r)).min(0.5))
}
/// `(y0, g0)` of the sky map in `u = Y - y0`, `Y = 1 - cos xi`: the limb is at
/// `u = g0`, the critical ray at `u <= 0`.
pub fn sky_start(x_r: f64, kappa: f64, cos_limb: f64) -> (f64, f64) {
    let q = kappa * x_r / X_CRIT;
    let cos_crit = ((1.0 - q) * (1.0 + q)).sqrt();
    // cos_crit - cos_limb = (kappa^2 - q^2)/(cos_crit + cos_limb)
    let g0 = grade((kappa * w_crit(x_r)).powi(2) / (cos_crit + cos_limb));
    (kappa * kappa / (1.0 + cos_limb) - g0, g0)
}

/// Bound (at most `target`, or `None`) for all star maps with `x1 < x_R <= x2`,
/// `2^m` pieces per octave and degree `n`, for every camera radius.
///
/// Everything grows with `x_R` and with `kappa` at a fixed ellipse, so `x2` and
/// `kappa = 1` stand for the whole range; only the length of the pieces falls
/// with `x_R`. The branch points `+-i y`, `y = delta/kappa >= u0`, stay outside
/// when the major axis is below `2 sqrt(c^2 + u0^2) >= sqrt(2) (c + u0)`.
pub fn star_sup(x1: f64, x2: f64, m: u32, n: usize, target: f64) -> Option<Proof<2>> {
    let (u0, wc) = (grade((w_crit(x1) * (1.0 - 1e-12)).min(0.5)), w_crit(x2));
    let k = 2f64.powi(m as i32 + 1) + 1.0;
    let search = Search::new(n, target);
    let (mut out, mut c1, mut step) = (Proof::NONE, 0.0, 0.4);
    while c1 < 1.0 {
        // centres in [c1, c2]
        let c2 = (c1 + step * (c1 + u0) / k).min(1.0);
        let (c, dc, h) = (0.5 * (c1 + c2), 0.5 * (c2 - c1), (c2 + u0) / k);
        let r_max = parameter(((c1 + wc) / h).min(k / 2f64.sqrt()));
        let tries = if step < 0.02 { 12 } else { 3 };
        match search.best(tries, r_max, |r, limit| star_max(x2, [c, dc, h], r, limit)) {
            Some(t) => {
                out.add(t, [c1, c2]);
                c1 = c2;
                step = (step * 1.5).min(0.4);
            }
            None if step < 0.01 => return None,
            None => step *= 0.5,
        }
    }
    Some(out)
}
/// Maxima of the star functions on the ellipses `r` over the pieces of half
/// length `h` with centres within `dc` of `c`.
fn star_max(x: f64, [c, dc, h]: [f64; 3], r: f64, limit: f64) -> Option<(f64, f64)> {
    let lo = (c - dc - h).max(0.0);
    let s_max = (1.0 - lo * lo).sqrt();
    let rest = x * x * excess(x)[1];
    on_ellipse(r, limit, |re, im, rad| {
        let (re, im, rad) = (c + h * re, h * im, h * rad + dc);
        if re - rad <= -0.95 {
            return None; // ln(1 + w) of the delay
        }
        let (p, q) = ((1.0 - re).hypot(im), (1.0 + re).hypot(im));
        let (s2_hi, s2_lo) = ((p + rad) * (q + rad), (p - rad) * (q - rad));
        if p <= rad || q <= rad || s2_lo < 1e-9 {
            return None; // the ray through the centre, removable: take another ellipse
        }
        let w_hi = re.hypot(im) + rad;
        let w2 = [re * re - im * im, 2.0 * re * im];
        let (k2, skew) = (x * x / s2_lo, skew(1.0 - w2[0], w2[1], rad * (2.0 * w_hi)));
        let e = Cell { cos_hi: w_hi, sin2_hi: s2_hi, re_lo: re - rad, re_hi: re + rad, x_hi: x, k2, skew }.path()?;
        // The camera's end: sin xi = kappa sin alpha, x_c = kappa x_R, the same
        // ratio x/sin. z = cos^2 xi runs from 1 (kappa = 0) along a segment to
        // w^2 (kappa = 1). Re sqrt(z) >= rho is a convex set, the inside of a
        // parabola, so the ends give the minimum; |z| + |1 - z| is convex and
        // smallest at z = 1, so |Im xi| is largest at kappa = 1.
        let dz = rad * 2.0 * w_hi;
        let re_xi = (0.5 * (w2[0].hypot(w2[1]) + w2[0]) - dz).max(0.0).sqrt().min(1.0);
        let f = Cell { cos_hi: w_hi, sin2_hi: s2_hi, re_lo: re_xi, re_hi: 1.0, x_hi: x, k2, skew }.path()?;
        let direction = (e.im + f.im).cosh() * (1.0 + s_max * s_max / s2_lo).sqrt();
        // delay minus its value at w = 1, times x_R: theorem 3 in series form,
        // |1 - cos xi| <= kappa^2 |1 - w^2| since |1 + cos xi| >= 1
        let one = p + rad;
        let logs = s2_hi + one / (1.0 + (re - rad).min(1.0));
        let delay = s2_hi + one + x * logs + x * x / s2_lo.sqrt() * (e.d2 + f.d2) + rest;
        Some((direction, delay))
    })
}

/// Bound (at most `target`, or `None`) for the sky maps of all stars with `x_R <= x2` and all cameras.
///
/// `Y = 1 - cos xi`; the critical ray is at `Y_c = 1 - C`, `sin xi_c = sigma =
/// x_c/X_CRIT`. A piece has its centre at `Y_c + p`, `p >= Y_limb - Y_c`, and
/// half length at most `p/k`, `k = 2^(m+1) + 1`. With `P = p/sigma^2`
///   `sin^2 xi = sigma^2 N`, `N = 1 + 2 C P - sigma^2 P^2`,
/// so `x_c^2/sin^2 xi = X_CRIT^2/N` hardly depends on the camera.
///
/// The second proof is that of `sigma^2 <= SIGMA2_FAR`, `P >= P_FAR`, in `p`.
pub fn sky_sup(x2: f64, m: u32, n: usize, target: f64) -> Option<(Proof<4>, Proof<2>)> {
    let k = 2f64.powi(m as i32 + 1) + 1.0;
    let (mut out, far) = (Proof::NONE, sky_far(k, n, target)?);
    let sweep = SkySweep { top: (x2 / X_CRIT).powi(2), k, search: Search::new(n, target) };
    // boxes in (sigma^2, P); the last box of sigma^2 reaches down to 0
    let mut s2 = sweep.top;
    while s2 > 0.0 {
        let s1 = if s2 < SIGMA2_FAR { 0.0 } else { s2 * 0.6 };
        let last = if s1 == 0.0 { P_FAR } else { (1.0 + (1.0 - s1).sqrt()) / s1 };
        let mut p1 = sweep.limb(s1);
        while p1 < last {
            sweep.prove([s1, s2, p1, 1.5 * p1], 0, &mut out)?;
            p1 *= 1.5;
        }
        s2 = s1;
    }
    Some((out, far))
}

/// Pieces per octave, as powers of two, for `x_R <= x_max`.
pub struct Row {
    /// smallest `R/r_g`
    pub r_min: f64,
    /// `(star, sky)` of the double and of the single maps
    pub double: (u32, u32),
    pub single: (u32, u32),
}
pub const ROWS: [Row; 3] = [
    Row { r_min: 2.8, double: (4, 4), single: (3, 3) },
    Row { r_min: 2.0, double: (4, 4), single: (4, 4) },
    Row { r_min: 1.599, double: (4, 5), single: (4, 5) },
];
/// Coefficients per piece and proven truncation error (rad).
pub const N64: usize = 10;
pub const N32: usize = 7;
pub const TRUNCATION_64: f64 = 2e-14;
pub const TRUNCATION_32: f64 = 1e-7;

/// `x = v sqrt(1 - v)`, `v = r_g/r`.
fn x_of(r: f64) -> f64 {
    (1.0 - 1.0 / r).sqrt() / r
}
/// Row for a star of compactness `x_R`.
pub fn row(x_r: f64) -> &'static Row {
    ROWS.iter().find(|w| x_r <= x_of(w.r_min) * (1.0 + 1e-15)).unwrap_or_else(|| {
        panic!("the certified maps need R >= 1.6 r_g, x_R <= {}; got x_R = {x_r}. Use `exact`.", x_of(ROWS[2].r_min))
    })
}

const SIGMA2_FAR: f64 = 1e-3;
const P_FAR: f64 = 200.0;

/// The sweep of [`sky_sup`]; boxes are `[s1, s2, p1, p2]`: `sigma^2` and `P`.
struct SkySweep {
    /// largest `sigma^2`, a camera on the surface
    top: f64,
    k: f64,
    search: Search,
}
impl SkySweep {
    /// `(Y_limb - Y_c)/sigma^2`, the smallest `P`; it grows with `sigma^2`.
    fn limb(&self, s: f64) -> f64 {
        (1.0 / self.top - 1.0) / ((1.0 - s).sqrt() + (1.0 - s / self.top).max(0.0).sqrt())
    }
    fn at(&self, tries: usize, q: [f64; 4]) -> Option<Truncation> {
        self.search.best(tries, parameter(self.k), |r, limit| sky_max(q, self.k, r, limit))
    }
    /// Bisects the box until every part passes.
    fn prove(&self, q: [f64; 4], depth: u32, out: &mut Proof<4>) -> Option<()> {
        let [s1, s2, p1, p2] = q;
        if p2 < self.limb(s1) {
            return Some(()); // between the critical ray and the limb: no map there
        }
        // large boxes seldom pass: do not search long
        if let Some(t) = self.at(if depth > 10 { 12 } else { 2 }, q) {
            // zero: beyond the antipode, no map there either
            if t != ZERO {
                out.add(t, q);
            }
            return Some(());
        }
        // no box can pass around a point that fails
        for s in [s1, s2] {
            if p2 >= self.limb(s) {
                self.at(12, [s, s, p2, p2])?;
            }
        }
        if depth > 30 {
            return None;
        }
        // cut the side that spoils the bound
        let wide = |s: f64, p: f64| self.at(1, [s, s, p, p2]).is_none();
        let (a, b) = if (s1 > 0.0 && s2 / s1 < 1.0 + 1e-6) || wide(s2, p1) && p2 / p1 > 1.0 + 0.1 * (1.0 - s1 / s2) {
            let p = (p1 * p2).sqrt();
            ([s1, s2, p1, p], [s1, s2, p, p2])
        } else {
            let s = if s1 == 0.0 { 0.25 * s2 } else { 0.5 * (s1 + s2) };
            ([s, s2, p1, p2], [s1, s, p1, p2])
        };
        self.prove(a, depth + 1, out)?;
        self.prove(b, depth + 1, out)
    }
}
/// `sigma^2 in [s1, s2]`, centres `P in [p1, p2]`.
fn sky_max([s1, s2, p1, p2]: [f64; 4], k: f64, r: f64, limit: f64) -> Option<(f64, f64)> {
    let (c1, c2) = ((1.0 - s2).sqrt(), (1.0 - s1).sqrt()); // C
    let (sm, ds, cm, dc) = (0.5 * (s1 + s2), 0.5 * (s2 - s1), 0.5 * (c1 + c2), 0.5 * (c2 - c1));
    let (pm, dp) = (0.5 * (p1 + p2), 0.5 * (p2 - p1));
    // the piece must end at the antipode: Y_c + p <= 2
    if (1.0 - c2) + s1 * p1 > 2.0 {
        return Some((0.0, 0.0));
    }
    // sin^2 on the real piece, over sigma^2
    let (q1, q2) = (p1 * (1.0 - 1.0 / k), p2 * (1.0 + 1.0 / k));
    let mut n_max = 1.0 + 2.0 * c2 * q2 - s1 * q1 * q1;
    if s1 > 0.0 {
        n_max = n_max.min(1.0 / s1);
    }
    on_ellipse(r, limit, |re, im, rad| {
        // P on this arc: pm (1 + z/k) with |z - (re, im)| <= rad, and |dP| <= dp |1 + z/k|
        let (zr, zi) = (1.0 + re / k, im / k);
        let abs = zr.hypot(zi) + rad / k;
        let (qr, qi) = (pm * zr, pm * zi);
        let rho = pm * rad / k + dp * abs;
        let q_hi = qr.hypot(qi) + rho;
        // N = 1 + 2 C Q - sigma^2 Q^2 at the midpoint, and its variation
        let nr = 1.0 + 2.0 * cm * qr - sm * (qr * qr - qi * qi);
        let ni = 2.0 * cm * qi - 2.0 * sm * qr * qi;
        let slope = 2.0 * (cm - sm * qr).hypot(sm * qi) + 2.0 * sm * rho;
        let dn = slope * rho + 2.0 * dc * q_hi + ds * q_hi * q_hi;
        let n0 = nr.hypot(ni);
        if n0 <= dn * (1.0 + 1e-6) {
            return None;
        }
        // cos eta = Y - 1 = -C + sigma^2 Q
        let (wr, wi) = (-cm + sm * qr, sm * qi);
        let dw = dc + ds * q_hi + sm * rho;
        let cell = Cell {
            cos_hi: wr.hypot(wi) + dw,
            sin2_hi: s2 * (n0 + dn),
            re_lo: wr - dw,
            re_hi: wr + dw,
            x_hi: X_CRIT * s2.sqrt(),
            k2: X_CRIT * X_CRIT / (n0 - dn),
            skew: skew(nr, ni, dn),
        };
        let e = cell.path()?;
        Some((e.im.cosh() * (1.0 + n_max / (n0 - dn)).sqrt(), 0.0))
    })
}
/// `sigma^2 <= SIGMA2_FAR`, `P >= P_FAR`: space is nearly flat there. For
/// `Re Y <= 1` the argument `x_c/|sin eta|` is small, beyond it `x_c` is.
fn sky_far(k: f64, n: usize, target: f64) -> Option<Proof<2>> {
    let (mut out, search) = (Proof::NONE, Search::new(n, target));
    let mut p1 = 0.0;
    while p1 < 2.0 {
        // centres p in [p1, p2]; Y = Y_c + p with Y_c <= sigma^2 <= p/P_FAR
        let p2 = if p1 == 0.0 { 0.01 } else { p1 * (1.0 + 0.1 / k) };
        out.add(search.best(12, parameter(k), |r, limit| far_max(p1, p2, k, r, limit))?, [p1, p2]);
        p1 = p2;
    }
    Some(out)
}
fn far_max(p1: f64, p2: f64, k: f64, r: f64, limit: f64) -> Option<(f64, f64)> {
    let (pm, dp) = (0.5 * (p1 + p2), 0.5 * (p2 - p1));
    on_ellipse(r, limit, |re, im, rad| {
        // Y = p z with |z - (1 + (re + i im)/k)| <= dz
        let (zr, zi) = (1.0 + re / k, im / k);
        let (z, dz) = (zr.hypot(zi), rad / k + 1.0 / P_FAR);
        let z_lo = z - dz;
        let y_hi = p2 * (z + dz);
        let dy = pm * dz + dp * (z + dz);
        let t = (2.0 - pm * zr).hypot(pm * zi);
        if z_lo <= 0.0 || t <= dy * (1.0 + 1e-6) {
            return None;
        }
        // sin^2 eta = Y (2 - Y), cos eta = Y - 1
        let sin2_hi = y_hi * (t + dy);
        let b = imaginary(((pm * zr - 1.0).hypot(pm * zi) + dy).powi(2) + sin2_hi);
        let y = if pm * zr - dy >= 1.0 {
            X_CRIT * SIGMA2_FAR.sqrt()
        } else {
            // |sin(t eta)| <= cosh b, x_c^2/|Y| <= X_CRIT^2/(P_FAR |z|)
            X_CRIT * b.cosh() / (P_FAR * z_lo * (t - dy)).sqrt()
        };
        if y >= 0.9 * X_CRIT {
            return None;
        }
        let d = PI.hypot(b) * excess(y)[0];
        // sin^2 on the real piece over |sin^2| here, at the same p
        let ratio = (1.0 + 1.0 / k + 1.0 / P_FAR) / z_lo * (2.0 - p1 * (1.0 - 1.0 / k)) / (t - dy);
        Some(((b + d).cosh() * (1.0 + ratio).sqrt(), 0.0))
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::real::Cx;

    /// Repeats the proof of one row of the table.
    fn prove_star(i: usize, single: bool) {
        let (n, target) = if single { (N32 - 1, TRUNCATION_32) } else { (N64 - 1, TRUNCATION_64) };
        let (x1, x2) = (if i == 0 { 0.0 } else { x_of(ROWS[i - 1].r_min) }, x_of(ROWS[i].r_min));
        let m = if single { ROWS[i].single.0 } else { ROWS[i].double.0 };
        // u0 halves where w_crit passes a power of two
        let mut cuts = vec![x1];
        cuts.extend((1..5).map(|j| X_CRIT * (1.0 - 0.25f64.powi(j)).sqrt()).filter(|x| *x > x1 && *x < x2));
        cuts.push(x2);
        for c in cuts.windows(2) {
            let Proof { bound: t, boxes } = star_sup(c[0], c[1], m, n, target).expect("a bound for every centre");
            println!("star x_R in ({:.4}, {:.4}], 2^{m} pieces per octave, degree {n}: {t:?} in {} boxes, target {target:e} rad", c[0], c[1], boxes.len());
            assert!(t.direction <= target && t.delay <= target && t.direction > 0.01 * target);
            // no centre between w = 0 and w = 1 is left out
            for x in (0..=1000).map(|i| i as f64 / 1000.0) {
                assert!(boxes.iter().any(|b| b[0] <= x && x <= b[1]), "centre {x} is in no box");
            }
        }
    }
    fn prove_sky(i: usize, single: bool) {
        let (n, target) = if single { (N32 - 1, TRUNCATION_32) } else { (N64 - 1, TRUNCATION_64) };
        let m = if single { ROWS[i].single.1 } else { ROWS[i].double.1 };
        let x2 = x_of(ROWS[i].r_min);
        let (near, far) = sky_sup(x2, m, n, target).expect("a bound for every piece");
        println!(
            "sky x_R <= {x2:.4}, 2^{m} pieces per octave, degree {n}: {:.2e} in {} boxes, far {:.2e} in {}, target {target:e} rad",
            near.bound.direction, near.boxes.len(), far.bound.direction, far.boxes.len()
        );
        for t in [near.bound, far.bound] {
            assert!(t.direction <= target && t.direction > 0.01 * target);
        }
        // no piece between limb and antipode, of a star of any size up to x2 and
        // a camera at any distance, is left out
        let (mut rng, top) = (Rng(9), (x2 / X_CRIT).powi(2));
        for i in 0..4000 {
            let star = top * if i % 2 == 0 { 1.0 } else { rng.u() };
            let s = star * if i % 3 == 0 { rng.u() } else { 1e-14f64.powf(rng.u()) };
            let c = (1.0 - s).sqrt();
            let limb = (1.0 / star - 1.0) / (c + (1.0 - s / star).sqrt());
            let p = limb * ((1.0 + c) / s / limb).powf(rng.u());
            let inside = |a: f64, x: f64, b: f64| a <= x * (1.0 + 1e-12) && x <= b * (1.0 + 1e-12);
            assert!(
                near.boxes.iter().any(|b| inside(b[0], s, b[1]) && inside(b[2], p, b[3]))
                    || s <= SIGMA2_FAR && p >= P_FAR && far.boxes.iter().any(|b| inside(b[0], s * p, b[1])),
                "sigma^2 = {s}, P = {p} is in no box"
            );
        }
    }
    macro_rules! proofs {
        ($($name:ident: $f:ident($i:expr, $single:expr);)*) => { $(#[test] fn $name() { $f($i, $single) })* };
    }
    proofs! {
        proof_star_double_0: prove_star(0, false);
        proof_star_double_1: prove_star(1, false);
        proof_star_double_2: prove_star(2, false);
        proof_star_single_0: prove_star(0, true);
        proof_star_single_1: prove_star(1, true);
        proof_star_single_2: prove_star(2, true);
        proof_sky_double_0: prove_sky(0, false);
        proof_sky_double_1: prove_sky(1, false);
        proof_sky_double_2: prove_sky(2, false);
        proof_sky_single_0: prove_sky(0, true);
        proof_sky_single_1: prove_sky(1, true);
        proof_sky_single_2: prove_sky(2, true);
    }

    #[test]
    fn excess_is_the_series_with_positive_coefficients() {
        // binom((3m-1)/2, m) by the product formula, against the closed forms
        let coef = |m: u32| (0..m).fold(1.0, |c, j| c * ((3.0 * m as f64 - 1.0) / 2.0 - j as f64) / (j as f64 + 1.0));
        let mut worst = 0f64;
        for x in [1e-4, 9.9e-4, 1.01e-3, 0.01, 0.1, 0.2, 0.25f64] {
            let s: [f64; 3] = (1..400).rev().fold([0.0; 3], |s, m| {
                let (c, k) = (coef(m), m as i32);
                assert!(c > 0.0);
                [s[0] + c * x.powi(k), s[1] + if m > 1 { c * x.powi(k - 2) } else { 0.0 }, s[2] + c * m as f64 * x.powi(k - 1)]
            });
            for (a, b) in excess(x).iter().zip(s) {
                assert!(*a >= b * (1.0 - 1e-13), "x {x}: {a} is not an upper bound of {b}");
                worst = worst.max(a / b - 1.0);
            }
        }
        println!("excess above the series by at most {worst:.1e}, tol 1e-3");
        assert!(worst < 1e-3);
    }

    // ---- the bounds against exact complex values of the maps, by quadrature of (1.4) and (6.2)

    type C = Cx<f64>;
    const ONE: C = C { re: 1.0, im: 0.0 };
    fn csqrt(z: C) -> C {
        let n = z.re.hypot(z.im);
        if z.re >= 0.0 {
            let a = (0.5 * (n + z.re)).sqrt();
            C::new(a, if a > 0.0 { 0.5 * z.im / a } else { 0.0 })
        } else {
            let b = (0.5 * (n - z.re)).sqrt().copysign(z.im);
            C::new(0.5 * z.im / b, b)
        }
    }
    fn cln(z: C) -> C {
        C::new(z.re.hypot(z.im).ln(), z.im.atan2(z.re))
    }
    fn csin(z: C) -> C {
        C::new(z.re.sin() * z.im.cosh(), z.re.cos() * z.im.sinh())
    }
    fn ccos(z: C) -> C {
        C::new(z.re.cos() * z.im.cosh(), -z.re.sin() * z.im.sinh())
    }
    fn cabs(z: C) -> f64 {
        z.re.hypot(z.im)
    }
    /// The angle with this cosine and sine.
    fn arg(cos: C, sin: C) -> C {
        let l = cln(cos + C::new(-sin.im, sin.re));
        C::new(l.im, -l.re)
    }
    /// `(V'(z), (V'(z) - 1 - z)/z^2)`; `v` continues the solution along a path from 0.
    fn slope_of_v(z: C, v: &mut C) -> (C, C) {
        for _ in 0..50 {
            let f = *v * *v * (ONE - *v) - z * z;
            let d = *v * (C::real(2.0) - v.mul_real(3.0));
            let step = f / d;
            *v = *v - step;
            if cabs(step) < 1e-15 * cabs(*v) {
                break;
            }
        }
        let d = csqrt(ONE - *v) / (ONE - v.mul_real(1.5));
        if cabs(z) < 0.05 {
            let mut h = C::real(0.0);
            for m in (2..40u32).rev() {
                h = h * z + C::real((0..m).fold(1.0, |c, j| c * ((3.0 * m as f64 - 1.0) / 2.0 - j as f64) / (j as f64 + 1.0)));
            }
            return (d, h);
        }
        (d, (d - ONE - z) / (z * z))
    }
    /// `(A(eta; x) - eta, D(eta; x))` of (1.4) and (6.2) along `c = t eta`.
    fn arcs(eta: C, sin: C, x: f64, gl: &[(f64, f64)]) -> (C, C) {
        let (mut a, mut d, mut v) = (C::real(0.0), C::real(0.0), C::real(0.0));
        const PANELS: usize = 6;
        for i in 0..PANELS {
            for (u, w) in gl {
                let t = (i as f64 + 0.5 * (1.0 + u)) / PANELS as f64;
                let z = csin(eta.mul_real(t)).mul_real(x) / sin;
                if cabs(v) == 0.0 {
                    v = z;
                }
                let (s, h) = slope_of_v(z, &mut v);
                a = a + (s - ONE).mul_real(0.5 * w / PANELS as f64);
                d = d + h.mul_real(0.5 * w / PANELS as f64);
            }
        }
        (a * eta, d * eta)
    }
    fn nodes() -> Vec<(f64, f64)> {
        // on [-1, 1], ascending
        let mut gl: Vec<_> = crate::disc::gauss_legendre(16).iter().map(|(u, w)| (2.0 * u - 1.0, 2.0 * w)).collect();
        gl.sort_by(|a, b| a.0.total_cmp(&b.0));
        gl
    }
    /// `(cos psi, sin psi/sin alpha, x_R T)` at `w = cos alpha`.
    fn star_values(x_r: f64, kappa: f64, w: C, gl: &[(f64, f64)]) -> [C; 3] {
        let sa = csqrt(ONE - w * w);
        let (sx, x_c) = (sa.mul_real(kappa), kappa * x_r);
        let cx = csqrt(ONE - sx * sx);
        let (alpha, xi) = (arg(w, sa), arg(cx, sx));
        let ((a, da), (b, db)) = (arcs(alpha, sa, x_r, gl), arcs(xi, sx, x_c, gl));
        let psi = alpha + a - xi - b;
        // int_{x_c}^{x_R} h dy
        let mut rest = 0.0;
        const PANELS: usize = 12; // toward the square root at X_CRIT
        for i in 0..PANELS {
            let edge = |i: usize| x_c + (x_r - x_c) * (1.0 - (1.0 - i as f64 / PANELS as f64).powi(3));
            for (u, w) in gl {
                let h = 0.5 * (edge(i + 1) - edge(i));
                let y = edge(i) + h * (1.0 + u);
                rest += slope_of_v(C::real(y), &mut C::real(small_v(y))).1.re * h * w;
            }
        }
        let logs = cln((ONE + cx) / (ONE + w)).mul_real(x_r);
        let t = (ONE - w) - (ONE - cx).mul_real(1.0 / kappa) + logs + (da - db).mul_real(x_r * x_r) / sa - C::real(x_r * rest);
        [ccos(psi), csin(psi) / sa, t]
    }
    /// `(cos Phi, sin Phi/sin eta)` at `Y = 1 + cos eta`.
    fn sky_values(x_c: f64, y: C, gl: &[(f64, f64)]) -> [C; 2] {
        let s = csqrt(y * (C::real(2.0) - y));
        let eta = arg(y - ONE, s);
        let phi = eta + arcs(eta, s, x_c, gl).0;
        [ccos(phi), csin(phi) / s]
    }
    fn length(c: C, s: C, s_max: f64) -> f64 {
        (c.norm2() + s_max * s_max * s.norm2()).sqrt()
    }
    struct Rng(u64);
    impl Rng {
        fn u(&mut self) -> f64 {
            self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (self.0 >> 11) as f64 / (1u64 << 53) as f64
        }
        fn range(&mut self, a: f64, b: f64) -> f64 {
            a + (b - a) * self.u()
        }
    }
    /// A point `(z + 1/z)/2`, `|z| = r`.
    fn on(r: f64, t: f64) -> C {
        C::new(0.5 * (r + 1.0 / r) * t.cos(), 0.5 * (r - 1.0 / r) * t.sin())
    }

    /// On the real axis the complex integrals are the kernels of `exact`.
    #[test]
    fn complex_integrals_are_the_maps() {
        let (gl, mut rng, mut worst) = (nodes(), Rng(1), [0f64; 3]);
        for _ in 0..200 {
            let (r, k) = (rng.range(1.61, 8.0), rng.range(1.001, 30.0));
            let e = crate::exact::Ends::new(1.0, r, r * k).map(|x| x.hi);
            let (x_r, x_c) = (x_of(r), x_of(r * k));
            let w = rng.range(0.02, 0.98);
            let sa = (1.0 - w * w).sqrt();
            let [c, s, t] = star_values(x_r, x_c / x_r, C::real(w), &gl);
            let psi = crate::exact::psi(&e, sa, w);
            worst[0] = worst[0].max((c.re - psi.cos()).hypot(s.re * sa - psi.sin()));
            worst[1] = worst[1].max((t.re - x_r * crate::exact::late_rg(&e, sa, w)).abs());
            let y_c = 1.0 - (1.0 - (x_c / X_CRIT).powi(2)).sqrt();
            let y = y_c + (2.0 - y_c) * rng.range(0.02, 0.98);
            let sx = (y * (2.0 - y)).sqrt();
            let phi = crate::exact::sweep(e.vc, sx, 1.0 - y);
            let [c, s] = sky_values(x_c, C::real(y), &gl);
            worst[2] = worst[2].max((c.re - phi.cos()).hypot(s.re * sx - phi.sin()));
        }
        println!("quadrature against closed forms: psi {:.1e}, delay {:.1e}, Phi {:.1e}, tol 1e-7", worst[0], worst[1], worst[2]);
        assert!(worst.iter().all(|w| *w < 1e-7));
    }

    /// The bound `m(limit)` with the smallest limit it accepts, within 10%.
    fn sharpest(start: f64, m: impl Fn(f64) -> Option<(f64, f64)>) -> Option<(f64, f64)> {
        let mut limit = start.max(1.0);
        while limit < 1e4 * start.max(1.0) {
            if let Some(x) = m(limit) {
                return Some(x);
            }
            limit *= 1.1;
        }
        None
    }
    /// Largest and smallest `exact/bound`.
    #[derive(Debug, Clone, Copy)]
    struct Ratio {
        above: f64,
        below: f64,
        n: usize,
    }
    impl Ratio {
        const NEW: Ratio = Ratio { above: 0.0, below: f64::MAX, n: 0 };
        fn add(&mut self, exact: f64, bound: f64) {
            *self = Ratio { above: self.above.max(exact / bound), below: self.below.min(exact / bound), n: self.n + 1 };
        }
    }

    #[test]
    fn star_bounds_hold_on_the_ellipse() {
        let (gl, mut rng) = (nodes(), Rng(2));
        let mut ratio = [[Ratio::NEW; 2], [Ratio::NEW; 2]];
        for i in 0..160 {
            let x2 = x_of(ROWS[i % 3].r_min);
            let (k, u0) = (33.0, star_start(x2, 1.0));
            let c = if i % 5 == 0 { 0.0 } else { rng.u() };
            let r_max = |h: f64| parameter(((c + w_crit(x2)) / h).min(k / 2f64.sqrt()));
            let point = i % 2 == 0;
            let h = (c + u0) / k;
            let r = rng.range(0.3, 0.9) * r_max(h);
            let dc = if point { 0.0 } else { 0.2 * h };
            let s_max = (1.0 - (c - dc - h).max(0.0).powi(2)).sqrt();
            let mut want = [0f64; 2];
            for j in 0..24 {
                let z = on(r, PI * j as f64 / 23.0);
                let (kappa, x, dx) =
                    if point || j % 2 == 0 { (1.0 - 1e-9, x2, 0.0) } else { (rng.range(0.01, 1.0), x2 * rng.range(0.1, 1.0), dc * rng.range(-1.0, 1.0)) };
                let [c, s, t] = star_values(x, kappa, C::new(c + dx + h * z.re, h * z.im), &gl);
                want = [want[0].max(length(c, s, s_max)), want[1].max(cabs(t))];
            }
            let got = sharpest(want[0].max(want[1]), |limit| star_max(x2, [c, dc, h], r, limit));
            if let Some(got) = got {
                ratio[point as usize][0].add(want[0], got.0);
                ratio[point as usize][1].add(want[1], got.1);
            }
        }
        println!("star, exact/bound [direction, delay]\n  boxes {:.3?}\n  points {:.3?}", ratio[0], ratio[1]);
        assert!(ratio.iter().flatten().all(|r| r.above <= 1.0 && r.n > 60));
        // and are not needlessly wide where they are sharpest
        assert!(ratio.iter().all(|[d, t]| d.above > 0.5 && t.above > 0.2));
    }

    #[test]
    fn sky_bounds_hold_on_the_ellipse() {
        let (gl, mut rng) = (nodes(), Rng(3));
        let mut ratio = [Ratio::NEW, Ratio::NEW];
        for i in 0..160 {
            let k = 33.0;
            let sweep = SkySweep { top: (x_of(ROWS[i % 3].r_min) / X_CRIT).powi(2), k, search: Search::new(9, 1e-14) };
            let point = i % 2 == 0;
            // camera and centre of the piece
            let s2 = sweep.top * if i % 4 < 2 { rng.u() } else { 1e-6f64.powf(rng.u()) };
            let s1 = if point { s2 } else { s2 * 0.99 };
            let (p_lo, p_hi) = (sweep.limb(s2), (1.0 + (1.0 - s2).sqrt()) / s2 * 0.99);
            let p1 = p_lo * (p_hi / p_lo).powf(rng.u());
            let p2 = if point { p1 } else { p1 * 1.01 };
            let r = rng.range(0.3, 0.9) * parameter(k);
            let mut want = 0f64;
            for j in 0..24 {
                let (s, p, h) = if point || j % 2 == 0 { (s1, p1, 1.0 / k) } else { (rng.range(s1, s2), rng.range(p1, p2), rng.range(0.5, 1.0) / k) };
                let y_c = s / (1.0 + (1.0 - s).sqrt());
                let z = on(r, PI * j as f64 / 23.0);
                let y = C::new(y_c + s * p * (1.0 + h * z.re), s * p * h * z.im);
                let real = |t: f64| (y_c + s * p * (1.0 + t * h)).clamp(0.0, 2.0);
                let s_max = [real(-1.0), real(1.0), 1f64.clamp(real(-1.0), real(1.0))].map(|y| y * (2.0 - y)).into_iter().fold(0.0, f64::max).sqrt();
                let [c, sn] = sky_values(X_CRIT * s.sqrt(), y, &gl);
                want = want.max(length(c, sn, s_max));
            }
            if let Some(got) = sharpest(want, |limit| sky_max([s1, s2, p1, p2], k, r, limit)) {
                ratio[point as usize].add(want, got.0);
            }
        }
        println!("sky, exact/bound\n  boxes {:.3?}\n  points {:.3?}", ratio[0], ratio[1]);
        assert!(ratio.iter().all(|r| r.above <= 1.0 && r.above > 0.8 && r.n > 60));
    }

    #[test]
    fn far_sky_bounds_hold_on_the_ellipse() {
        let (gl, mut rng) = (nodes(), Rng(4));
        let mut ratio = Ratio::NEW;
        for i in 0..80 {
            let k = 33.0;
            let p1 = if i % 4 == 0 { rng.range(0.0, 0.01) } else { rng.range(0.01, 1.9) };
            let p2 = p1 * 1.003;
            let r = rng.range(0.3, 0.9) * parameter(k);
            let mut want = 0f64;
            for j in 0..24 {
                let p = rng.range(p1, p2);
                // sigma^2 <= 1e-3 and p >= 200 sigma^2
                let s = SIGMA2_FAR.min(p / P_FAR) * if j % 2 == 0 { 1.0 } else { rng.u() };
                let y_c = s / (1.0 + (1.0 - s).sqrt());
                let z = on(r, PI * j as f64 / 23.0);
                let y = C::new(y_c + p * (1.0 + z.re / k), p * z.im / k);
                let real = |t: f64| (y_c + p * (1.0 + t / k)).clamp(0.0, 2.0);
                let s_max = [real(-1.0), real(1.0), 1f64.clamp(real(-1.0), real(1.0))].map(|y| y * (2.0 - y)).into_iter().fold(0.0, f64::max).sqrt();
                let [c, sn] = sky_values(X_CRIT * s.sqrt(), y, &gl);
                want = want.max(length(c, sn, s_max));
            }
            if let Some(got) = sharpest(want, |limit| far_max(p1, p2, k, r, limit)) {
                ratio.add(want, got.0);
            }
        }
        println!("far sky, exact/bound {ratio:.3?}");
        assert!(ratio.above <= 1.0 && ratio.above > 0.8 && ratio.n > 60);
    }

    /// Theorem 4 against the interpolation error of `1/(a - t)`, whose maximum on
    /// the ellipse is at its real end, up to `|t| = 1 + 4e-6`.
    #[test]
    fn interpolation_theorem() {
        fn check<const N: usize>(ratio: &mut Ratio) {
            let fit = crate::maps::Fitter::<N>::new();
            for a in [1.3, 2.0, 5.0, 12.0, 40.0] {
                let f = |t: f64| 1.0 / (a - t);
                let p = fit.fit(&fit.nodes.map(f));
                let err = (0..=4000)
                    .map(|i| (PI * i as f64 / 4000.0).cos() * (1.0 + 4e-6))
                    .map(|t| (p.iter().rev().fold(0.0, |y, c| y * t + c) - f(t)).abs())
                    .fold(0.0, f64::max);
                // best ellipse inside the pole
                let bound = (1..200)
                    .map(|i| 1.2 + (parameter(a) - 1.2) * i as f64 / 200.0)
                    .map(|r| chebyshev(1.0 / (a - 0.5 * (r + 1.0 / r)), r, N - 1))
                    .fold(f64::MAX, f64::min);
                if err > 1e-14 {
                    ratio.add(err, bound);
                }
            }
        }
        let mut ratio = Ratio::NEW;
        check::<4>(&mut ratio);
        check::<7>(&mut ratio);
        check::<10>(&mut ratio);
        println!("interpolation error of 1/(a - t) over its bound: {ratio:.3?}");
        assert!(ratio.above <= 0.1 && ratio.below > 0.01 && ratio.n > 10);
    }
}
