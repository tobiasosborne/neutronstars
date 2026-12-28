//! Rigorous bounds for the certified one-dimensional maps.
//!
//! DERIVATION.md, theorems 4 and 8. Everything geometric is built from
//!   `A(eta; x) = int_0^eta V'(x sin c / sin eta) dc`,
//! `V` the inverse of `v sqrt(1-v)`. All Taylor coefficients of `V'` are
//! positive, so for complex `eta = a + i b`
//!   `|A - eta| <= |eta| g(x rho)`, `g = V' - 1`,
//! `rho = 1` for `a <= pi/2`, else `rho = cosh b / |sin eta|`.
//! A degree-n Chebyshev interpolant of `f` on a piece errs by at most
//! `4 M r^-n / (r - 1)` when `|f| <= M` on the ellipse of parameter `r`.

/// `3 sqrt(3)/2` is the critical impact parameter in r_g; this is its inverse.
pub const X_CRIT: f64 = 0.384_900_179_459_750_5;

/// `V(x)`: the smaller solution of `v sqrt(1 - v) = x`, 0 <= x < X_CRIT:
/// `v = 1/3 + (2/3) cos((t + 4 pi)/3)`, `sin(t/2) = x / X_CRIT`.
pub fn small_v(x: f64) -> f64 {
    assert!((0.0..X_CRIT).contains(&x), "x = {x} outside [0, {X_CRIT})");
    let t = 2.0 * (x / X_CRIT).asin();
    1.0 / 3.0 + 2.0 / 3.0 * ((t + 4.0 * std::f64::consts::PI) / 3.0).cos()
}

/// Upper bounds of `(g, g2)`: `V'(x) - 1` and `(V'(x) - 1 - x)/x^2`, both
/// increasing in x because all Taylor coefficients are positive.
pub fn excess(x: f64) -> (f64, f64) {
    if x < 1e-3 {
        // coefficients binom((3m-1)/2, m): 1, 1, 15/8, 4, 1155/128; the tail
        // for x < 1e-3 is below 25 x^5, included in the last coefficients
        let g2 = 1.875 + x * (4.0 + x * 9.1);
        return (x + x * x * g2, g2);
    }
    let v = small_v(x);
    let g = ((1.0 - v).sqrt() / (1.0 - 1.5 * v) - 1.0) * (1.0 + 1e-9);
    (g, (g - x) / (x * x) + 1e-8)
}

/// Bounds on a cell of the ellipse boundary: `w` lies in the disc of radius
/// `r` about `(re, im)`.
struct Cell {
    /// upper bounds of |w|, |1 - w^2| and lower bound of |1 - w^2|
    w: f64,
    s2_hi: f64,
    s2_lo: f64,
    re_lo: f64,
    r: f64,
    re: f64,
    im: f64,
}
impl Cell {
    fn new(re: f64, im: f64, r: f64) -> Cell {
        let (m, p) = ((1.0 - re).hypot(im), (1.0 + re).hypot(im));
        Cell {
            w: re.hypot(im) + r,
            s2_hi: (m + r) * (p + r),
            s2_lo: ((m - r) * (p - r)).max(0.0),
            re_lo: re - r,
            r,
            re,
            im,
        }
    }
    /// Upper bounds on `eta = a + i b` with `cos eta = w`: `(b, |eta|, D, D2)`,
    /// `D >= |int_0^eta g(x sin c/sin eta) dc|` and `D2` the same with `g2`.
    ///
    /// On the straight path `c = t eta`, `|sin c|^2 = sin^2(t a) + sinh^2(t b)`,
    /// so with `r(t) = |sin(t eta)/sin eta|` the integral is at most
    /// `|eta| int g(x r(t)) dt`, taken here as an upper Riemann sum.
    fn path(&self, x: f64) -> Result<(f64, f64, f64, f64), No> {
        // cosh 2b = |cos|^2 + |sin|^2
        let ch2 = (self.w * self.w + self.s2_hi).max(1.0);
        let b = 0.5 * (ch2 + (ch2 * ch2 - 1.0).sqrt()).ln();
        let half_pi = std::f64::consts::FRAC_PI_2;
        let a_hi = if self.re_lo >= 0.0 { half_pi } else { self.re_lo.max(-1.0).acos() };
        let re_hi = self.re + self.r;
        let a_lo = if re_hi >= 0.0 { re_hi.min(1.0).acos() } else { half_pi };
        let abs = a_hi.hypot(b);
        if self.s2_lo <= 1e-12 {
            // sin eta = 0: singular when eta is near pi, removable near 0
            return Err(if self.re < 0.0 { No::Singular } else { No::Removable });
        }
        const T: usize = 12;
        let (mut d, mut d2) = (0.0, 0.0);
        for i in 0..T {
            let (t0, t1) = (i as f64 / T as f64, (i + 1) as f64 / T as f64);
            let (p, q) = (t0 * a_lo, t1 * a_hi);
            let s = if p <= half_pi && q >= half_pi { 1.0 } else { p.sin().max(q.sin()) };
            let mut r = ((s * s + (t1 * b).sinh().powi(2)) / self.s2_lo).sqrt();
            if self.re_lo >= 0.0 {
                r = r.min(1.0); // |sin(t eta)| grows with t while a <= pi/2
            }
            let y = x * r * SLOP;
            if !(y < X_CRIT * (1.0 - 1e-9)) {
                return Err(No::Singular);
            }
            let (g, g2) = excess(y);
            d += g;
            d2 += g2;
        }
        Ok((b, abs, abs * d / T as f64, abs * d2 / T as f64))
    }
}

/// Number of arcs of the half ellipse.
const CELLS: usize = 20;
/// Covers the rounding of the bound evaluation itself.
const SLOP: f64 = 1.0 + 1e-9;

/// Why an ellipse gives no bound.
enum No {
    /// It reaches a true singularity: every larger one does too.
    Singular,
    /// Its boundary passes a removable singularity (`sin eta = 0`, a ray
    /// through the centre); a larger ellipse can be fine.
    Removable,
}

fn on_ellipse(lo: f64, hi: f64, r: f64, mut f: impl FnMut(&Cell) -> Result<(), No>) -> Result<(), No> {
    let (c, h) = (0.5 * (lo + hi), 0.5 * (hi - lo));
    let (ax, by) = (0.5 * h * (r + 1.0 / r), 0.5 * h * (r - 1.0 / r));
    let step = std::f64::consts::PI / CELLS as f64;
    for i in 0..CELLS {
        let (s, co) = ((i as f64 + 0.5) * step).sin_cos();
        // |dw/dtheta| <= ax, so the arc lies within ax * step/2 of its midpoint
        f(&Cell::new(c + ax * co, by * s, ax * step * 0.5))?;
    }
    Ok(())
}

/// Truncation bounds of the interpolants of degree `n` on a piece.
#[derive(Clone, Copy, Debug)]
pub struct PieceBound {
    /// error of the unit vector: `|dC| + |dS| sin(xi)`
    pub direction: f64,
    /// error of the delay in units of `r_g/c` (star pieces)
    pub delay: f64,
    pub ellipse: f64,
}

fn chebyshev(m: f64, r: f64, n: usize) -> f64 {
    4.0 * m * SLOP * r.powi(-(n as i32)) / (r - 1.0)
}

/// Geometry of a frame that the bounds depend on.
#[derive(Clone, Copy, Debug)]
pub struct MapParams {
    /// `x_R = v_R sqrt(1-v_R)`, `x_c` the same at the camera
    pub x_r: f64,
    pub x_c: f64,
    /// `1 - (x_c/x_r)^2`
    pub delta2: f64,
}

/// Sky piece `[lo, hi]` in `Y = 1 - cos xi`; `cos eta = Y - 1`, `eta = pi - xi`.
fn sky_m(p: &MapParams, lo: f64, hi: f64, r: f64) -> Result<f64, No> {
    let (a, b) = (lo - 1.0, hi - 1.0);
    // largest sin eta on the real piece
    let s_max = if a * b <= 0.0 { 1.0 } else { (1.0 - a.abs().min(b.abs()).powi(2)).sqrt() };
    let mut m = 0f64;
    on_ellipse(a, b, r, |c| {
        let (im, _, d, _) = c.path(p.x_c)?;
        m = m.max((im + d).cosh() * (1.0 + s_max / c.s2_lo.sqrt()));
        Ok(())
    })?;
    Ok(m)
}

/// Star piece `[lo, hi]` in `w = cos alpha`: `(direction, delay)` maxima.
fn star_m(p: &MapParams, lo: f64, hi: f64, r: f64) -> Result<(f64, f64), No> {
    let kappa2 = 1.0 - p.delta2;
    // branch points of cos xi = sqrt(delta2 + kappa2 w^2) must lie outside
    let y2 = p.delta2 / kappa2;
    let ax = 0.5 * (hi - lo) * 0.5 * (r + 1.0 / r);
    if (lo * lo + y2).sqrt() + (hi * hi + y2).sqrt() <= 2.0 * ax * (1.0 + 1e-6) {
        return Err(No::Singular);
    }
    let s_max = (1.0 - lo * lo).sqrt();
    let (gc, g2c) = excess(p.x_c);
    let rest1 = p.x_r * excess(p.x_r).1;
    let (mut m, mut mt) = (0f64, 0f64);
    on_ellipse(lo, hi, r, |c| {
        if c.re_lo <= -0.95 {
            return Err(No::Singular); // ln(1 + w) of the delay
        }
        let (im, _, d, d2) = c.path(p.x_r)?;
        // xi: |sin|^2 = kappa2 |1-w^2|, |cos|^2 = |delta2 + kappa2 w^2|
        let cos2 = (p.delta2 + kappa2 * (c.re * c.re - c.im * c.im)).hypot(2.0 * kappa2 * c.re * c.im)
            + kappa2 * c.r * (2.0 * c.w);
        let ch2 = (cos2 + kappa2 * c.s2_hi).max(1.0);
        let bx = 0.5 * (ch2 + (ch2 * ch2 - 1.0).sqrt()).ln();
        let ax = std::f64::consts::FRAC_PI_2.hypot(bx);
        let ch = (im + bx + d + ax * gc).cosh();
        let s_lo = c.s2_lo.sqrt();
        m = m.max(ch * (1.0 + s_max / s_lo));
        // delay minus its value at w = 1, theorem 3 in series form
        let one_minus = (1.0 - c.re).hypot(c.im) + c.r;
        let sc = kappa2 * c.s2_hi; // |1 - cos xi| <= kappa2 |1-w^2| since |1 + cos xi| >= 1
        let t = sc / p.x_c + one_minus / p.x_r + sc + one_minus / (1.0 + c.re_lo.min(1.0))
            + p.x_r / s_lo * (d2 + ax * g2c)
            + rest1;
        mt = mt.max(t);
        Ok(())
    })?;
    Ok((m, mt))
}

/// Try ellipses from the largest that reaches the nearest singularity down.
/// `target`: stop at the first that is good enough.
fn best(n: usize, r_max: f64, target: f64, m: impl Fn(f64) -> Result<(f64, f64), No>) -> PieceBound {
    let mut out = PieceBound { direction: f64::INFINITY, delay: f64::INFINITY, ellipse: 1.0 };
    for k in [0.7, 0.85, 0.55, 0.93, 0.4, 0.78, 0.62, 0.3, 0.97, 0.2] {
        let r = k * r_max;
        if r <= 1.2 {
            continue;
        }
        if let Ok((md, mt)) = m(r) {
            let d = chebyshev(md, r, n);
            if d < out.direction {
                out = PieceBound { direction: d, delay: chebyshev(mt, r, n), ellipse: r };
            }
            if d <= target {
                break;
            }
        }
    }
    out
}

/// Ellipse parameter for which the sum of the distances to the foci is `s`
/// half-lengths times two.
fn parameter(s: f64) -> f64 {
    s + (s * s - 1.0).max(0.0).sqrt()
}

/// Star coordinate of the critical ray on the second sheet, `-cos alpha`.
pub fn w_crit(p: &MapParams) -> f64 {
    let q = p.x_r / X_CRIT;
    ((1.0 - q) * (1.0 + q)).sqrt()
}
/// `Y = 1 - cos xi` of the critical ray and of the limb, `limb - crit`.
pub fn y_crit_limb(p: &MapParams) -> (f64, f64, f64) {
    let y = |s2: f64| s2 / (1.0 + (1.0 - s2).sqrt());
    let (sc, sl) = ((p.x_c / X_CRIT).powi(2), (p.x_c / p.x_r).powi(2));
    // difference without cancellation: cos_c - cos_l = (s_l - s_c)/(cos_c + cos_l)
    let gap = (p.x_c / p.x_r).powi(2) * w_crit(p).powi(2) / ((1.0 - sc).sqrt() + (1.0 - sl).max(0.0).sqrt());
    (y(sc), y(sl), gap)
}

pub fn sky_piece(p: &MapParams, lo: f64, hi: f64, n: usize, target: f64) -> PieceBound {
    let h = 0.5 * (hi - lo);
    let (_, yl, gap) = y_crit_limb(p);
    let r_max = parameter(((0.5 * (lo + hi) - yl) + gap) / h).min(1e6);
    best(n, r_max, target, |r| sky_m(p, lo, hi, r).map(|m| (m, 0.0)))
}
pub fn star_piece(p: &MapParams, lo: f64, hi: f64, n: usize, target: f64) -> PieceBound {
    let h = 0.5 * (hi - lo);
    let y2 = p.delta2 / (1.0 - p.delta2);
    let branch = ((lo * lo + y2).sqrt() + (hi * hi + y2).sqrt()) / (2.0 * h);
    let r_max = parameter(branch.min((0.5 * (lo + hi) + w_crit(p)) / h)).min(1e6);
    best(n, r_max, target, |r| star_m(p, lo, hi, r))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn print_bounds_for_a_typical_frame() {
        let v = |v: f64| v * (1.0 - v).sqrt();
        let (r, c) = (v(0.327), v(0.0393));
        let p = MapParams { x_r: r, x_c: c, delta2: 1.0 - (c / r).powi(2) };
        for m in [8.0, 16.0, 32.0] {
            for i in [0.0, 1.0, 3.0, m / 2.0, m - 2.0, m - 1.0] {
                let b = star_piece(&p, i / m, (i + 1.0) / m, 8, 0.0);
                println!("m {m} piece {i}: {b:?}");
            }
        }
    }
}
