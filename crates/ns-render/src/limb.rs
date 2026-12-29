//! Exact integrals over (convex polygon) ∩ (unit disc).
//!
//! The star's limb is a circle on the camera's sky, so in the gnomonic plane
//! around its axis it is the unit circle and pixels are polygons. Emergent
//! intensity is smooth in mu, and mu = h S with h = sqrt(1 - r^2) (the
//! hemisphere over the disc) and S smooth. The pixel mean of A + B mu + C mu^2
//! therefore needs three moments, all elementary: the area, the volume under
//! the hemisphere, and the integral of h^2. Derivation from Green's theorem in
//! `worklog/2026-12-28-render.md`; checked against adaptive cubature.

/// Moments of polygon ∩ unit disc.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Moments {
    pub area: f64,
    /// Integral of h = sqrt(1 - r^2).
    pub h1: f64,
    /// Integral of h^2.
    pub h2: f64,
    /// First moments of the area.
    pub mx: f64,
    pub my: f64,
}

/// Antiderivative, in the coordinate s along a line at distance d > 0 from the
/// centre, of (1 - d^2 - s^2)^{3/2} d/(d^2 + s^2).
#[inline]
fn j_line(s: f64, d: f64, a2: f64) -> f64 {
    let n = (a2 - s * s).max(0.0).sqrt();
    let asin = s.atan2(n);
    s.atan2(d * n) - d * asin - 0.5 * d * (s * n + a2 * asin)
}

#[inline]
fn sector(m: &mut Moments, p: (f64, f64), q: (f64, f64)) {
    // Signed angle from p to q, below pi because the polygon is convex and
    // each edge subtends less than pi.
    let phi = (p.0 * q.1 - p.1 * q.0).atan2(p.0 * q.0 + p.1 * q.1);
    let (np, nq) = (p.0.hypot(p.1), q.0.hypot(q.1));
    m.area += 0.5 * phi;
    m.h1 += phi / 3.0;
    m.h2 += 0.25 * phi;
    m.mx += (q.1 / nq - p.1 / np) / 3.0;
    m.my += (p.0 / np - q.0 / nq) / 3.0;
}

/// Contribution of the triangle (origin, p, q), both points inside the disc.
#[inline]
fn triangle(m: &mut Moments, p: (f64, f64), q: (f64, f64)) {
    let cr = p.0 * q.1 - p.1 * q.0;
    let (ex, ey) = (q.0 - p.0, q.1 - p.1);
    let len = ex.hypot(ey);
    if len == 0.0 {
        return;
    }
    let area = 0.5 * cr;
    m.area += area;
    m.mx += area * (p.0 + q.0) / 3.0;
    m.my += area * (p.1 + q.1) / 3.0;
    let r2 = cr / 12.0 * (p.0 * p.0 + p.1 * p.1 + p.0 * q.0 + p.1 * q.1 + q.0 * q.0 + q.1 * q.1);
    m.h2 += area - r2;
    let d = cr.abs() / len;
    if d == 0.0 {
        return;
    }
    let a2 = (1.0 - d * d).max(0.0);
    let (s0, s1) = ((p.0 * ex + p.1 * ey) / len, (q.0 * ex + q.1 * ey) / len);
    let phi = (s1 / d).atan() - (s0 / d).atan();
    m.h1 += cr.signum() * (phi - (j_line(s1, d, a2) - j_line(s0, d, a2))) / 3.0;
}

/// Moments of a convex polygon (either orientation) intersected with the disc.
pub fn moments(poly: &[(f64, f64)]) -> Moments {
    let mut m = Moments::default();
    let mut orient = 0.0;
    for (i, &p) in poly.iter().enumerate() {
        let q = poly[(i + 1) % poly.len()];
        orient += p.0 * q.1 - p.1 * q.0;
        let (ex, ey) = (q.0 - p.0, q.1 - p.1);
        let (a, b, c) = (ex * ex + ey * ey, p.0 * ex + p.1 * ey, p.0 * p.0 + p.1 * p.1 - 1.0);
        let disc = b * b - a * c;
        if a == 0.0 {
            continue;
        }
        if disc <= 0.0 {
            sector(&mut m, p, q);
            continue;
        }
        let sq = disc.sqrt();
        let (t0, t1) = ((-b - sq) / a, (-b + sq) / a);
        if t1 <= 0.0 || t0 >= 1.0 {
            sector(&mut m, p, q);
            continue;
        }
        let at = |t: f64| (p.0 + t * ex, p.1 + t * ey);
        let (e, l) = (if t0 > 0.0 { at(t0) } else { p }, if t1 < 1.0 { at(t1) } else { q });
        if t0 > 0.0 {
            sector(&mut m, p, e);
        }
        triangle(&mut m, e, l);
        if t1 < 1.0 {
            sector(&mut m, l, q);
        }
    }
    if orient < 0.0 {
        m = Moments { area: -m.area, h1: -m.h1, h2: -m.h2, mx: -m.mx, my: -m.my };
    }
    m
}

/// [`moments`] of a quadrilateral cell no wider than 0.71 `step`, without
/// transcendental functions where the limb does not come near. None when the
/// cell lies outside the disc. Further than 1.5 steps inside, h is smooth
/// across the cell and 2 x 2 Gauss points give its integral to 4e-6.
#[inline(always)]
pub fn cell_moments(p: &[(f64, f64); 4], step: f64) -> Option<Moments> {
    let r2 = p.map(|(x, y)| x * x + y * y);
    let (lo, hi) = (r2.iter().copied().fold(f64::MAX, f64::min), r2.iter().copied().fold(0.0, f64::max));
    if hi > (1.0 + 0.75 * step).powi(2) {
        return None;
    }
    if !(hi < (1.0 - 1.5 * step).max(0.0).powi(2) && lo > 0.0) {
        return Some(moments(p));
    }
    let area = polygon_area(p);
    // 1/2 -+ 1/(2 sqrt 3)
    const G: [f64; 2] = [0.211_324_865_405_187_1, 0.788_675_134_594_812_9];
    let mut m = Moments { area, ..Moments::default() };
    for v in G {
        for u in G {
            let w = [(1.0 - u) * (1.0 - v), u * (1.0 - v), u * v, (1.0 - u) * v];
            let at = |f: fn(&(f64, f64)) -> f64| w[0] * f(&p[0]) + w[1] * f(&p[1]) + w[2] * f(&p[2]) + w[3] * f(&p[3]);
            let (x, y) = (at(|p| p.0), at(|p| p.1));
            let h2 = 1.0 - x * x - y * y;
            m.h1 += 0.25 * area * h2.sqrt();
            m.h2 += 0.25 * area * h2;
            m.mx += 0.25 * area * x;
            m.my += 0.25 * area * y;
        }
    }
    Some(m)
}

/// Unsigned area of a polygon.
pub fn polygon_area(poly: &[(f64, f64)]) -> f64 {
    let s: f64 = (0..poly.len()).map(|i| (poly[i], poly[(i + 1) % poly.len()])).map(|(p, q)| p.0 * q.1 - p.1 * q.0).sum();
    0.5 * s.abs()
}
