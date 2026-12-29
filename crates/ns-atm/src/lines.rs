//! Direction sets. A "line" is the pair of rays (k, -k); opacities, mode vectors and the
//! scattering source are even under k -> -k, so lines in one half space suffice for any
//! field inclination. The quadrature lives in the frame of B, where opacities depend on
//! c = |cos theta_kB| only, with break points where a ring of constant c touches the horizon.
use crate::quad::gauss_legendre;
use crate::simd::{Num, L, V};
use std::f64::consts::PI;

#[derive(Clone, Copy, Debug)]
pub struct Chunk {
    /// opacity column
    pub col: usize,
    /// |cos theta| to the surface normal
    pub mu: V,
    /// weight; the weights of one mode sum to 1 over the hemisphere
    pub w: V,
    /// cos phi_B, cos 2 phi_B about B
    pub y1: V,
    pub y2: V,
}

#[derive(Clone, Debug)]
pub struct LineSet<S> {
    /// cos theta_kB of each opacity column
    pub cols: Vec<S>,
    pub chunks: Vec<Chunk>,
    /// 3 scattering moments when the field is normal (or absent), 6 when inclined
    pub ncomp: usize,
}

/// Everything about one ray that the transfer needs: (c, mu, cos phi_B, cos 2phi_B).
pub fn line_of(mu: f64, phi: f64, theta_bn: f64) -> (f64, f64, f64, f64) {
    let s = (1.0 - mu * mu).max(0.0).sqrt();
    let (st, ct) = theta_bn.sin_cos();
    // B-frame axes: z' = B, x' = n projected perpendicular to B reversed: x' = (ct, 0, -st), y' = y
    let (kx, ky, kz) = (s * phi.cos(), s * phi.sin(), mu);
    let c = kx * st + kz * ct;
    let xb = kx * ct - kz * st;
    let sb = (xb * xb + ky * ky).sqrt();
    let mut cp = if sb > 1e-14 { xb / sb } else { 1.0 };
    if c < 0.0 {
        cp = -cp; // k -> -k
    }
    (c.abs().min(1.0), mu, cp, 2.0 * cp * cp - 1.0)
}

/// Smoothstep-mapped Gauss rule on [a, b]: algebraic end-point behaviour is damped at both ends.
fn mapped(n: usize, a: f64, b: f64) -> Vec<(f64, f64)> {
    let (z, w) = gauss_legendre(n, 0.0, 1.0);
    z.iter().zip(&w).map(|(&z, &w)| (a + (b - a) * z * z * (3.0 - 2.0 * z), (b - a) * w * 6.0 * z * (1.0 - z))).collect()
}

impl LineSet<V> {
    /// Field along the normal, or no field: rings coincide with constant mu. `n` rounds up to a multiple of `L`.
    pub fn aligned(n: usize) -> Self {
        Self::aligned_from(&mapped(n.div_ceil(L) * L, 0.0, 1.0))
    }
    /// Plain Gauss-Legendre on (0, 1) (double Gauss).
    pub fn double_gauss(n: usize) -> Self {
        let (x, w) = gauss_legendre(n.div_ceil(L) * L, 0.0, 1.0);
        Self::aligned_from(&x.into_iter().zip(w).collect::<Vec<_>>())
    }
    fn aligned_from(r: &[(f64, f64)]) -> Self {
        let mut cols = vec![];
        let mut chunks = vec![];
        for c in r.chunks(L) {
            let x: Vec<f64> = c.iter().map(|p| p.0).collect();
            let w: Vec<f64> = c.iter().map(|p| p.1).collect();
            chunks.push(Chunk { col: cols.len(), mu: V::from_lanes(&x), w: V::from_lanes(&w), y1: V::default(), y2: V::default() });
            cols.push(V::from_lanes(&x));
        }
        LineSet { cols, chunks, ncomp: 3 }
    }
    /// Arbitrary rays without weight (emergent intensities, specular partners). Padded by repeating the last ray.
    pub fn rays(dirs: &[(f64, f64)], theta_bn: f64, ncomp: usize) -> Self {
        let l: Vec<_> = dirs.iter().map(|&(m, p)| line_of(m, p, theta_bn)).collect();
        let mut cols = vec![];
        let mut chunks = vec![];
        for c in l.chunks(L) {
            let g = |f: fn(&(f64, f64, f64, f64)) -> f64| {
                let mut v = V::default();
                for i in 0..L {
                    v.0[i] = f(&c[i.min(c.len() - 1)]);
                }
                v
            };
            chunks.push(Chunk { col: cols.len(), mu: g(|x| x.1), w: V::default(), y1: g(|x| x.2), y2: g(|x| x.3) });
            cols.push(g(|x| x.0));
        }
        LineSet { cols, chunks, ncomp }
    }
}

impl LineSet<f64> {
    /// Inclined field: `nc` rings in c, `nphi` azimuths on (0, pi) (mirror symmetry about the B-n plane) on rings that
    /// cross the horizon and half as many on the others.
    pub fn inclined(nc: usize, nphi: usize, theta_bn: f64) -> Self {
        assert!(theta_bn > 0.0 && theta_bn <= PI / 2.0 + 1e-12, "LineSet::inclined: theta_Bn = {theta_bn}");
        let nphi = nphi.div_ceil(L) * L;
        let (st, ct) = theta_bn.sin_cos();
        // Rings with c < sin T cross the horizon, rings with c > sin T do not. The share of the first kind follows
        // the width of their panel, so that the limit T -> 0 is that of the aligned rule; the narrow beam along B
        // keeps at least half of the rings.
        let lo = 5.min(nc / 2);
        let n1 = if ct < 1e-9 { nc } else { ((nc as f64 * (0.15 + 0.6 * st)).round() as usize).clamp(2.min(nc / 2), nc - lo) };
        let mut rings: Vec<(f64, f64, bool)> = mapped(n1, 0.0, st).into_iter().map(|(c, w)| (c, w, true)).collect();
        if ct >= 1e-9 {
            rings.extend(mapped(nc - n1, st, 1.0).into_iter().map(|(c, w)| (c, w, false)));
        }
        let mut cols = vec![];
        let mut chunks = vec![];
        for (c, wc, crosses) in rings {
            // without a horizon the azimuthal dependence is smooth and the midpoint rule converges exponentially
            let nphi = if crosses { nphi } else { (nphi / 2).div_ceil(L) * L };
            let s = (1.0 - c * c).max(0.0).sqrt();
            let mut ph: Vec<(f64, f64)> = vec![];
            if crosses {
                // mu = c cosT - s sinT cos(phi_B) with x' = (cosT, 0, -sinT)
                let p0 = (c * ct / (s * st)).clamp(-1.0, 1.0).acos();
                for (a, b) in [(0.0, p0), (p0, PI)] {
                    let (x, w) = gauss_legendre(nphi / 2, a, b);
                    ph.extend(x.into_iter().zip(w.into_iter().map(|w| w / PI)));
                }
            } else {
                ph.extend((0..nphi).map(|i| (PI * (i as f64 + 0.5) / nphi as f64, 1.0 / nphi as f64)));
            }
            for p in ph.chunks(L) {
                let f = |g: &dyn Fn(f64, f64) -> f64| V::from_lanes(&p.iter().map(|&(a, w)| g(a, w)).collect::<Vec<_>>());
                chunks.push(Chunk {
                    col: cols.len(),
                    mu: f(&|a, _| (c * ct - s * st * a.cos()).abs()),
                    w: f(&|_, w| w * wc),
                    y1: f(&|a, _| a.cos()),
                    y2: f(&|a, _| (2.0 * a).cos()),
                });
            }
            cols.push(c);
        }
        LineSet { cols, chunks, ncomp: 6 }
    }
}

impl<S: Num> LineSet<S> {
    /// Specular partners of all lines as (mu, phi) of the ray whose reverse is incident on the base:
    /// for the upward ray (mu, phi) the incident ray is (-mu, phi), whose reverse is (mu, phi + pi).
    pub fn partners(&self, theta_bn: f64) -> Vec<(f64, f64)> {
        let (st, ct) = theta_bn.sin_cos();
        let mut out = vec![];
        for ch in &self.chunks {
            for i in 0..L {
                let c = self.cols[ch.col].lane(i);
                let s = (1.0 - c * c).max(0.0).sqrt();
                let cp = ch.y1.0[i];
                let sp = (1.0 - cp * cp).max(0.0).sqrt();
                let (mut kx, mut ky, kz) = (c * st + s * cp * ct, s * sp, c * ct - s * cp * st);
                if kz < 0.0 {
                    kx = -kx;
                    ky = -ky;
                }
                out.push((ch.mu.0[i], if ncomp_aligned(self.ncomp) { 0.0 } else { ky.atan2(kx) + PI }));
            }
        }
        out
    }
}
fn ncomp_aligned(n: usize) -> bool {
    n == 3
}

#[cfg(test)]
mod tests {
    use super::*;
    fn integrate<S: Num>(l: &LineSet<S>, f: impl Fn(f64, f64, f64, f64) -> f64) -> f64 {
        l.chunks
            .iter()
            .flat_map(|c| (0..L).map(move |i| (c, i)))
            .map(|(c, i)| c.w.0[i] * f(l.cols[c.col].lane(i), c.mu.0[i], c.y1.0[i], c.y2.0[i]))
            .sum()
    }
    #[test]
    fn inclined_quadrature_integrates_moments_of_the_normal() {
        for t in [0.05, 0.6, 1.2, PI / 2.0] {
            let l = LineSet::<f64>::inclined(16, 16, t);
            // <1> = 1, <mu> = 1/2, <mu^2> = 1/3 over the sphere, <c^2> = 1/3, <mu^2 c^2> = (1 + 2 cos^2 T)/15
            for (name, got, want) in [
                ("1", integrate(&l, |_, _, _, _| 1.0), 1.0),
                ("mu", integrate(&l, |_, m, _, _| m), 0.5),
                ("mu2", integrate(&l, |_, m, _, _| m * m), 1.0 / 3.0),
                ("c2", integrate(&l, |c, _, _, _| c * c), 1.0 / 3.0),
                ("mu2c2", integrate(&l, |c, m, _, _| m * m * c * c), (1.0 + 2.0 * t.cos().powi(2)) / 15.0),
                ("e^-1/mu", integrate(&l, |_, m, _, _| (-1.0 / m).exp()), 0.148495506775922),
            ] {
                println!("theta_Bn={t:.3} <{name}> expected {want:.9} computed {got:.9} err {:.1e}", got - want);
                assert!((got - want).abs() < 2e-5, "{name}");
            }
        }
    }
    #[test]
    fn line_of_agrees_with_ring_geometry() {
        let t = 0.7;
        let l = LineSet::<f64>::inclined(8, 8, t);
        let p = l.partners(t);
        for (k, (ch, i)) in l.chunks.iter().flat_map(|c| (0..L).map(move |i| (c, i))).enumerate() {
            // undo the specular rotation: (mu, phi) of the line itself
            let (c, mu, y1, y2) = line_of(p[k].0, p[k].1 - PI, t);
            assert!((c - l.cols[ch.col]).abs() < 1e-12 && (mu - ch.mu.0[i]).abs() < 1e-12, "{c} {}", l.cols[ch.col]);
            assert!((y1 - ch.y1.0[i]).abs() < 1e-9 && (y2 - ch.y2.0[i]).abs() < 1e-9, "{y1} {}", ch.y1.0[i]);
        }
    }
}
