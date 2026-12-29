//! Diffusion of the two modes with angle-averaged opacities: first estimate, scale and preconditioner of the
//! scattering iteration. Nothing here enters a result: the iteration converges to the transfer solution whatever the
//! preconditioner is, only its number of steps changes.
//!
//! Averaging the even-parity form of rt.two-mode-transfer-val over angle with u_j = J_j gives, for modes j and k != j,
//!   -(D_j J_j')' + mass (kappa_j + X) J_j - mass X J_k = mass kappa_j B/2,
//!   D_j = <mu^2/(chi_j m)>,  E_ja = 3/2 <e_ja^2>,  X = 2/3 sum_a s_a E_Xa E_Oa.
//! The elimination keeps each symmetric 2 x 2 block as (coupling, row sums), all of them positive, and never subtracts.
//! Every value has full relative accuracy even where the light has decayed by a hundred powers of ten.
use crate::lines::LineSet;
use crate::simd::{Num, V};
use crate::transfer::{FLOOR, LineSys, Nodes};

type Pair = [f64; 2];
/// Symmetric 2 x 2 matrix with nonnegative elements (a, b; b, d).
#[derive(Clone, Copy, Default)]
struct Sym {
    a: f64,
    b: f64,
    d: f64,
}
impl Sym {
    #[inline(always)]
    fn mul(&self, x: Pair) -> Pair {
        [self.a * x[0] + self.b * x[1], self.b * x[0] + self.d * x[1]]
    }
    /// Inverse of the matrix with off-diagonal element -o and row sums r.
    #[inline(always)]
    fn inverse(o: f64, r: Pair) -> Sym {
        let i = 1.0 / (r[0] * r[1] + o * (r[0] + r[1]));
        Sym { a: (o + r[1]) * i, b: o * i, d: (o + r[0]) * i }
    }
}

/// Factorised diffusion operator of one frequency.
pub struct Diffusion {
    /// E_ja, [node][mode][a]
    e: Vec<[[f64; 3]; 2]>,
    /// mass s_a 2/3: scattering source per moment
    s: Vec<[f64; 3]>,
    /// mass kappa_j B/2
    thermal: Vec<Pair>,
    /// inverse pivots, and the coupling of node i to node i + 1
    inv: Vec<Sym>,
    next: Vec<Sym>,
}

impl Diffusion {
    pub fn new<S: Num>(n: &Nodes, l: &LineSys<S>) -> Diffusion {
        crate::simd::assert_cpu();
        let nq = n.nq;
        // [node][mode]: kappa, 1/D, E
        let mut kap = vec![[0.0; 2]; nq];
        let mut res = vec![[0.0; 2]; nq];
        let mut e = vec![[[0.0; 3]; 2]; nq];
        unsafe { averages(n, l, &mut kap, &mut res, &mut e) };
        let pj: f64 = l.lines.chunks.iter().zip(&l.pj).map(|(c, p)| (c.w * *p).hsum()).sum();
        let mut s = vec![[0.0; 3]; nq];
        let mut thermal = vec![[0.0; 2]; nq];
        let mut inv = vec![Sym::default(); nq];
        let mut next = vec![Sym::default(); nq];
        // rest of the elimination: coupling and row sums. The surface loses <mu> J = J/2 per mode.
        let (mut o, mut r) = (0.0, [0.5; 2]);
        for q in 0..nq {
            let m = n.mass[q];
            for a in 0..3 {
                s[q][a] = m * n.sc[q][a] / 1.5;
                o += s[q][a] * e[q][0][a] * e[q][1][a];
            }
            for j in 0..2 {
                thermal[q][j] = m * kap[q][j] * n.bh[q];
                r[j] += m * kap[q][j];
            }
            if q + 1 == nq {
                inv[q] = Sym::inverse(o, [r[0] + 0.5, r[1] + 0.5]);
                break;
            }
            let interface = n.split.is_some_and(|k| k * crate::quad::P == q);
            if interface {
                // half-range exchange of the modes with probability 1 - P_jump, no resistance of its own
                const G: f64 = 4.0;
                let c = Sym { a: G * pj, b: G * (1.0 - pj), d: G * pj };
                let i = Sym::inverse(o, [r[0] + G, r[1] + G]);
                let ci = [c.mul([i.a, i.b]), c.mul([i.b, i.d])];
                o = ci[0][0] * c.b + ci[1][0] * c.d;
                r = c.mul(i.mul(r));
                (inv[q], next[q]) = (i, c);
            } else {
                let dx = n.x[q + 1] - n.x[q];
                let g = [0, 1].map(|j| 2.0 / (dx * (res[q][j] + res[q + 1][j])));
                let i = Sym::inverse(o, [r[0] + g[0], r[1] + g[1]]);
                let t = i.mul(r);
                o = g[0] * i.b * g[1];
                r = [g[0] * t[0], g[1] * t[1]];
                (inv[q], next[q]) = (i, Sym { a: g[0], b: 0.0, d: g[1] });
            }
        }
        Diffusion { e, s, thermal, inv, next }
    }

    /// J of both modes for the given sources, in place.
    fn solve(&self, j: &mut [Pair]) {
        let nq = j.len();
        for q in 0..nq - 1 {
            let t = self.next[q].mul(self.inv[q].mul(j[q]));
            j[q + 1][0] += t[0];
            j[q + 1][1] += t[1];
        }
        j[nq - 1] = self.inv[nq - 1].mul(j[nq - 1]);
        for q in (0..nq - 1).rev() {
            let t = self.next[q].mul(j[q + 1]);
            j[q] = self.inv[q].mul([j[q][0] + t[0], j[q][1] + t[1]]);
        }
    }

    /// Scattering moments of the thermal emission of the column over a base that emits B/2 per mode. Zero beyond the
    /// diagonal moments.
    pub fn estimate(&self, base: f64, nc: usize, x: &mut [f64]) {
        let mut j = self.thermal.clone();
        let last = j.last_mut().unwrap();
        last[0] += 0.5 * base;
        last[1] += 0.5 * base;
        self.solve(&mut j);
        x.fill(0.0);
        self.add_moments(&j, nc, x);
    }

    /// z = (1 - Lambda_d)^-1 r = r + (moments of the diffusing light that the source r emits)
    pub fn apply(&self, r: &[f64], nc: usize, z: &mut [f64]) {
        let mut j: Vec<Pair> = vec![[0.0; 2]; self.s.len()];
        for (q, j) in j.iter_mut().enumerate() {
            for a in 0..3 {
                let t = self.s[q][a] * r[q * nc + a];
                j[0] += self.e[q][0][a] * t;
                j[1] += self.e[q][1][a] * t;
            }
        }
        self.solve(&mut j);
        z.copy_from_slice(r);
        self.add_moments(&j, nc, z);
    }
    fn add_moments(&self, j: &[Pair], nc: usize, z: &mut [f64]) {
        for (q, j) in j.iter().enumerate() {
            for a in 0..3 {
                z[q * nc + a] += self.e[q][0][a] * j[0] + self.e[q][1][a] * j[1];
            }
        }
    }
}

/// Angle averages of the opacities (absorption, 1/<mu^2/(chi m)>) and of 3/2 e_a^2.
#[target_feature(enable = "avx2,fma")]
fn averages<S: Num>(n: &Nodes, l: &LineSys<S>, kap: &mut [Pair], res: &mut [Pair], e: &mut [[[f64; 3]; 2]]) {
    let nq = n.nq;
    let lines: &LineSet<S> = &l.lines;
    for ch in &lines.chunks {
        let (w, w2, w3) = (ch.w, ch.w * ch.mu * ch.mu, ch.w * V::set(1.5));
        for j in 0..2 {
            let k = (2 * ch.col + j) * nq;
            for q in 0..nq {
                kap[q][j] += (w * l.kap[k + q].v()).hsum();
                res[q][j] += (w2 / (l.chi[k + q].v() * V::set(n.m[q]) + V::set(FLOOR))).hsum();
                for a in 0..3 {
                    let t = l.e[k + q][a].v();
                    e[q][j][a] += (w3 * t * t).hsum();
                }
            }
        }
    }
    for r in res.iter_mut() {
        r[0] = 1.0 / r[0];
        r[1] = 1.0 / r[1];
    }
}
