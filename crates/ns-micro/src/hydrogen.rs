//! The hydrogen atom in a uniform magnetic field, at rest.
//!
//! Truth: `opacity.h-ground-state-transform`, `opacity.h-finite-mass-scaling`.
//!
//! For magnetic quantum number `m` write `psi = e^{im phi} Phi(rho) f`, with
//! `Phi = rho^|m| exp(-gamma rho^2/4)` the nodeless Landau function. `Phi` solves
//! the transverse problem exactly, so in atomic units and relative to
//! `E0 = gamma (|m| + m + 1)/2`
//!
//! ```text
//! <i|H - E0|j> = Int Phi^2 [ (1/2) grad f_i . grad f_j - f_i f_j / r ] dV
//! ```
//!
//! No field term survives. `f` is smooth in `r` (the nuclear cusp is linear in
//! `r`) and in `s = rho^2`, so high-order elements in `r` times polynomials in
//! `s` converge exponentially at every field strength.
//!
//! Inside `r* = sqrt(2 W/gamma)` the transverse variable is `x = s/r^2`, outside it
//! is `x = s/r*^2`; both cover all points with `Phi^2` above `e^{-W}`. Each radial
//! node carries its own polynomials, orthonormal under the weight at that radius.
//! With exterior complex scaling the same matrices give the continuum.

use crate::constants::ME_MP;
use crate::linalg::{Banded, C64, Num, c64, lowest_states, ql};
use crate::special::gauss_legendre;

/// Discretisation parameters.
#[derive(Clone, Copy, Debug)]
pub struct Mesh {
    /// Degree of the radial elements.
    pub p: usize,
    /// Number of transverse polynomials.
    pub k: usize,
    /// First element `[0, r_first]` in units of the magnetic length.
    pub r_first: f64,
    /// Ratio of successive element edges.
    pub ratio: f64,
    /// Longest element, in Bohr radii.
    pub h_max: f64,
    pub r_max: f64,
    /// Transverse cut: `Phi^2` is followed down to `exp(-w)`.
    pub w: f64,
    /// Exterior complex scaling: start radius and angle.
    pub ecs: Option<(f64, f64)>,
}
impl Default for Mesh {
    fn default() -> Self {
        Mesh { p: 9, k: 16, r_first: 0.5, ratio: 2.0, h_max: 8.0, r_max: 60.0, w: 42.0, ecs: None }
    }
}

/// Polynomials orthonormal under the transverse weight at one radius:
/// `sqrt(b[k+1]) p_{k+1} = (x - a[k]) p_k - sqrt(b[k]) p_{k-1}`.
#[derive(Clone, Debug)]
struct Poly {
    a: Vec<f64>,
    /// `sb[0] = 1/p_0`.
    sb: Vec<f64>,
}
impl Poly {
    /// Stieltjes procedure on a discrete measure.
    fn new(k: usize, x: &[f64], w: &[f64]) -> Poly {
        let mut p0 = vec![0.0; x.len()];
        let n0: f64 = w.iter().sum::<f64>().sqrt();
        let mut p1 = vec![1.0 / n0; x.len()];
        let (mut a, mut sb) = (vec![], vec![n0]);
        for _ in 0..k {
            let ak: f64 = p1.iter().zip(x).zip(w).map(|((p, x), w)| p * p * x * w).sum();
            let prev = if a.is_empty() { 0.0 } else { *sb.last().unwrap() };
            let mut p2: Vec<f64> = (0..x.len()).map(|i| (x[i] - ak) * p1[i] - prev * p0[i]).collect();
            let b = p2.iter().zip(w).map(|(p, w)| p * p * w).sum::<f64>().sqrt();
            p2.iter_mut().for_each(|p| *p /= b);
            a.push(ak);
            sb.push(b);
            p0 = p1;
            p1 = p2;
        }
        Poly { a, sb }
    }
    /// Gauss rule with `n` points. Christoffel weights keep relative accuracy
    /// in the far tail of the measure.
    fn gauss(&self, n: usize) -> Vec<(f64, f64)> {
        let (mut d, mut e) = (self.a[..n].to_vec(), self.sb[..n].to_vec());
        ql(&mut d, &mut e, &mut vec![vec![]; n]);
        let (mut v, mut dv) = (vec![0.0; n], vec![0.0; n]);
        d.iter()
            .map(|&x| {
                self.eval(n, x, &mut v, &mut dv);
                (x, 1.0 / v.iter().map(|p| p * p).sum::<f64>())
            })
            .collect()
    }
    /// Values and x-derivatives of the first `k` polynomials.
    fn eval(&self, k: usize, x: f64, v: &mut [f64], d: &mut [f64]) {
        v[0] = 1.0 / self.sb[0];
        d[0] = 0.0;
        for j in 1..k {
            let (vm, dm) = if j > 1 { (v[j - 2], d[j - 2]) } else { (0.0, 0.0) };
            let sm = if j > 1 { self.sb[j - 1] } else { 0.0 };
            v[j] = ((x - self.a[j - 1]) * v[j - 1] - sm * vm) / self.sb[j];
            d[j] = (v[j - 1] + (x - self.a[j - 1]) * d[j - 1] - sm * dm) / self.sb[j];
        }
    }
}

/// Transverse measure at real radius `r`, on Gauss-Legendre points in `z`:
/// `dc exp(-gamma s/2)` with `x = 1 - c^2` inside `r*`, and
/// `x = c^2`, `c dc exp(-W x)/sqrt(1 - s/r^2)` outside.
fn measure(gamma: f64, w: f64, r_star: f64, r: f64, base: &(Vec<f64>, Vec<f64>)) -> (Vec<f64>, Vec<f64>) {
    base.0
        .iter()
        .zip(&base.1)
        .map(|(g, wt)| {
            let c = 0.5 * (1.0 + g);
            if r <= r_star {
                let x = 1.0 - c * c;
                (x, 0.5 * wt * (-0.5 * gamma * r * r * x).exp())
            } else {
                let x = c * c;
                (x, 0.5 * wt * c * (-w * x).exp() / (1.0 - x * (r_star / r).powi(2)).sqrt())
            }
        })
        .unzip()
}

/// Finite-element space for one `|m|` and z-parity.
pub struct Space {
    pub gamma: f64,
    pub am: usize,
    pub odd: bool,
    mesh: Mesh,
    edges: Vec<f64>,
    /// Element nodes on [0, 1] and barycentric weights.
    nodes: Vec<f64>,
    bary: Vec<f64>,
    polys: Vec<Poly>,
    /// Start of each radial node's block of unknowns.
    start: Vec<usize>,
    pub dim: usize,
    r_star: f64,
}

/// Quadrature point data for one element: basis values and derivatives.
struct Tab<T> {
    /// Global indices of the element's functions.
    idx: Vec<usize>,
    /// Per point: `(dV exp(-gamma s/2), r, s, z)`.
    pt: Vec<(T, T, f64, T)>,
    /// Row per point: value, d/dr at fixed s, d/ds.
    f: Vec<T>,
    fr: Vec<T>,
    fs: Vec<T>,
}

impl Space {
    pub fn new(gamma: f64, am: usize, odd: bool, mesh: Mesh) -> Space {
        assert!(gamma > 0.0 && gamma.is_finite(), "Space::new: gamma = {gamma}");
        assert!(mesh.p >= 2 && mesh.k >= 2 && mesh.ratio > 1.0 && mesh.w > 10.0, "Space::new: bad mesh {mesh:?}");
        let r_star = (2.0 * mesh.w / gamma).sqrt();
        // Edges: geometric from r_first * a_m, with r* and the scaling radius on the mesh.
        let mut fixed = vec![r_star];
        if let Some((r0, th)) = mesh.ecs {
            assert!(r0 >= r_star && (0.0..0.7).contains(&th), "Space::new: scaling radius {r0} < r* = {r_star} or angle {th}");
            if r0 > r_star * 1.0001 {
                fixed.push(r0);
            }
        }
        fixed.push(mesh.r_max.max(r_star * 2.0));
        let mut edges = vec![0.0, mesh.r_first / gamma.sqrt()];
        for &f in &fixed {
            let from = *edges.last().unwrap();
            if f <= from * 1.0001 {
                continue;
            }
            // Smallest number of steps that respects ratio and h_max.
            let mut cur = from;
            let mut trial = vec![];
            while cur < f * 0.999_999 {
                cur = (cur * mesh.ratio).min(cur + mesh.h_max);
                trial.push(cur);
            }
            // Stretch so that the last one lands on f.
            let sc = ((f - from) / (cur - from)).min(1.0);
            edges.extend(trial.iter().map(|t| from + (t - from) * sc));
        }
        // Gauss-Lobatto nodes on [0, 1]: extrema of P_p plus the ends.
        let nodes = lobatto(mesh.p);
        let bary: Vec<f64> = (0..=mesh.p)
            .map(|i| 1.0 / (0..=mesh.p).filter(|&j| j != i).map(|j| nodes[i] - nodes[j]).product::<f64>())
            .collect();
        let nr = (edges.len() - 1) * mesh.p + 1;
        let base = gauss_legendre(4 * mesh.k + 40);
        let mut polys = Vec::with_capacity(nr);
        for i in 0..nr {
            let (e, l) = if i == nr - 1 { (edges.len() - 2, mesh.p) } else { (i / mesh.p, i % mesh.p) };
            let r = (edges[e] + (edges[e + 1] - edges[e]) * nodes[l]).max(1e-3 * edges[1]);
            let (x, mut w) = measure(gamma, mesh.w, r_star, r, &base);
            for (x, w) in x.iter().zip(&mut w) {
                let z2 = if r <= r_star { 1.0 - x } else { 1.0 - x * (r_star / r).powi(2) };
                *w *= x.powi(am as i32) * if odd { z2 } else { 1.0 };
            }
            polys.push(Poly::new(mesh.k, &x, &w));
        }
        // The value at the nucleus is one number; the outermost node is zero.
        let mut start = vec![0];
        for i in 0..nr {
            let n = if i == 0 { 1 } else if i == nr - 1 { 0 } else { mesh.k };
            start.push(start[i] + n);
        }
        let dim = start[nr];
        Space { gamma, am, odd, mesh, edges, nodes, bary, polys, start, dim, r_star }
    }

    /// Complex radius of the real mesh coordinate, and its derivative.
    fn path<T: Num>(&self, t: f64, cplx: &impl Fn(f64, f64) -> T) -> (T, T) {
        match self.mesh.ecs {
            Some((r0, th)) if t > r0 => {
                let (s, c) = th.sin_cos();
                (cplx(r0 + (t - r0) * c, (t - r0) * s), cplx(c, s))
            }
            _ => (T::re(t), T::re(1.0)),
        }
    }

    /// Transverse points that integrate every product of basis functions exactly:
    /// Gauss rule of the bare weight, with room for `s^|m| z^2` and `s` from the
    /// kinetic energy. The complex contour adds a slowly varying factor.
    fn nq(&self) -> usize {
        self.mesh.k + self.am / 2 + if self.mesh.ecs.is_some() { 8 } else { 3 }
    }

    fn table<T: Num>(&self, e: usize, nq: usize, cplx: &impl Fn(f64, f64) -> T) -> Tab<T> {
        let (p, k) = (self.mesh.p, self.mesh.k);
        let (lo, h) = (self.edges[e], self.edges[e + 1] - self.edges[e]);
        let inner = self.edges[e + 1] <= self.r_star * 1.000_000_1;
        // An even rule: an odd one would share the midpoint with the element nodes.
        let (rx, rw) = gauss_legendre((p + 7) & !1);
        let base = gauss_legendre(4 * nq + 40);
        let mut idx = vec![];
        let mut own = vec![];
        for i in 0..=p {
            let g = e * p + i;
            for j in 0..self.start[g + 1] - self.start[g] {
                idx.push(self.start[g] + j);
                own.push((i, j));
            }
        }
        let nb = idx.len();
        let np = rx.len() * nq;
        let mut tab = Tab { idx, pt: Vec::with_capacity(np), f: Vec::with_capacity(np * nb), fr: vec![], fs: vec![] };
        tab.fr.reserve(np * nb);
        tab.fs.reserve(np * nb);
        let (mut v, mut d) = (vec![vec![0.0; k]; p + 1], vec![vec![0.0; k]; p + 1]);
        for (gx, gw) in rx.iter().zip(&rw) {
            let y = 0.5 * (1.0 + gx);
            let t = lo + h * y;
            let (r, dr) = self.path(t, cplx);
            // Lagrange values and derivatives at y.
            let full: f64 = self.nodes.iter().map(|n| y - n).product();
            let l: Vec<f64> = (0..=p).map(|i| full * self.bary[i] / (y - self.nodes[i])).collect();
            let sum: f64 = self.nodes.iter().map(|n| 1.0 / (y - n)).sum();
            let dl: Vec<f64> = (0..=p).map(|i| l[i] * (sum - 1.0 / (y - self.nodes[i])) / h).collect();
            let (mx, mw) = measure(self.gamma, self.mesh.w, self.r_star, t, &base);
            for (x, cw) in Poly::new(nq, &mx, &mw).gauss(nq) {
                // (s, z, dV/(2 pi) over the measure, dx/ds, dx/dr at fixed s)
                let (s, z, jac, xs, xr) = if inner {
                    (t * t * x, r.scale((1.0 - x).max(0.0).sqrt()), r * r, 1.0 / (t * t), -2.0 * x / t)
                } else {
                    let s = self.r_star * self.r_star * x;
                    let z = (r * r - T::re(s)).root();
                    // dV = 2 pi (r/z) dr ds/2 per hemisphere; the measure holds t/z(t)
                    let real = (1.0 - s / (t * t)).max(0.0).sqrt();
                    (s, z, (r / z).scale(real * self.r_star * self.r_star), 1.0 / (self.r_star * self.r_star), 0.0)
                };
                let wt = 0.5 * gw * cw * h;
                tab.pt.push(((jac * dr).scale(wt), r, s, z));
                for i in 0..=p {
                    self.polys[e * p + i].eval(k, x, &mut v[i], &mut d[i]);
                }
                for &(i, j) in &own {
                    let (f, fx) = (v[i][j], d[i][j]);
                    tab.f.push(T::re(l[i] * f));
                    // d/dt = dr d/dr
                    tab.fr.push(T::re(dl[i] * f) / dr + T::re(l[i] * fx * xr));
                    tab.fs.push(T::re(l[i] * fx * xs));
                }
            }
        }
        tab
    }

    /// Half-bandwidth of all matrices of this space.
    fn band(&self) -> usize {
        (self.mesh.p + 1) * self.mesh.k
    }

    fn assemble<T: Num>(&self, cplx: impl Fn(f64, f64) -> T) -> (Banded<T>, Banded<T>) {
        let (mut hm, mut sm) = (Banded::zeros(self.dim, self.band()), Banded::zeros(self.dim, self.band()));
        for e in 0..self.edges.len() - 1 {
            let t = self.table(e, self.nq(), &cplx);
            let nb = t.idx.len();
            // K = sum_q F_a^T M_ab F_b with a, b in (f, f_r, f_s): build M F, then F^T (M F).
            let mut h = vec![T::default(); nb * nb];
            let mut s = vec![T::default(); nb * nb];
            for (q, &(w, r, ss, z)) in t.pt.iter().enumerate() {
                let w = w.scale(ss.powi(self.am as i32));
                let row = q * nb..(q + 1) * nb;
                let (f, fr, fs) = (&t.f[row.clone()], &t.fr[row.clone()], &t.fs[row]);
                // even: 1/2 [fr gr + (2 s/r)(fr gs + fs gr) + 4 s fs gs] - f g / r
                // odd (f = z h): z^2 times that, + 1/2 [h g + (z^2/r)(h g_r + h_r g)]
                let ow = if self.odd { w * z * z } else { w };
                let a_rr = ow.scale(0.5);
                let a_rs = (ow / r).scale(ss);
                let a_ss = ow.scale(2.0 * ss);
                let mut a_ff = -(ow / r);
                let mut a_fr = T::default();
                if self.odd {
                    a_ff += w.scale(0.5);
                    a_fr = (ow / r).scale(0.5);
                }
                for i in 0..nb {
                    let gf = a_ff * f[i] + a_fr * fr[i];
                    let gr = a_rr * fr[i] + a_rs * fs[i] + a_fr * f[i];
                    let gs = a_rs * fr[i] + a_ss * fs[i];
                    let sf = ow * f[i];
                    for j in 0..=i {
                        h[i * nb + j] += gf * f[j] + gr * fr[j] + gs * fs[j];
                        s[i * nb + j] += sf * f[j];
                    }
                }
            }
            for i in 0..nb {
                for j in 0..=i {
                    let (gi, gj) = (t.idx[i], t.idx[j]);
                    hm.add(gi, gj, h[i * nb + j]);
                    sm.add(gi, gj, s[i * nb + j]);
                    if i != j {
                        hm.add(gj, gi, h[i * nb + j]);
                        sm.add(gj, gi, s[i * nb + j]);
                    }
                }
            }
        }
        (hm, sm)
    }

    /// `(H - E0, S)` on the real axis.
    pub fn real(&self) -> (Banded<f64>, Banded<f64>) {
        assert!(self.mesh.ecs.is_none(), "Space::real: mesh is complex-scaled");
        self.assemble(|a, _| a)
    }
    /// `(H - E0, S)` on the complex-scaled contour.
    pub fn complex(&self) -> (Banded<C64>, Banded<C64>) {
        self.assemble(c64)
    }

    /// Lowest `n` longitudinal energies (Hartree, relative to `E0`) and states.
    pub fn bound(&self, n: usize) -> (Vec<f64>, Vec<Vec<f64>>) {
        let (h, s) = self.real();
        // Below the adiabatic ground state at any field in range.
        let l = (1.0 + self.gamma).ln();
        // Near the nucleus the functions carry r^|m|: bring them to unit norm first.
        let d: Vec<f64> = (0..self.dim).map(|i| 1.0 / s.get(i, i).sqrt()).collect();
        let (h, s) = (h.scaled(&d), s.scaled(&d));
        let (e, mut v) = lowest_states(&h, &s, -1.0 - 0.3 * l * l, n, 1e-12 * (1.0 + l * l));
        for v in &mut v {
            v.iter_mut().zip(&d).for_each(|(x, d)| *x *= d);
        }
        (e, v)
    }
}

/// Field in atomic units, `B/B_0` (`opacity.field-atomic-b0`).
pub fn gamma_of(b: f64) -> f64 {
    use crate::constants::{A0, C, E, HBAR};
    b * E * A0 * A0 / (HBAR * C)
}

/// Energies (Hartree) of a hydrogen atom at rest with finite proton mass, in the
/// state `m = -s`, measured from `(hbar w_ce + hbar w_cp)/2`: the exact scaling
/// `E = lambda E(gamma/lambda^2) + s hbar w_cp`, `lambda = m_p/(m_p + m_e)`.
pub fn at_rest(gamma: f64, s: usize, odd: bool, n: usize, mesh: Mesh) -> Vec<f64> {
    let lam = 1.0 / (1.0 + ME_MP);
    let e = Space::new(gamma / (lam * lam), s, odd, mesh).bound(n).0;
    e.iter().map(|x| lam * x + s as f64 * gamma * ME_MP).collect()
}

/// Cyclic dipole component, named by what it does to `m`. In PC03's notation
/// `m -> m + 1` belongs to `alpha = -1` (it drives the electron cyclotron
/// line) and `m -> m - 1` to `alpha = +1`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Pol {
    /// `alpha = -1`: operator `(x + i y)/sqrt 2`.
    Minus,
    /// `alpha = 0`: operator `z`.
    Zero,
    /// `alpha = +1`: operator `(x - i y)/sqrt 2`.
    Plus,
}

impl Space {
    /// `<basis_j of self| r_pol |psi of from>` including the angular integral.
    /// Both spaces must share mesh and field.
    pub fn dipole<T: Num>(&self, from: &Space, psi: &[T], pol: Pol, cplx: impl Fn(f64, f64) -> T) -> Vec<T> {
        assert!(self.edges == from.edges && self.mesh.p == from.mesh.p && self.mesh.k == from.mesh.k, "Space::dipole: different meshes");
        match pol {
            Pol::Zero => assert!(self.am == from.am && self.odd != from.odd, "Space::dipole: z changes parity only"),
            _ => assert!(self.am.abs_diff(from.am) == 1 && self.odd == from.odd, "Space::dipole: r_+- changes |m| by one"),
        }
        let mut out = vec![T::default(); self.dim];
        for e in 0..self.edges.len() - 1 {
            let nq = self.nq().max(from.nq());
            let (a, b) = (self.table(e, nq, &cplx), from.table(e, nq, &cplx));
            let (na, nb) = (a.idx.len(), b.idx.len());
            for (q, &(w, _, s, z)) in a.pt.iter().enumerate() {
                let mut v = T::default();
                for (i, &g) in b.idx.iter().enumerate() {
                    v += b.f[q * nb + i] * psi[g];
                }
                // z between f and z h, either way round: z^2. rho Phi_m Phi_m' = s^max(|m|, |m'|) e^{..}
                let op = if pol == Pol::Zero || self.odd { z * z } else { T::re(1.0) };
                let c = s.powi(self.am.max(from.am) as i32)
                    * if pol == Pol::Zero { 1.0 } else { std::f64::consts::FRAC_1_SQRT_2 };
                let v = (w * op * v).scale(c);
                for (i, &g) in a.idx.iter().enumerate() {
                    out[g] += a.f[q * na + i] * v;
                }
            }
        }
        out
    }
}

/// Absorption by one bound state of an atom at rest: `(H - E - w)^{-1}` on the
/// complex-scaled contour covers lines and continuum in one linear solve.
pub struct Response {
    h: Banded<C64>,
    s: Banded<C64>,
    d: Vec<C64>,
    /// Energy of the initial state in the frame of the final space, `E_i + E0_i - E0_f`.
    pub e_i: f64,
}
/// Bound state on the complex contour, c-normalised.
pub fn bound_on_contour(sp: &Space, guess: f64) -> (C64, Vec<C64>) {
    let (h, s) = sp.complex();
    let lu = h.axpy(c64(-guess, 1e-9), &s).lu();
    let mut x = vec![c64(1.0, 0.0); sp.dim];
    let mut e = c64(guess, 0.0);
    for _ in 0..12 {
        let y = lu.solve(&s.mul_vec(&x));
        let n = c64(1.0, 0.0) / crate::linalg::dot(&y, &s.mul_vec(&y)).root();
        x = y.iter().map(|v| *v * n).collect();
        let e2 = crate::linalg::dot(&x, &h.mul_vec(&x));
        let done = (e2 - e).mag() < 1e-14 * guess.abs();
        e = e2;
        if done {
            break;
        }
    }
    (e, x)
}
impl Response {
    /// `m_i`, `m_f` are signed magnetic quantum numbers.
    pub fn new(from: &Space, m_i: i32, to: &Space, m_f: i32, pol: Pol, guess: f64) -> Response {
        assert!(from.am == m_i.unsigned_abs() as usize && to.am == m_f.unsigned_abs() as usize, "Response::new: |m| mismatch");
        let dm = match pol { Pol::Minus => 1, Pol::Zero => 0, Pol::Plus => -1 };
        assert!(m_f - m_i == dm, "Response::new: {pol:?} takes m = {m_i} to {}, not {m_f}", m_i + dm);
        let (e, psi) = bound_on_contour(from, guess);
        let (h, s) = to.complex();
        // E0 = gamma (|m| + m + 1)/2
        let e0 = |m: i32| from.gamma * f64::from(m.max(0));
        Response { h, s, d: to.dipole(from, &psi, pol, c64), e_i: e.re + e0(m_i) - e0(m_f) }
    }
    /// `<d|(H - E_i - w)^{-1}|d>`, atomic units of the reduced mass.
    pub fn polarisability(&self, w: f64) -> C64 {
        let x = self.h.axpy(c64(-(self.e_i + w), 0.0), &self.s).lu().solve(&self.d);
        crate::linalg::dot(&x, &self.d)
    }
}

/// Gauss-Lobatto nodes on [0, 1] for polynomial degree `p`.
pub(crate) fn lobatto(p: usize) -> Vec<f64> {
    let mut out = vec![0.0; p + 1];
    out[p] = 1.0;
    let pf = p as f64;
    for i in 1..p {
        // Roots of P_p'(x), Newton from the Chebyshev extrema.
        let mut x = -(std::f64::consts::PI * i as f64 / pf).cos();
        for _ in 0..50 {
            let (mut a, mut b) = (1.0, x);
            for k in 2..=p {
                let k = k as f64;
                (a, b) = (b, ((2.0 * k - 1.0) * x * b - (k - 1.0) * a) / k);
            }
            let d = pf * (a - x * b) / (1.0 - x * x); // P'
            let dd = (2.0 * x * d - pf * (pf + 1.0) * b) / (1.0 - x * x); // P''
            let dx = d / dd;
            x -= dx;
            if dx.abs() < 1e-15 {
                break;
            }
        }
        out[i] = 0.5 * (1.0 + x);
    }
    out
}
