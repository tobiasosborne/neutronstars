//! Hydrogen atoms moving across the field: coupled channels in the Landau numbers.
//!
//! Truth: `opacity.h-moving-coupled-channels`.
//!
//! For a pair with conserved transverse pseudomomentum `K` the relative position is
//! `x + i y = r_c + sqrt2 a_m (b^+ + a)`, with `r_c = K/(e B/c)`, `b` the electron and
//! `a` the proton Landau ladder operator. The kinetic energy is exactly
//! `w_ce b^+ b + w_cp a^+ a + p_z^2/2 mu_red`, so `K` enters through the Coulomb
//! potential alone. Shifting `a` by a constant moves part of `r_c` into a linear
//! coupling between neighbouring proton levels: with `r_0 = 0` the potential is
//! diagonal in the magnetic quantum number, with `r_0 = r_c` the coupling is absent.
//! Both are the same operator; which one converges faster depends on `K`.
//!
//! Atomic units; energies from `(hbar w_ce + hbar w_cp)/2`.

use crate::constants::ME_MP;
use crate::hydrogen::lobatto;
use crate::linalg::{C64, Num, Sym, Tri, c64, dot};
use crate::special::gauss_legendre;

/// Longitudinal grid on `z >= 0`: Gauss-Lobatto elements with one function per node.
#[derive(Clone, Copy, Debug)]
pub struct ZMesh {
    pub p: usize,
    /// First element in magnetic lengths, ratio of successive edges, longest element in a0.
    pub first: f64,
    pub ratio: f64,
    pub h_max: f64,
    pub z_max: f64,
    /// Exterior complex scaling: start and angle. `None` keeps everything real.
    pub ecs: Option<(f64, f64)>,
}
impl Default for ZMesh {
    fn default() -> Self {
        ZMesh { p: 9, first: 0.8, ratio: 2.2, h_max: 0.9, z_max: 14.0, ecs: Some((1.5, 0.35)) }
    }
}

pub struct ZGrid {
    pub z: Vec<C64>,
    /// `-(1/2) d^2/dz^2` for even and odd functions; node 0 is absent in the odd one.
    pub t: [Sym; 2],
}
impl ZGrid {
    pub fn new(gamma: f64, m: &ZMesh) -> ZGrid {
        let am = 1.0 / gamma.sqrt();
        let (z0, th) = m.ecs.unwrap_or((m.z_max, 0.0));
        assert!(m.first * am < z0 && z0 <= m.z_max && (0.0..0.7).contains(&th), "ZGrid::new: bad mesh {m:?}");
        let mut edges = vec![0.0, m.first * am];
        for f in [z0, m.z_max] {
            let from = *edges.last().unwrap();
            if f <= from {
                continue;
            }
            let mut trial = vec![];
            let mut cur = from;
            while cur < f * 0.999_999 {
                cur = (cur * m.ratio).min(cur + m.h_max);
                trial.push(cur);
            }
            let sc = (f - from) / (cur - from);
            edges.extend(trial.iter().map(|t| from + (t - from) * sc));
        }
        let rot = C64::expi(th);
        let nodes = lobatto(m.p);
        let ne = edges.len() - 1;
        let nn = ne * m.p + 1;
        // Lobatto weights: w_i = 1/(p (p+1) P_p(x_i)^2) on [0, 1].
        let w: Vec<f64> = nodes
            .iter()
            .map(|&y| {
                let x = 2.0 * y - 1.0;
                let (mut a, mut b) = (1.0, x);
                for k in 2..=m.p {
                    let k = k as f64;
                    (a, b) = (b, ((2.0 * k - 1.0) * x * b - (k - 1.0) * a) / k);
                }
                1.0 / ((m.p * (m.p + 1)) as f64 * b * b)
            })
            .collect();
        // d[i][k] = L_i'(y_k)
        let bary: Vec<f64> = (0..=m.p).map(|i| 1.0 / (0..=m.p).filter(|&j| j != i).map(|j| nodes[i] - nodes[j]).product::<f64>()).collect();
        let mut d = vec![vec![0.0; m.p + 1]; m.p + 1];
        for k in 0..=m.p {
            let mut s = 0.0;
            for i in 0..=m.p {
                if i != k {
                    d[i][k] = bary[i] / (bary[k] * (nodes[k] - nodes[i]));
                    s += d[i][k];
                }
            }
            d[k][k] = -s;
        }
        let (mut z, mut wt) = (vec![C64::default(); nn], vec![C64::default(); nn]);
        let mut k = Sym::zeros(nn);
        for e in 0..ne {
            let h = edges[e + 1] - edges[e];
            let c = if edges[e] >= z0 * 0.999_999 { rot } else { c64(1.0, 0.0) };
            for i in 0..=m.p {
                let x = edges[e] + h * nodes[i];
                z[e * m.p + i] = if x > z0 { c64(z0, 0.0) + rot.scale(x - z0) } else { c64(x, 0.0) };
                wt[e * m.p + i] += c.scale(h * w[i]);
                for j in 0..=i {
                    let v: f64 = (0..=m.p).map(|q| w[q] * d[i][q] * d[j][q]).sum();
                    k.add(e * m.p + i, e * m.p + j, c64(0.5 * v / h, 0.0) / c);
                }
            }
        }
        let cut = |lo: usize| {
            let n = nn - 1 - lo;
            let mut s = Sym::zeros(n);
            for i in 0..n {
                for j in 0..n {
                    s.a[i * n + j] = k.a[(i + lo) * nn + j + lo] / (wt[i + lo] * wt[j + lo]).root();
                }
            }
            s
        };
        let t = [cut(0), cut(1)];
        z.truncate(nn - 1);
        ZGrid { z, t }
    }
}

/// `J_0(x) .. J_lmax(x)` for `x >= 0`: Miller's downward recurrence.
pub fn bessel_j(lmax: usize, x: f64) -> Vec<f64> {
    assert!(x >= 0.0 && x.is_finite(), "bessel_j: x = {x}");
    if x == 0.0 {
        let mut v = vec![0.0; lmax + 1];
        v[0] = 1.0;
        return v;
    }
    let top = lmax.max(x as usize);
    let start = 2 * ((top + 20 + (60.0 * top as f64).sqrt() as usize) / 2);
    let mut out = vec![0.0; lmax + 1];
    let (mut hi, mut lo, mut norm) = (0.0, 1e-300, 0.0);
    for l in (0..start).rev() {
        // lo = J_{l+1}, hi = J_{l+2} up to scale
        let next = 2.0 * (l + 1) as f64 / x * lo - hi;
        hi = lo;
        lo = next;
        if l <= lmax {
            out[l] = lo;
        }
        if l % 2 == 0 {
            norm += if l == 0 { lo } else { 2.0 * lo };
        }
        if lo.abs() > 1e200 {
            lo *= 1e-200;
            hi *= 1e-200;
            norm *= 1e-200;
            out.iter_mut().for_each(|v| *v *= 1e-200);
        }
    }
    out.iter_mut().for_each(|v| *v /= norm);
    out
}

/// `sqrt(a!/b!) t^{d/2} L_a^d(t) e^{-t/2}` for all `a = min, b = max` below `n`,
/// indexed `[N * n + N']`: matrix elements of a displacement operator without phase.
fn displacement(n: usize, t: f64) -> Vec<f64> {
    let mut out = vec![0.0; n * n];
    let st = t.sqrt();
    let mut top = (-0.5 * t).exp(); // sqrt(1/d!) t^{d/2} e^{-t/2}
    for d in 0..n {
        if d > 0 {
            top *= st / (d as f64).sqrt();
        }
        // Normalised recurrence in a at fixed d.
        let (mut p0, mut p1) = (0.0, top);
        for a in 0..n - d {
            out[a * n + a + d] = p1;
            out[(a + d) * n + a] = p1;
            let (af, df) = (a as f64, d as f64);
            let p2 = ((2.0 * af + df + 1.0 - t) * p1 - (af * (af + df)).sqrt() * p0) / ((af + 1.0) * (af + df + 1.0)).sqrt();
            p0 = p1;
            p1 = p2;
        }
    }
    out
}

/// Landau numbers of one channel: electron `n`, proton `s`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Chan {
    pub n: usize,
    pub s: usize,
}

/// `-1/r` between channels, at the grid points, for basis displacement `r0`.
/// Returned as `[pair (i <= j)][point]`.
pub fn potentials(gamma: f64, ch: &[Chan], r0: f64, z: &[C64]) -> Vec<Vec<C64>> {
    let am = 1.0 / gamma.sqrt();
    let ns = ch.iter().map(|c| c.s).max().unwrap() + 1;
    let nn = ch.iter().map(|c| c.n).max().unwrap() + 1;
    // t = (q a_m)^2/2; e^{-t} L^2 has died by t ~ 4 N + 80.
    let x_max = (2.0 * (4.0 * (ns + nn) as f64 + 76.0)).sqrt();
    let zeta_max = z.iter().map(|z| z.re).fold(1.0, f64::max) / am;
    let mut edges = vec![0.0, 2.0 / zeta_max];
    let step = (6.0 * am / r0.max(1e-300)).min(1.2);
    while *edges.last().unwrap() < x_max {
        let e = *edges.last().unwrap();
        edges.push((e * 2.0).min(e + step));
    }
    let (gx, gw) = gauss_legendre(12);
    let nc = ch.len();
    let mut out = vec![vec![C64::default(); z.len()]; nc * (nc + 1) / 2];
    let mut amp = vec![0.0; out.len()];
    for w in edges.windows(2) {
        let h = w[1] - w[0];
        for (g, wt) in gx.iter().zip(&gw) {
            let x = w[0] + 0.5 * h * (1.0 + g);
            let t = 0.5 * x * x;
            let (fs, fe) = (displacement(ns, t), displacement(nn, t));
            let j = bessel_j(ns + nn, x * r0 / am);
            let mut k = 0;
            for a in 0..nc {
                for b in a..nc {
                    let (ds, dn) = (ch[b].s as i64 - ch[a].s as i64, ch[b].n as i64 - ch[a].n as i64);
                    let l = ds - dn;
                    // i^{|ds| + |dn| + l} J_l with J_{-l} = (-1)^l J_l
                    let mut sg = ds.max(0) + (-dn).max(0);
                    if l < 0 {
                        sg += l;
                    }
                    let v = fs[ch[a].s * ns + ch[b].s] * fe[ch[a].n * nn + ch[b].n] * j[l.unsigned_abs() as usize];
                    amp[k] = -0.5 * h * wt / am * if sg.rem_euclid(2) == 0 { v } else { -v };
                    k += 1;
                }
            }
            for (i, zi) in z.iter().enumerate() {
                let y = x / am;
                if zi.re * y > 50.0 {
                    break;
                }
                let e = C64::expi(-zi.im * y).scale((-zi.re * y).exp());
                for (o, a) in out.iter_mut().zip(&amp) {
                    o[i] += e.scale(*a);
                }
            }
        }
    }
    out
}

/// The atom at one pseudomomentum in a contracted basis of single-channel states.
pub struct Moving {
    pub gamma: f64,
    pub k: f64,
    pub ch: Vec<Chan>,
    /// Shift of the basis against the relative guiding centre, `(r_c - r_0)/(sqrt2 a_m)`.
    delta: f64,
    /// Per parity: channel, and values of each basis function on the grid.
    basis: [Vec<(usize, Vec<C64>)>; 2],
    pub h: [Sym; 2],
    z: Vec<C64>,
}
/// Energies and grid vectors of one channel.
pub type Spectrum = (Vec<C64>, Vec<Vec<C64>>);
/// Single-channel states for one basis displacement, shared by all `K`.
pub struct Channels {
    pub gamma: f64,
    pub ch: Vec<Chan>,
    pub grid: ZGrid,
    v: Vec<Vec<C64>>,
    r0: f64,
    /// `[parity][channel]`: energies and states below the cut.
    st: [Vec<Spectrum>; 2],
}
fn pair(nc: usize, a: usize, b: usize) -> usize {
    let (a, b) = (a.min(b), a.max(b));
    a * nc - a * (a + 1) / 2 + b
}
impl Channels {
    /// `r0` is the displacement of the basis, `e_cut` the largest |E| kept, Hartree.
    pub fn new(gamma: f64, ch: &[Chan], mesh: &ZMesh, r0: f64, e_cut: f64) -> Channels {
        let grid = ZGrid::new(gamma, mesh);
        let v = potentials(gamma, ch, r0, &grid.z);
        let nc = ch.len();
        let st = [0, 1].map(|odd| {
            crate::atoms::par(nc, |c| {
                    let mut h = grid.t[odd].clone();
                    h.a.iter_mut().for_each(|x| *x = x.scale(1.0 + ME_MP));
                    for i in 0..h.n {
                        h.add(i, i, v[pair(nc, c, c)][i + odd]);
                    }
                    let (e, s) = h.eig();
                    let keep: Vec<usize> = (0..e.len()).filter(|&i| e[i].re.hypot(e[i].im) < e_cut).collect();
                    (keep.iter().map(|&i| e[i]).collect(), keep.iter().map(|&i| s[i].clone()).collect())
            })
        });
        Channels { gamma, ch: ch.to_vec(), grid, v, r0, st }
    }
    /// Energies and vectors of the uncoupled channel `c`, even (0) or odd (1).
    pub fn channel(&self, parity: usize, c: usize) -> &Spectrum {
        &self.st[parity][c]
    }
    /// Lowest even energy of a ground-Landau channel, without the cyclotron term.
    pub fn lowest(&self, s: usize) -> f64 {
        let c = self.ch.iter().position(|c| *c == Chan { n: 0, s }).unwrap_or_else(|| panic!("Channels::lowest: no channel s = {s}"));
        self.st[0][c].0[0].re
    }
    /// Replace the lowest even energy of a ground-Landau channel, which has no room
    /// for the admixture of excited electron levels, by a better one (Hartree,
    /// without the proton cyclotron term).
    pub fn correct(&mut self, s: usize, e: f64) {
        assert!(self.r0 == 0.0, "Channels::correct: basis displaced by {}", self.r0);
        let c = self.ch.iter().position(|c| *c == Chan { n: 0, s }).unwrap_or_else(|| panic!("Channels::correct: no channel s = {s}"));
        let x = &mut self.st[0][c].0[0];
        assert!((x.re - e).abs() < 0.05 * e.abs(), "Channels::correct: {e} replaces {x:?}");
        x.re = e;
    }
    pub fn at(&self, k: f64) -> Moving {
        self.at_with(k, self.ch.len())
    }
    /// The atom at `k` in the first `nc` channels.
    pub fn at_with(&self, k: f64, nc: usize) -> Moving {
        let g = self.gamma;
        let (w_ce, w_cp) = (g, g * ME_MP);
        let delta = (k / g - self.r0) * (0.5 * g).sqrt();
        assert!(nc <= self.ch.len(), "Channels::at_with: {nc} of {} channels", self.ch.len());
        let total = self.ch.len();
        let mut basis = [vec![], vec![]];
        let h = [0, 1].map(|odd| {
            let mut e0 = vec![];
            for c in 0..nc {
                let (e, s) = &self.st[odd][c];
                for (e, s) in e.iter().zip(s) {
                    basis[odd].push((c, s.clone()));
                    e0.push(*e);
                }
            }
            let b = &basis[odd];
            let mut h = Sym::zeros(b.len());
            for i in 0..b.len() {
                let ci = self.ch[b[i].0];
                h.add(i, i, e0[i] + c64(ci.n as f64 * w_ce + w_cp * (ci.s as f64 + delta * delta), 0.0));
                for j in 0..i {
                    let cj = self.ch[b[j].0];
                    if b[i].0 == b[j].0 {
                        continue;
                    }
                    let mut x = C64::default();
                    if self.r0 != 0.0 || ci.s as i64 - ci.n as i64 == cj.s as i64 - cj.n as i64 {
                        let v = &self.v[pair(total, b[i].0, b[j].0)][odd..];
                        for ((a, c), v) in b[i].1.iter().zip(&b[j].1).zip(v) {
                            x += *a * *c * *v;
                        }
                    }
                    if ci.n == cj.n && ci.s.abs_diff(cj.s) == 1 {
                        x -= dot(&b[i].1, &b[j].1).scale(delta * w_cp * (ci.s.max(cj.s) as f64).sqrt());
                    }
                    h.add(i, j, x);
                }
            }
            h
        });
        Moving { gamma: g, k, ch: self.ch[..nc].to_vec(), delta, basis, h, z: self.grid.z.clone() }
    }
}

/// One state of the moving atom.
#[derive(Clone, Debug)]
pub struct State {
    pub odd: usize,
    pub e: C64,
    /// Binding energy: minus the expectation of longitudinal kinetic plus Coulomb energy.
    pub chi: f64,
    /// Mean proton Landau number in the basis used.
    pub s_mean: f64,
    /// `dE/dK` by Hellmann-Feynman: the transverse velocity of the atom.
    pub de: f64,
    /// RMS size along and across the field, a0.
    pub lz: f64,
    pub lperp: f64,
    pub vec: Vec<C64>,
}
/// Both parities reduced to tridiagonal form.
pub struct Solved {
    pub m: Moving,
    pub tri: [Tri; 2],
}
impl Moving {
    pub fn solve(self) -> Solved {
        let tri = [0, 1].map(|p| self.h[p].clone().tridiagonalise(&mut []));
        Solved { m: self, tri }
    }
    /// `<basis_j| r_pol |x>`; `pol` -1, 0, +1 as in PC03. The constant part of the
    /// position operator is dropped: it does not connect different states.
    pub fn dipole(&self, odd: usize, pol: i32, x: &[C64]) -> Vec<C64> {
        let from = &self.basis[odd];
        let to_p = if pol == 0 { 1 - odd } else { odd };
        let to = &self.basis[to_p];
        // Collect per-channel grid functions first.
        let nz = self.z.len();
        let mut f = vec![vec![C64::default(); nz]; self.ch.len()];
        for ((c, b), x) in from.iter().zip(x) {
            for (o, v) in f[*c][odd..].iter_mut().zip(b) {
                *o += *x * *v;
            }
        }
        let am = 1.0 / self.gamma.sqrt();
        let find = |n: usize, s: usize| self.ch.iter().position(|c| c.n == n && c.s == s);
        let mut g = vec![vec![C64::default(); nz]; self.ch.len()];
        for (i, c) in self.ch.iter().enumerate() {
            let mut put = |j: Option<usize>, k: f64| {
                if let Some(j) = j {
                    for (o, v) in g[j].iter_mut().zip(&f[i]) {
                        *o += v.scale(k);
                    }
                }
            };
            match pol {
                0 => {
                    for ((o, v), z) in g[i].iter_mut().zip(&f[i]).zip(&self.z) {
                        *o += *v * *z;
                    }
                }
                // (x - iy)/sqrt2 = a_m (b + a^+)
                1 => {
                    put(find(c.n, c.s + 1), am * ((c.s + 1) as f64).sqrt());
                    if c.n > 0 {
                        put(find(c.n - 1, c.s), am * (c.n as f64).sqrt());
                    }
                }
                // (x + iy)/sqrt2 = a_m (b^+ + a)
                -1 => {
                    if c.s > 0 {
                        put(find(c.n, c.s - 1), am * (c.s as f64).sqrt());
                    }
                    put(find(c.n + 1, c.s), am * ((c.n + 1) as f64).sqrt());
                }
                _ => panic!("Moving::dipole: pol = {pol}"),
            }
        }
        to.iter().map(|(c, b)| dot(b, &g[*c][to_p..])).collect()
    }
}
/// Correction of `<f|r_pol|i>^2` for virtual excitation of the electron, which the
/// lowest Landau level cannot represent; `w = E_f - E_i`.
///
/// The Coulomb force moves electron and proton oppositely. With both cyclotron
/// motions the relative position answers a force of frequency `w` as
/// `(m_e + m_p)/(m_e m_p (w + pol w_ce)(w - pol w_cp))` (`pipeline.free-free-opacity`
/// has the same two denominators), an electron tied to its field line as
/// `pol/(m_p w_cp (w - pol w_cp))`. The ratio is exact to first order in the force.
pub fn electron_drift(gamma: f64, pol: i32, w: C64) -> C64 {
    if pol == 0 {
        return c64(1.0, 0.0);
    }
    let f = c64(1.0 + ME_MP, 0.0) / (c64(1.0, 0.0) + w.scale(f64::from(pol) / gamma));
    f * f
}
impl Solved {
    /// States with `Re E < e_max` and `|Im E| < width`, by parity then energy.
    pub fn states(&self, e_max: f64, width: f64) -> Vec<State> {
        let mut out = vec![];
        for odd in 0..2 {
            let t = &self.tri[odd];
            let mut e: Vec<C64> = t.eigenvalues(&mut vec![vec![]; t.d.len()]);
            e.retain(|e| e.re < e_max && e.im.abs() < width);
            e.sort_by(|a, b| a.re.total_cmp(&b.re));
            for e in e {
                out.push(self.state(odd, e));
            }
        }
        out
    }
    /// Poles `(E_f, <f|d>^2)` of the response of each vector in `d` (parity `odd`),
    /// indexed `[pole][vector]`.
    pub fn poles(&self, odd: usize, d: &[Vec<C64>]) -> (Vec<C64>, Vec<Vec<C64>>) {
        let t = &self.tri[odd];
        let b: Vec<Vec<C64>> = d.iter().map(|d| t.forward(d.clone())).collect();
        let mut v: Vec<Vec<C64>> = (0..t.d.len()).map(|i| b.iter().map(|b| b[i]).collect()).collect();
        let e = t.eigenvalues(&mut v);
        v.iter_mut().flatten().for_each(|x| *x = *x * *x);
        (e, v)
    }
    /// Inverse iteration at a known eigenvalue.
    fn state(&self, odd: usize, e: C64) -> State {
        let t = &self.tri[odd];
        let n = t.d.len();
        let mut x: Vec<C64> = (0..n).map(|i| c64(1.0 + ((i * 7919) % 13) as f64, 0.0)).collect();
        let shift = e + c64(1e-13 * (1.0 + e.mag()), 0.0);
        for _ in 0..3 {
            x = t.solve(shift, &x);
            let nrm = c64(1.0, 0.0) / dot(&x, &x).root();
            x.iter_mut().for_each(|v| *v = *v * nrm);
        }
        let vec = t.back(x);
        let m = &self.m;
        let g = m.gamma;
        let (w_ce, w_cp) = (g, g * ME_MP);
        // <a^+ a> of the true ladder operator, <n>, <z^2>, <r_perp^2>
        let nz = m.z.len();
        let mut f = vec![vec![C64::default(); nz]; m.ch.len()];
        for ((c, b), x) in m.basis[odd].iter().zip(&vec) {
            for (o, v) in f[*c][odd..].iter_mut().zip(b) {
                *o += *x * *v;
            }
        }
        let (mut s, mut lin, mut nn, mut z2) = (0.0, 0.0, 0.0, C64::default());
        for (i, c) in m.ch.iter().enumerate() {
            let p = dot(&f[i], &f[i]).re;
            s += p * c.s as f64;
            nn += p * c.n as f64;
            for (v, z) in f[i].iter().zip(&m.z) {
                z2 += *v * *v * *z * *z;
            }
            if let Some(j) = m.ch.iter().position(|d| d.n == c.n && d.s == c.s + 1) {
                lin += 2.0 * ((c.s + 1) as f64).sqrt() * dot(&f[i], &f[j]).re;
            }
        }
        let d = m.delta;
        let kin = w_cp * (s - d * lin + d * d) + w_ce * nn;
        let de = w_cp * (2.0 * d - lin) / (2.0 * g).sqrt();
        // r_perp = r_0 + sqrt2 a_m (b^+ + a'): |r|^2 averaged, electron ground level
        let r0 = m.k / g - d * (2.0 / g).sqrt();
        let lperp2 = r0 * r0 + 2.0 * r0 * lin / (2.0 * g).sqrt() + 2.0 / g * (s + nn + 1.0);
        State { odd, e, chi: kin - e.re, de, s_mean: s, lz: z2.re.max(0.0).sqrt(), lperp: lperp2.max(0.0).sqrt(), vec }
    }
    /// `sum_f <f|r_pol|i>^2/(E_f - E_i - w)`; `Im` gives lines and continuum.
    pub fn polarisability(&self, i: &State, pol: i32, w: C64) -> C64 {
        let d = self.m.dipole(i.odd, pol, &i.vec);
        let p = if pol == 0 { 1 - i.odd } else { i.odd };
        let t = &self.tri[p];
        let b = t.forward(d);
        dot(&b, &t.solve(i.e + w, &b))
    }
}
