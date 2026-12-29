//! Free-free absorption beyond the Born approximation in a quantising field.
//!
//! Truth: `opacity.ff-force-correlator`, `opacity.h-moving-coupled-channels`,
//! `opacity.ff-distorted-waves`.
//!
//! A pair keeps its transverse pseudomomentum, hence its guiding-centre distance
//! `r_c`, in a dipole transition. With the electron in its lowest Landau level and
//! the proton in level `N` it moves along the field in the potential
//! `V_NN(r_c, z)`. The waves of that potential replace the plane waves of the Born
//! approximation; the force that absorbs the photon is the gradient of `V_N'N`:
//!
//! ```text
//! Lambda_a = 3 pi^2/(2 sqrt(mu) Z) Int r_c dr_c S_a(r_c)
//! S_a = sum_NN' e^{-N w_cp/kT} Int dE e^{-E/kT} sum |<E' N'|F_a|E N>|^2,  E' = E + w - (N' - N) w_cp
//! F_0 = dV/dz,  F_{+1} = [a^+, V]/a_m,  F_{-1} = -[a, V]/a_m
//! ```
//!
//! with waves normalised in energy.
//!
//! Electrons stream along the field lines. An attracting proton speeds them up and so
//! thins them out where the force is largest: free pairs absorb several times less
//! than the Born approximation says. Without a field the attraction focuses instead,
//! and the correction has the opposite sign. What the free pairs lose, the bound ones
//! carry: the trace over all states, each with its Boltzmann factor, is the Born
//! result times about `exp(|V|/kT)` where that is small. Bound states of close pairs
//! are the atoms of [`crate::atoms`]. Those of distant pairs are simpler, one potential
//! well for every proton level, and are treated here together with the free pairs.
//!
//! All distances a0, all energies Hartree.

use crate::atoms::{Pole, par};
use crate::bound::cell_average;
use crate::constants::ME_MP;
use crate::linalg::{C64, Num, c64};
use crate::moving::{Chan, Channels, ZMesh, potentials};
use crate::special::{Cheb, gauss_legendre};
use std::f64::consts::PI;

const MU: f64 = 1.0 / (1.0 + ME_MP);

/// Waves along the field.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Waves {
    /// Born approximation.
    Plane,
    /// Exact waves of the channel potential.
    Distorted,
}

/// `V_NN'(z)` and its slope, tabulated in `y = s/(z + s)`, a variable in which
/// they are regular at `z = 0` and at infinity.
struct Potential {
    s: f64,
    nc: usize,
    t: Vec<Vec<[f64; 2]>>,
}
/// Cells of the table; cubic interpolation leaves 1e-10.
const CELLS: usize = 400;
impl Potential {
    fn new(gamma: f64, r_c: f64, nc: usize) -> Potential {
        const NODES: usize = 28;
        let s = (r_c * r_c + 2.0 / gamma).sqrt();
        let y = Cheb::nodes(0.0, 1.0, NODES);
        let z: Vec<C64> = y.iter().map(|y| c64(s / y - s, 0.0)).collect();
        let v = if r_c * gamma.sqrt() > FAR {
            distant(gamma, r_c, nc, &z)
        } else {
            let ch: Vec<Chan> = (0..nc).map(|s| Chan { n: 0, s }).collect();
            potentials(gamma, &ch, r_c, &z)
        };
        let v: Vec<Vec<f64>> = v.iter().map(|v| v.iter().map(|v| v.re).collect()).collect();
        let t = v
            .iter()
            .map(|v| {
                let p = Cheb::from_nodes(0.0, 1.0, &v.iter().zip(&y).map(|(v, y)| v / y).collect::<Vec<_>>());
                (0..=CELLS)
                    .map(|i| {
                        let y = i as f64 / CELLS as f64;
                        let (p, d, _) = p.eval2(y);
                        [y * p, (p + y * d) / CELLS as f64]
                    })
                    .collect()
            })
            .collect();
        Potential { s, nc, t }
    }
    /// Value and slope in `z`.
    #[inline]
    fn at(&self, a: usize, b: usize, z: f64) -> (f64, f64) {
        let (a, b) = (a.min(b), a.max(b));
        let t = &self.t[a * self.nc - a * (a + 1) / 2 + b];
        let y = self.s / (z + self.s);
        let x = y * CELLS as f64;
        let i = (x as usize).min(CELLS - 1);
        let ([f0, d0], [f1, d1], x) = (t[i], t[i + 1], x - i as f64);
        // Cubic Hermite
        let (c2, c3) = (3.0 * (f1 - f0) - 2.0 * d0 - d1, 2.0 * (f0 - f1) + d0 + d1);
        let v = f0 + x * (d0 + x * (c2 + x * c3));
        let d = d0 + x * (2.0 * c2 + 3.0 * x * c3);
        (v, -d * CELLS as f64 * y * y / self.s)
    }
}

/// `r_c/a_m` beyond which the Coulomb centre lies outside every orbit.
pub const FAR: f64 = 14.0;

/// `potentials` for a distant centre: `1/r` is smooth across the orbit
/// `psi_s = xi^s e^{-|xi|^2/2}/sqrt(pi s!)`, `x - i y = r_c + sqrt2 a_m xi`, and a
/// product rule integrates it.
pub fn distant(gamma: f64, r_c: f64, nc: usize, z: &[C64]) -> Vec<Vec<C64>> {
    const NT: usize = 32;
    let x_max = 6.5 + (2.0 * nc as f64).sqrt();
    let (gx, gw) = gauss_legendre(24 + 2 * nc);
    let c = (2.0 / gamma).sqrt();
    let mut out = vec![vec![C64::default(); z.len()]; nc * (nc + 1) / 2];
    for (gx, gw) in gx.iter().zip(&gw) {
        let x = 0.5 * x_max * (1.0 + gx);
        for j in 0..NT {
            let th = 2.0 * std::f64::consts::PI * j as f64 / NT as f64;
            let r2 = r_c * r_c + 2.0 * r_c * c * x * th.cos() + c * c * x * x;
            let v: Vec<C64> = z.iter().map(|z| c64(-1.0, 0.0) / (*z * *z + c64(r2, 0.0)).root()).collect();
            let mut k = 0;
            // xi^a xi^b / sqrt(a! b!) by recurrence
            let mut fa = x_max * gw * x / NT as f64 * (-x * x).exp();
            for a in 0..nc {
                if a > 0 {
                    fa *= x * x / a as f64;
                }
                let mut f = fa;
                for b in a..nc {
                    if b > a {
                        f *= x / (b as f64).sqrt();
                    }
                    let w = f * ((b - a) as f64 * th).cos();
                    out[k].iter_mut().zip(&v).for_each(|(o, v)| *o += v.scale(w));
                    k += 1;
                }
            }
        }
    }
    out
}

/// Matrix elements are cut off smoothly between a third of `REACH/dk` and `REACH/dk`,
/// `dk` the change of wave number: the integrand oscillates like `cos(dk z)`.
const REACH: f64 = 30.0;
/// Step in `x`; the steps in `z` approach `3 DX/k`.
const DX: f64 = 0.1;

/// Points `z(x)`, uniform in `x`, with steps `dz/dx = 1/(1/(z + s) + 1/l)`.
struct Grid {
    dx: f64,
    z: Vec<f64>,
    dz: Vec<f64>,
}
impl Grid {
    fn new(s: f64, l: f64, z_end: f64, dx: f64) -> Grid {
        let (mut z, mut dz) = (vec![], vec![]);
        let mut t = 0.0f64;
        let mut i = 0;
        while t < z_end || i % 2 == 0 {
            // x = ln((z + s)/s) + z/l
            let x = i as f64 * dx;
            for _ in 0..30 {
                let step = ((t / s).ln_1p() + t / l - x) / (1.0 / (t + s) + 1.0 / l);
                t = (t - step).max(0.0);
                if step.abs() < 1e-14 * (t + s) {
                    break;
                }
            }
            z.push(t);
            dz.push(1.0 / (1.0 / (t + s) + 1.0 / l));
            i += 1;
        }
        Grid { dx, z, dz }
    }
}

/// Even or odd wave at energy `e` in `v`, normalised to `delta(E - E')` on the
/// whole line. Numerov's rule for `phi = psi/sqrt(z')`.
fn wave(g: &Grid, v: &[f64], s: f64, e: f64, odd: bool, out: &mut Vec<f64>) {
    let mu = 1.0 / (1.0 + ME_MP);
    let n = g.z.len();
    out.clear();
    out.resize(n, 0.0);
    let q2 = |i: usize| 2.0 * mu * (e - v[i]);
    // phi'' = -f phi, f = z'^2 q^2 + {z, x}/2 (Schwarzian derivative)
    let f = |i: usize| {
        let (z, d) = (g.z[i], g.dz[i]);
        // z' = D(z): z''/z' = D', z'''/z' = D D'' + D'^2, {z,x} = D D'' - D'^2/2
        let a = d / (z + s);
        let d1 = a * a;
        let d2 = 2.0 * d1 * (d / (z + s) - 1.0) / (z + s);
        d * d * q2(i) + 0.5 * (d * d2 - 0.5 * d1 * d1)
    };
    let h2 = g.dx * g.dx / 12.0;
    // Start: Taylor in x with psi(0), psi'(0); phi' from psi = sqrt(D) phi.
    let (d0, z1) = (g.dz[0], g.z[1]);
    let q0 = q2(0);
    let vp = (v[1] - v[0]) / z1;
    // psi near 0: psi'' = -q2 psi with q2 = q0 - 2 mu vp z
    let (c0, c1) = if odd { (0.0, 1.0) } else { (1.0, 0.0) };
    let k = 2.0 * mu * vp;
    let psi1 = c0 * (1.0 - q0 * z1 * z1 / 2.0 + k * z1.powi(3) / 6.0 + q0 * q0 * z1.powi(4) / 24.0) + c1 * (z1 - q0 * z1.powi(3) / 6.0 + k * z1.powi(4) / 12.0);
    let (mut p0, mut p1) = (c0 / d0.sqrt(), psi1 / g.dz[1].sqrt());
    out[0] = c0;
    out[1] = psi1;
    let (mut f0, mut f1) = (f(0), f(1));
    for i in 2..n {
        let f2 = f(i);
        let p2 = (2.0 * p1 * (1.0 - 5.0 * h2 * f1) - p0 * (1.0 + h2 * f0)) / (1.0 + h2 * f2);
        out[i] = p2 * g.dz[i].sqrt();
        (p0, p1, f0, f1) = (p1, p2, f1, f2);
    }
    // Amplitude at the end: psi = A k^{-1/2} cos(phase), two points about 1 rad apart.
    let (mut j, mut phase) = (n - 1, 0.0);
    while phase < 1.0 && j > 0 {
        phase += 0.5 * g.dx * (g.dz[j] * q2(j).sqrt() + g.dz[j - 1] * q2(j - 1).sqrt());
        j -= 1;
    }
    let (a, b) = (out[n - 1] * q2(n - 1).powf(0.25), out[j] * q2(j).powf(0.25));
    let amp2 = (a * a + b * b - 2.0 * a * b * phase.cos()) / phase.sin().powi(2);
    let norm = (mu / std::f64::consts::PI / amp2).sqrt();
    out.iter_mut().for_each(|x| *x *= norm);
}

/// Infinitely smooth step from 1 at `t <= 0` to 0 at `t >= 1`.
fn window(t: f64) -> f64 {
    if t <= 0.0 { 1.0 } else if t >= 1.0 { 0.0 } else { 1.0 / (1.0 + (1.0 / (1.0 - t) - 1.0 / t).exp()) }
}

/// `sum |<E' N'|F_a|E N>|^2` over parities, `a = -1, 0, +1`.
fn strength(pot: &Potential, gamma: f64, [n, m]: [usize; 2], [e, ef]: [f64; 2], waves: Waves, psi: &mut [Vec<f64>; 4]) -> [f64; 3] {
    let am = 1.0 / gamma.sqrt();
    let on = f64::from(waves == Waves::Distorted);
    let k = (2.0 * (e.max(ef) - on * pot.at(n, n, pot.s).0)).sqrt();
    let dk = ((2.0 * ef).sqrt() - (2.0 * e).sqrt()).abs().max(1e-3);
    let z_end = REACH / dk;
    let g = Grid::new(pot.s, 3.0 / k, z_end, DX);
    let v = |n: usize| g.z.iter().map(|&z| on * pot.at(n, n, z).0).collect::<Vec<f64>>();
    let vi = v(n);
    let vf = if m == n { None } else { Some(v(m)) };
    for (j, odd) in [false, true].into_iter().enumerate() {
        wave(&g, &vi, pot.s, e, odd, &mut psi[j]);
        wave(&g, vf.as_ref().unwrap_or(&vi), pot.s, ef, odd, &mut psi[2 + j]);
    }
    let sq = |x: usize| (x as f64).sqrt();
    // Simpson weights times z', twice for z < 0.
    let last = g.z.len() - 1;
    let mut me = [[0.0; 2]; 3];
    for (i, &z) in g.z.iter().enumerate() {
        let c = if i == 0 || i == last { 1.0 } else if i % 2 == 1 { 4.0 } else { 2.0 } * g.dx / 3.0 * g.dz[i] * 2.0 * window(1.5 * z / z_end - 0.5);
        let f0 = c * pot.at(m, n, z).1;
        let up = -sq(n + 1) * pot.at(m, n + 1, z).0 + if m > 0 { sq(m) * pot.at(m - 1, n, z).0 } else { 0.0 };
        let plus = c / am * up;
        let minus = if n == m { plus } else { c / am * (-sq(m + 1) * pot.at(m + 1, n, z).0 + if n > 0 { sq(n) * pot.at(m, n - 1, z).0 } else { 0.0 }) };
        let p = [psi[0][i], psi[1][i], psi[2][i], psi[3][i]];
        me[1][0] += f0 * p[0] * p[3];
        me[1][1] += f0 * p[1] * p[2];
        for (a, f) in [(0, minus), (2, plus)] {
            me[a][0] += f * p[0] * p[2];
            me[a][1] += f * p[1] * p[3];
        }
    }
    me.map(|m| m[0] * m[0] + m[1] * m[1])
}

/// Step of the trapezoidal rule in `ln E`.
const DLE: f64 = 0.4;

/// `S_a(r_c)` of the free pairs for each temperature, with proton levels
/// `N < levels`. `below`: continue the waves to energy `-below`, for highly excited
/// bound states that nobody else counts.
pub fn free_pairs(gamma: f64, r_c: f64, w: f64, kt: &[f64], levels: usize, waves: Waves, below: f64) -> Vec<[f64; 3]> {
    let w_cp = gamma * ME_MP;
    let (t_lo, t_hi) = kt.iter().fold((f64::INFINITY, 0.0f64), |a, t| (a.0.min(*t), a.1.max(*t)));
    // Plane waves have a density of states 1/sqrt(E) at the origin, an attractive
    // potential leaves it finite.
    let e_lo = if waves == Waves::Plane { 1e-8 } else { 1e-3 } * t_lo;
    let ne = ((20.0 * t_hi / e_lo).ln() / DLE).ceil() as i32;
    let pot = Potential::new(gamma, r_c, levels + 1);
    let mut psi = std::array::from_fn(|_| vec![]);
    let mut out = vec![[0.0; 3]; kt.len()];
    for n in 0..levels {
        for m in 0..levels {
            for i in 0..=ne {
                let e = e_lo * (f64::from(i) * DLE).exp();
                let ef = e + w - (m as f64 - n as f64) * w_cp;
                if ef <= 0.0 || (-(e + n as f64 * w_cp) / t_hi).exp() < 1e-8 {
                    continue;
                }
                let s = strength(&pot, gamma, [n, m], [e, ef], waves, &mut psi);
                for (o, &t) in out.iter_mut().zip(kt) {
                    let mut c = DLE * e * (-e / t).exp();
                    if i == 0 {
                        // Constant strength from -below to e_lo; the trapezoidal sum
                        // continued to -infinity covers e_lo/(e^DLE - 1) + 1.
                        c = DLE * e + t * (below / t).exp_m1();
                        c += DLE * e / DLE.exp_m1();
                    }
                    for a in 0..3 {
                        o[a] += c * (-(n as f64) * w_cp / t).exp() * s[a];
                    }
                }
            }
        }
    }
    out
}

/// `S_a(r_c)`, `a = 0` and `|a| = 1`, of the Born approximation for both particles in
/// their lowest Landau levels: Fourier transforms of `V_00(r_c, z)`.
pub fn born_pairs(gamma: f64, r_c: f64, w: f64, kt: &[f64]) -> Vec<[f64; 2]> {
    // V(q) = -Int du/u e^{-q^2/4u} <e^{-u rho^2}>, rho Gaussian about r_c
    let c = 2.0 / gamma;
    let force = |q: f64| -> [f64; 2] {
        const H: f64 = 0.35;
        let (u0, mut f) = (0.5 * q / (r_c * r_c + c).sqrt(), [0.0; 2]);
        let term = |i: i32| {
            let u = u0 * (H * f64::from(i)).exp();
            let g = 1.0 / (1.0 + c * u);
            let e = H * g * (-0.25 * q * q / u - r_c * r_c * u * g).exp();
            [q * e, 2.0 * r_c * u * g * e / std::f64::consts::SQRT_2]
        };
        for i in -40..=60 {
            let t = term(i);
            (f[0], f[1]) = (f[0] + t[0], f[1] + t[1]);
        }
        f
    };
    let (t_lo, t_hi) = kt.iter().fold((f64::INFINITY, 0.0f64), |a, t| (a.0.min(*t), a.1.max(*t)));
    let mut out = vec![[0.0; 2]; kt.len()];
    let (gx, gw) = gauss_legendre(10);
    let k_max = (2.0 * MU * 38.0 * t_hi).sqrt();
    let (mut a, mut b) = (0.0, 0.3 * (2.0 * MU * w.min(t_lo)).sqrt());
    while a < k_max {
        for (x, g) in gx.iter().zip(&gw) {
            let k = 0.5 * (a + b) + 0.5 * (b - a) * x;
            let e = 0.5 * k * k / MU;
            let kf = (2.0 * MU * (e + w)).sqrt();
            // k' - k without cancellation
            let (f, r) = (force(2.0 * MU * w / (kf + k)), force(kf + k));
            // dE/(k k') = dk/(mu k')
            let c = 0.5 * (b - a) * g * MU / (2.0 * PI * PI * kf);
            for (o, &t) in out.iter_mut().zip(kt) {
                for i in 0..2 {
                    o[i] += c * (-e / t).exp() * (f[i] * f[i] + r[i] * r[i]);
                }
            }
        }
        (a, b) = (b, (b * 1.8).min(b + 0.8 * (2.0 * t_lo).sqrt()));
    }
    out
}

/// Period, `d omega/d e` and the Fourier coefficients `|F_m|` of `F_0` (odd `m`) or `F_1`
/// (even `m`) on the classical orbit of energy `-e` at distance `r_c`.
struct Orbit {
    w: f64,
    /// Time and `dt/d theta` at equal steps of `theta`, `z = z_t sin(theta)`, a quarter orbit.
    t: Vec<f64>,
    dt: Vec<f64>,
    z: Vec<f64>,
}
impl Orbit {
    const N: usize = 300;
    fn new(rc: f64, e: f64) -> Orbit {
        let rt = 1.0 / e;
        let zt = (rt * rt - rc * rc).max(0.0).sqrt();
        let h = 0.5 * PI / Orbit::N as f64;
        let z: Vec<f64> = (0..=Orbit::N).map(|i| zt * (i as f64 * h).sin()).collect();
        // E - V = 1/r - 1/r_t has the factor r_t^2 - r^2 = z_t^2 cos^2(theta)
        let dt: Vec<f64> = z.iter().map(|z| (rc * rc + z * z).sqrt()).map(|r| (0.5 * MU * r * rt * (r + rt)).sqrt()).collect();
        let mut t = vec![0.0; Orbit::N + 1];
        // dt is even about both ends.
        let d = |i: isize| dt[(if i < 0 { -i } else if i > Orbit::N as isize { 2 * Orbit::N as isize - i } else { i }) as usize];
        for i in 0..Orbit::N {
            let j = i as isize;
            t[i + 1] = t[i] + h / 24.0 * (13.0 * (d(j) + d(j + 1)) - d(j - 1) - d(j + 2));
        }
        Orbit { w: 0.5 * PI / t[Orbit::N], t, dt, z }
    }
    fn fourier(&self, rc: f64, m: usize) -> f64 {
        let n = Orbit::N;
        let mut s = 0.0;
        for i in 0..=n {
            let r3 = (rc * rc + self.z[i] * self.z[i]).powf(1.5);
            let a = m as f64 * self.w * self.t[i];
            let f = if m % 2 == 1 { self.z[i] / r3 * a.sin() } else { rc / r3 / std::f64::consts::SQRT_2 * a.cos() };
            s += f * self.dt[i] * if i == 0 || i == n { 0.5 } else { 1.0 };
        }
        // 4/T times the quarter-orbit integral
        2.0 * self.w / PI * s * 0.5 * PI / n as f64
    }
    /// Binding energy at which the orbital frequency is `w`, if there is one.
    fn find(rc: f64, w: f64) -> Option<f64> {
        let (mut a, mut b) = ((0.05 * (w * MU.sqrt()).powf(2.0 / 3.0)).min(0.5 / rc).ln(), (0.999_999 / rc).ln());
        if Orbit::new(rc, b.exp()).w <= w {
            return None;
        }
        while b - a > 1e-9 {
            let c = 0.5 * (a + b);
            if Orbit::new(rc, c.exp()).w > w { b = c } else { a = c }
        }
        Some((0.5 * (a + b)).exp())
    }
}

/// `S_a(r_c)`, `a = 0` and `|a| = 1`, of trapped pairs in the classical limit, and the
/// energy below zero from which on the orbits are left to [`free_pairs`].
///
/// A quantum number changes by `m`, the photon has the `m`-th multiple of the orbital
/// frequency at the mean energy: `S = sum_m |F_m|^2 e^{-(E - w/2)/kT}/(w_orb m |dw_orb/dE|)`.
/// Neighbouring distances blur the quantum levels, see `oracle/distorted.txt`.
pub fn trapped_pairs(gamma: f64, r_c: f64, w: f64, kt: &[f64]) -> (Vec<[f64; 2]>, f64) {
    /// Multiples followed one by one; higher ones merge with the free passages.
    const M: usize = 12;
    let rc = (r_c * r_c + 2.0 / gamma).sqrt();
    let mut out = vec![[0.0; 2]; kt.len()];
    for m in 1..=M {
        let wm = w / m as f64;
        let Some(e) = Orbit::find(rc, wm) else { continue };
        let o = Orbit::new(rc, e);
        let d = 1e-4 * e;
        let (e0, e1) = (e - d, (e + d).min((1.0 - 1e-9) / rc));
        let slope = (Orbit::new(rc, e1).w - Orbit::new(rc, e0).w) / (e1 - e0);
        let f = o.fourier(rc, m).powi(2) / (wm * m as f64 * slope) * if m == M { 0.5 } else { 1.0 };
        for (o, &t) in out.iter_mut().zip(kt) {
            o[usize::from(m % 2 == 0)] += f * ((e + 0.5 * w) / t).exp();
        }
    }
    (out, Orbit::find(rc, w / M as f64).unwrap_or(1.0 / rc) + 0.5 * w)
}

/// Bound states of distant pairs at one distance: their response to the two forces.
#[derive(Clone, Debug, PartialEq)]
pub struct Distant {
    /// `r_c^2 d ln r_c` of the cell.
    pub weight: f64,
    /// Half its width in `ln r_c`; the slopes of the poles refer to this variable.
    pub h: f64,
    pub e: f64,
    /// `f^2/(w - x)` summed is the response to `F_0` and `F_1`.
    pub poles: [Vec<Pole>; 2],
}

impl Distant {
    /// `sum_f |<f|F_a|i>|^2 pi delta(E_f - E_i - w)` averaged over the cell.
    pub fn absorption(&self, a: usize, w: f64) -> f64 {
        cell_average(&self.poles[a], self.h, w).im
    }
}

/// Bound states of `V_00(r_c, z)` with binding energies above [`CHI_FAR`].
///
/// So far from the proton the Landau levels of the pair do not mix, and every proton
/// level has the same potential. A complex-scaled basis holds the continuum.
pub fn distant_states(gamma: f64, r_c: f64, h: f64) -> Vec<Distant> {
    let am = 1.0 / gamma.sqrt();
    assert!(r_c > FAR * am, "distant_states: r_c = {r_c} a0 at gamma = {gamma}");
    let mesh = ZMesh { first: 0.4 * r_c.min(3.0) / am, h_max: 1.6, z_max: 50.0, ecs: Some((1.5f64.max(0.5 * r_c), 0.35)), ..Default::default() };
    let ch = [Chan { n: 0, s: 0 }, Chan { n: 0, s: 1 }];
    let one = Channels::new(gamma, &ch[..1], &mesh, r_c, 60.0);
    let z = &one.grid.z;
    let v = distant(gamma, r_c, 2, z);
    // dV/dz: V is analytic, a difference over 2e-3 r_c is good to 1e-10.
    let step = 1e-3 * r_c;
    let at = |k: f64| distant(gamma, r_c, 1, &z.iter().map(|z| *z + c64(k * step, 0.0)).collect::<Vec<_>>()).swap_remove(0);
    let v = [at(1.0), at(-1.0), at(2.0), at(-2.0), v[1].clone()];
    // F_0 = dV/dz and F_1 = -V_01/a_m
    let f: [Vec<C64>; 2] = [
        (0..z.len()).map(|i| ((v[0][i] - v[1][i]).scale(8.0) - (v[2][i] - v[3][i])).scale(1.0 / (12.0 * step))).collect(),
        v[4].iter().map(|v| v.scale(-1.0 / am)).collect(),
    ];
    let [even, odd] = [0, 1].map(|p| one.channel(p, 0));
    // Node 0 is absent in the odd functions.
    let me = |a: (usize, &[C64]), b: (usize, &[C64]), f: &[C64]| -> C64 {
        let o = a.0.max(b.0);
        a.1[o - a.0..].iter().zip(&b.1[o - b.0..]).zip(&f[o..]).fold(c64(0.0, 0.0), |s, ((x, y), f)| s + *x * *y * *f)
    };
    let states = [even, odd];
    let mut out = vec![];
    for p in 0..2 {
        // dE/d ln r_c = r_c <dV/dr_c> = sqrt2 r_c <F_1>
        let slope = |p: usize, j: usize| {
            let (e, s) = &states[p];
            if e[j].re < 0.0 { std::f64::consts::SQRT_2 * r_c * me((p, &s[j]), (p, &s[j]), &f[1]).re } else { 0.0 }
        };
        for (i, e) in states[p].0.iter().enumerate().filter(|(_, e)| e.re < -CHI_FAR) {
            assert!(e.im.abs() < 1e-6, "distant_states: r_c = {r_c}, E = {e:?} is not resolved");
            let own = slope(p, i);
            let poles = std::array::from_fn(|a| {
                let q = if a == 0 { 1 - p } else { p };
                let (ef, sf) = &states[q];
                (0..ef.len())
                    .filter(|&j| q != p || j != i)
                    .map(|j| {
                        let m = me((p, &states[p].1[i]), (q, &sf[j]), &f[a]);
                        Pole { w: ef[j] - *e, d2: m * m, dw: slope(q, j) - own }
                    })
                    .collect()
            });
            out.push(Distant { weight: 2.0 * h * r_c * r_c, h, e: e.re, poles });
        }
    }
    out
}

/// Binding energies down to which the atomic table and [`distant_states`] list bound
/// states. Weaker ones form a dense series that continues the free pairs below zero.
pub const CHI_NEAR: f64 = 0.22;
pub const CHI_FAR: f64 = 0.05;
/// Distances, a0: quantum orbits up to `R_FAR`, classical ones up to `R_WEAK`, beyond
/// it `exp(e^2/(r_c kT))` times Born.
const R_FAR: f64 = 12.0;
const R_WEAK: f64 = 100.0;

/// Absorption by pairs that are not in the atomic table, relative to the Born
/// approximation: free pairs at all distances and bound ones beyond `seam`.
#[derive(Clone, Debug, PartialEq)]
pub struct Pairs {
    /// End of the atomic table, a0.
    pub seam: f64,
    /// Domain in photon energy and `kT`, Hartree.
    pub w: [f64; 2],
    pub kt: [f64; 2],
    /// Chebyshev coefficients in `ln w`, `ln kT` of the logarithms of the smooth part
    /// and of the Born approximation: `[part][a][i_w][i_t]`.
    pub c: Vec<f64>,
    pub far: Vec<Distant>,
}
/// [`Pairs`] at one photon energy.
pub struct PairsAt {
    kt: [f64; 2],
    /// `[part][a]`, series in `ln kT`.
    c: [[Cheb; 2]; 2],
    /// Energy and absorption of each distant state.
    far: Vec<(f64, [f64; 2])>,
}
/// Points in `ln w` and `ln kT`.
const NW: usize = 40;
const NT: usize = 8;

impl Pairs {
    /// `Int r_c dr_c S_a` for `a = 0` and `|a| = 1` without the bound states of
    /// [`distant_states`], and in Born approximation.
    pub fn smooth(gamma: f64, seam: f64, w: f64, kt: &[f64]) -> [Vec<[f64; 2]>; 2] {
        assert!(seam * gamma.sqrt() > 5.0 && seam < R_FAR, "Pairs: seam = {seam} a0 at gamma = {gamma}");
        let t_hi = kt.iter().fold(0.0f64, |a, t| a.max(*t));
        let v = (24.0 * t_hi).sqrt();
        let am = 1.0 / gamma.sqrt();
        // Gauss rules in r_c^2 inside a_m, in ln r_c outside: (r_c, r_c dr_c).
        let mut nodes: Vec<(f64, f64)> = vec![];
        let (x, g) = gauss_legendre(4);
        nodes.extend(x.iter().zip(&g).map(|(x, g)| (am * (0.5 * (1.0 + x)).sqrt(), 0.25 * am * am * g)));
        let mut panel = |a: f64, b: f64, n: usize| {
            let ((x, g), l) = (gauss_legendre(n), 0.5 * (b / a).ln());
            nodes.extend(x.iter().zip(&g).map(|(x, g)| (a * (l * (1.0 + x)).exp(), l * g)).map(|(r, w)| (r, w * r * r)));
        };
        let mid = (am * seam).sqrt();
        panel(am, mid, 7);
        panel(mid, seam, 7);
        panel(seam, 4.0, 6);
        panel(4.0, R_FAR, 5);
        panel(R_FAR, 35.0, 5);
        panel(35.0, R_WEAK, 4);
        panel(R_WEAK, (18.0 * v / w).max(2.0 * R_WEAK), 12);
        let (mut num, mut den) = (vec![[0.0; 2]; kt.len()], vec![[0.0; 2]; kt.len()]);
        {
            for (rc, c) in nodes {
                let born = born_pairs(gamma, rc, w, kt);
                // Far beyond v/w nothing is left.
                let gone = born.iter().zip(&den).all(|(b, d)| c * b[0] < 1e-9 * d[0] && c * b[1] < 1e-9 * d[1]);
                let all: Vec<[f64; 2]> = if gone {
                    vec![[0.0; 2]; kt.len()]
                } else if rc < R_WEAK {
                    let (mut s, below) = if rc < R_FAR {
                        (vec![[0.0; 2]; kt.len()], if rc < seam { CHI_NEAR } else { CHI_FAR })
                    } else {
                        trapped_pairs(gamma, rc, w, kt)
                    };
                    for (s, f) in s.iter_mut().zip(free_pairs(gamma, rc, w, kt, 1, Waves::Distorted, below)) {
                        *s = [s[0] + f[1], s[1] + f[2]];
                    }
                    s
                } else {
                    born.iter().zip(kt).map(|(b, t)| b.map(|b| b * (1.0 / (rc * t)).exp())).collect()
                };
                for i in 0..kt.len() {
                    for a in 0..2 {
                        num[i][a] += c * all[i][a];
                        den[i][a] += c * born[i][a];
                    }
                }
            }
        }
        [num, den]
    }
    pub fn new(gamma: f64, seam: f64, w: [f64; 2], kt: [f64; 2]) -> Pairs {
        let lt = Cheb::nodes(kt[0].ln(), kt[1].ln(), NT);
        let t: Vec<f64> = lt.iter().map(|x| x.exp()).collect();
        let lw = Cheb::nodes(w[0].ln(), w[1].ln(), NW);
        let y = par(NW, |i| Pairs::smooth(gamma, seam, lw[i].exp(), &t));
        let mut c = Vec::with_capacity(4 * NW * NT);
        for part in 0..2 {
            for a in 0..2 {
                // First in kT, then in w.
                let rows: Vec<Vec<f64>> = y.iter().map(|y| Cheb::from_nodes(kt[0].ln(), kt[1].ln(), &y[part].iter().map(|v| v[a].ln()).collect::<Vec<_>>()).c).collect();
                let cols: Vec<Vec<f64>> = (0..NT).map(|j| Cheb::from_nodes(w[0].ln(), w[1].ln(), &rows.iter().map(|r| r[j]).collect::<Vec<_>>()).c).collect();
                for i in 0..NW {
                    c.extend(cols.iter().map(|x| x[i]));
                }
            }
        }
        const CELL: f64 = 0.05;
        let n = ((R_FAR / seam).ln() / CELL).ceil() as usize;
        let h = 0.5 * (R_FAR / seam).ln() / n as f64;
        let far = par(n, |i| distant_states(gamma, seam * (h * (2 * i + 1) as f64).exp(), h)).concat();
        Pairs { seam, w, kt, c, far }
    }
    pub fn at(&self, w: f64) -> PairsAt {
        let tol = 1.0 + 1e-9;
        assert!(w * tol >= self.w[0] && w <= self.w[1] * tol, "Pairs::at: w = {w} Ha outside {:?}", self.w);
        let c = std::array::from_fn(|part| {
            std::array::from_fn(|a| {
                let at = |j: usize| {
                    let c = (0..NW).map(|i| self.c[((part * 2 + a) * NW + i) * NT + j]).collect();
                    Cheb { a: self.w[0].ln(), b: self.w[1].ln(), c }.eval(w.ln())
                };
                Cheb { a: self.kt[0].ln(), b: self.kt[1].ln(), c: (0..NT).map(at).collect() }
            })
        });
        let far = self.far.iter().map(|d| (d.e, [0, 1].map(|a| (d.weight / PI * d.absorption(a, w)).max(0.0)))).collect();
        PairsAt { kt: self.kt, c, far }
    }
}
impl PairsAt {
    /// Absorption relative to Born for `a = 0` and `|a| = 1`.
    pub fn eval(&self, kt: f64) -> [f64; 2] {
        let tol = 1.0 + 1e-9;
        assert!(kt * tol >= self.kt[0] && kt <= self.kt[1] * tol, "PairsAt::eval: kT = {kt} Ha outside {:?}", self.kt);
        let mut far = [0.0; 2];
        for (e, s) in &self.far {
            let b = (-e / kt).exp();
            (far[0], far[1]) = (far[0] + b * s[0], far[1] + b * s[1]);
        }
        std::array::from_fn(|a| (self.c[0][a].eval(kt.ln()).exp() + far[a]) / self.c[1][a].eval(kt.ln()).exp())
    }
}

/// `Lambda_a`, `a = -1, 0, +1`, at photon energy `w` for each temperature in `kt`,
/// with proton levels `N < levels` and free pairs only.
pub fn logarithms(gamma: f64, w: f64, kt: &[f64], levels: usize, waves: Waves) -> Vec<[f64; 3]> {
    assert!(gamma > 100.0 && w > 0.0 && levels > 0 && kt.iter().all(|t| *t > 0.0), "distorted::logarithms: gamma = {gamma}, w = {w}, levels = {levels}, kT = {kt:?}");
    let am = 1.0 / gamma.sqrt();
    let t_hi = kt.iter().fold(0.0f64, |a, t| a.max(*t));
    const DLR: f64 = 0.4;
    // The matrix elements fall like exp(-r_c dk) with dk > w/v.
    let r_hi = 18.0 * (2.0 * 12.0 * t_hi).sqrt() / w + 5.0 * am;
    let nr = ((r_hi / (0.02 * am)).ln() / DLR).ceil() as usize;
    let parts = par(nr + 1, |ir| {
        let rc = r_hi * (-(ir as f64) * DLR).exp();
        free_pairs(gamma, rc, w, kt, levels, waves, 0.0).iter().map(|s| s.map(|x| x * rc * rc * DLR)).collect::<Vec<_>>()
    });
    kt.iter()
        .enumerate()
        .map(|(i, &t)| {
            let z: f64 = (0..levels).map(|n| (-(n as f64) * gamma * ME_MP / t).exp()).sum();
            std::array::from_fn(|a| PREFACTOR / z * parts.iter().map(|p| p[i][a]).sum::<f64>())
        })
        .collect()
}
/// `3 pi^2/(2 sqrt(mu))`, `mu = 1/(1 + m_e/m_p)`.
const PREFACTOR: f64 = 1.5 * PI * PI * 1.000_272_271_5;
