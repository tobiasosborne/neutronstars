//! The atomic table of one field strength: every state and every transition of
//! hydrogen at all transverse pseudomomenta.
//!
//! Truth: `opacity.h-moving-coupled-channels`, `opacity.h-finite-mass-scaling`.
//!
//! The pseudomomentum axis is cut into cells. Each cell holds the states at its
//! midpoint with their exact slopes `dE/dK`, and for each state and polarisation
//! the poles of the dipole response. A pole integrated over its cell with these
//! slopes gives the motional ("magnetic") line profile without line tracking.
//!
//! Atomic units; energies from `(hbar w_ce + hbar w_cp)/2`.

use crate::constants::ME_MP;
use crate::constants::{KB, RY};
use crate::distorted::{CHI_NEAR, Distant, FAR, Pairs};
use crate::hydrogen::{Mesh, at_rest};
use crate::linalg::{C64, Num, c64};
use crate::moving::{Chan, Channels, Solved, State, ZMesh, electron_drift};

/// Numerical resolution of the table.
#[derive(Clone, Copy, Debug)]
pub struct Grid {
    /// Cell width in units of the mixing momentum `K_c = sqrt(2 M |E_0|)`.
    pub dk: f64,
    /// Largest |E| of the single-channel states kept, Hartree.
    pub e_cut: f64,
    pub z: ZMesh,
    /// Proton Landau levels that initial states may occupy.
    pub levels: usize,
    /// Channels above the highest initial level.
    pub extra: usize,
    /// Largest guiding-centre distance, a0, or 15 magnetic lengths if that is more:
    /// beyond it the proton levels of a pair no longer mix.
    pub rc_max: f64,
    /// Lowest photon energy, Hartree.
    pub w_min: f64,
}
impl Default for Grid {
    fn default() -> Self {
        Grid { dk: 0.07, e_cut: 70.0, z: ZMesh { z_max: 11.0, ..Default::default() }, levels: 10, extra: 3, rc_max: 0.5, w_min: 0.01 }
    }
}

/// One pole of a dipole response: position above the initial state, strength,
/// and the slope of the position with `K`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Pole {
    pub w: C64,
    pub d2: C64,
    pub dw: f64,
}
#[derive(Clone, Debug)]
pub struct Level {
    pub odd: usize,
    pub e: f64,
    pub de: f64,
    /// Longitudinal plus Coulomb energy, positive for a bound state.
    pub chi: f64,
    pub lz: f64,
    pub lperp: f64,
    /// Autoionisation width, Hartree.
    pub width: f64,
    /// Response for alpha = -1, 0, +1.
    pub poles: [Vec<Pole>; 3],
    /// False wing of the response to alpha = -1, +1, see [`false_wing`].
    pub wing: [Wing; 2],
}
/// `m/((w - c)^2 + theta)`, to be subtracted from the imaginary part of a response.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Wing {
    pub m: f64,
    pub c: f64,
    pub theta: f64,
}
impl Wing {
    pub fn at(&self, w: f64) -> f64 {
        if self.m == 0.0 { 0.0 } else { self.m / ((w - self.c).powi(2) + self.theta) }
    }
}
#[derive(Clone, Debug)]
pub struct Cell {
    pub k: [f64; 2],
    pub mid: f64,
    pub levels: Vec<Level>,
    /// Growth of the complex reduction, a measure of lost digits.
    pub growth: f64,
}
#[derive(Clone, Debug)]
pub struct Atoms {
    pub gamma: f64,
    /// Exact binding energy of the ground state at rest, Hartree.
    pub e0: f64,
    /// Proton Landau levels tabulated.
    pub levels: usize,
    /// End of the basis, Hartree: the continuum is complete some way below it.
    pub e_cut: f64,
    pub cells: Vec<Cell>,
    /// Absorption by pairs that are in no bound state of the table.
    pub pairs: Pairs,
}

/// Largest width of a state that is counted as bound, Hartree.
const WIDTH: f64 = 0.03;
/// Widths below this are noise of the contracted basis, Hartree.
const REAL: f64 = 1e-4;

impl Atoms {
    pub fn new(b_gauss: f64, g: &Grid) -> Atoms {
        let gamma = crate::hydrogen::gamma_of(b_gauss);
        let am = 1.0 / gamma.sqrt();
        let w_cp = gamma * ME_MP;
        let rest = Mesh { k: 9, p: 8, ..Default::default() };
        let e0 = -at_rest(gamma, 0, false, 1, rest)[0];
        let kc = (2.0 * e0 / ME_MP).sqrt();
        // Below k_x: basis on the proton. Above: basis on the guiding centre.
        let dk = g.dk * kc;
        let k_x = dk * (1.15 * kc / dk).ceil();
        // The linear coupling spreads a state over about K^2/(2 gamma) proton levels.
        let spread = |k: f64| (0.5 * k * k / gamma + 0.7 * k / gamma.sqrt()).ceil() as usize;
        let ns = g.levels + g.extra + spread(k_x);
        let mut edges: Vec<f64> = (0..=(k_x / dk).round() as usize).map(|i| i as f64 * dk).collect();
        let end = g.rc_max.max(1.07 * FAR * am) * gamma;
        while *edges.last().unwrap() < end {
            let k = *edges.last().unwrap();
            edges.push(k * (1.0 + 2.5 * g.dk));
        }
        let ch: Vec<Chan> = (0..ns).map(|s| Chan { n: 0, s }).collect();
        // Exact energies at rest for the channels that carry the tightly bound states.
        let exact: Vec<f64> = par(ns, |s| at_rest(gamma, s, false, 1, Mesh { w: 42.0 + 2.0 * s as f64, ..rest })[0] - s as f64 * w_cp);
        let mut near = Channels::new(gamma, &ch, &g.z, 0.0, g.e_cut);
        for (s, e) in exact.iter().enumerate() {
            near.correct(s, *e);
        }
        let near = &near;
        let cells = par(edges.len() - 1, |i| {
            let k = [edges[i], edges[i + 1]];
            let mid = 0.5 * (k[0] + k[1]);
            let solved = if mid < k_x {
                near.at_with(mid, g.levels + g.extra + spread(mid)).solve()
            } else {
                // Smooth displaced potentials: every state of a grid scaled to r_c.
                let rc = mid / gamma;
                let ch: Vec<Chan> = (0..g.levels + if rc < 10.0 * am { g.extra } else { g.extra.min(2) }).map(|s| Chan { n: 0, s }).collect();
                let z = ZMesh { first: g.z.first.max(0.4 * rc / am), ..g.z };
                Channels::new(gamma, &ch, &z, rc, (40.0 / (rc * rc)).max(1.5 * g.e_cut)).at(mid).solve()
            };
            cell(&solved, k, mid, g.levels as f64 * w_cp, g.e_cut)
        });
        // Temperatures and photon energies of `Matter::Partial`.
        let kt = [KT_LOW * KB / (2.0 * RY), (g.levels as f64 * w_cp / -TAIL.ln()).min(KT_HIGH)];
        assert!(kt[1] > 1.2 * kt[0] && g.e_cut > MARGIN, "Atoms::new: {} proton levels cover too few temperatures at B = {b_gauss} G, or e_cut = {} Ha is too low", g.levels, g.e_cut);
        let pairs = Pairs::new(gamma, edges[edges.len() - 1] / gamma, [g.w_min, g.e_cut - MARGIN], kt);
        Atoms { gamma, e0, levels: g.levels, e_cut: g.e_cut, cells, pairs }
    }
}

/// Lowest temperature, K; highest, Hartree; largest fraction of atoms allowed above
/// the tabulated proton levels.
pub const KT_LOW: f64 = 1.8e5;
pub const KT_HIGH: f64 = 10.4;
pub const TAIL: f64 = 0.02;
/// Distance of the highest photon energy from `e_cut`, Hartree.
pub const MARGIN: f64 = 10.0;

fn cell(s: &Solved, k: [f64; 2], mid: f64, e_max: f64, e_cut: f64) -> Cell {
    // One proton level more than the initial states need, for the slopes of the lines.
    let all = s.states(e_max + 1.1 * s.m.gamma * ME_MP, WIDTH);
    // Weaker binding does not fit into the box. States whose transverse kinetic energy
    // `E + chi` lies in the last channels lack the levels they would be excited to.
    let top = e_max - 0.5 * s.m.gamma * ME_MP;
    let st: Vec<&State> = all.iter().filter(|s| s.e.re + s.chi < top && s.chi > CHI_NEAR).collect();
    // Nothing decays below the lowest threshold, whatever a finite box says.
    let decay = |e: C64| if e.re < 0.0 { 0.0 } else { e.im.min(0.0) };
    let mut levels: Vec<Level> = st
        .iter()
        .map(|s| Level { odd: s.odd, e: s.e.re, de: s.de, chi: s.chi, lz: s.lz, lperp: s.lperp, width: if decay(s.e) > -REAL { 0.0 } else { -2.0 * s.e.im }, poles: Default::default(), wing: Default::default() })
        .collect();
    for odd in 0..2 {
        // Vectors that end in this parity.
        let mut who = vec![];
        let mut d = vec![];
        for (i, x) in st.iter().enumerate() {
            for pol in [-1, 0, 1] {
                if (pol == 0) == (x.odd != odd) {
                    who.push((i, (pol + 1) as usize));
                    d.push(s.m.dipole(x.odd, pol, &x.vec));
                }
            }
        }
        if d.is_empty() {
            continue;
        }
        let (e, r) = s.poles(odd, &d);
        let total: Vec<f64> = (0..d.len()).map(|j| r.iter().map(|r| r[j].mag()).sum()).collect();
        for (e, r) in e.iter().zip(&r) {
            // Slope of the final state: known for bound ones, small for the continuum.
            let slope = all.iter().find(|x| x.odd == odd && (x.e - *e).mag() < 1e-7 * (1.0 + e.mag())).map_or(0.0, |x| x.de);
            for (j, &(i, a)) in who.iter().enumerate() {
                let w = *e - st[i].e;
                // Together the false widths of weakly bound final states are a smooth
                // continuum with the right strength: they stay.
                let im = e.im.min(0.0) + decay(st[i].e);
                // The state itself: a constant dipole moment, no response.
                if st[i].odd == odd && w.mag() < 1e-7 * (1.0 + e.mag()) {
                    continue;
                }
                if r[j].mag() > 1e-9 * total[j] {
                    let d2 = r[j] * electron_drift(s.m.gamma, a as i32 - 1, w);
                    let mut p = Pole { w: c64(w.re, im), d2, dw: slope - st[i].de };
                    if im > -REAL {
                        // Both ends are bound: energy and dipole element are real.
                        (p.w.im, p.d2.im) = (0.0, 0.0);
                    }
                    levels[i].poles[a].push(p);
                }
            }
        }
    }
    for l in &mut levels {
        complete(l, e_cut);
        // Only a state above the lowest threshold can decay.
        if l.e > 0.0 {
            l.wing = [-1.0, 1.0].map(|a| false_wing(&l.poles[(a + 1.0) as usize], a * s.m.gamma * ME_MP));
        }
    }
    Cell { k, mid, levels, growth: s.tri[0].growth.max(s.tri[1].growth) }
}

/// Account for the states beyond the end of the basis at `e_cut`.
fn complete(l: &mut Level, e_cut: f64) {
    let sum = |p: &[Pole], f: &dyn Fn(&Pole) -> C64| p.iter().fold(c64(0.0, 0.0), |s, p| s + f(p));
    let mut end = None;
    if l.width == 0.0 {
        // Longitudinal: one pole that restores the two moments known exactly,
        // sum d^2 = <z^2> and sum w d^2 = 1/(2 mu).
        let p = &mut l.poles[1];
        let d2 = c64(l.lz * l.lz, 0.0) - sum(p, &|p| p.d2);
        let w = (c64(0.5 * (1.0 + ME_MP), 0.0) - sum(p, &|p| p.w * p.d2)) / d2;
        // Where the basis is complete the moments differ by rounding only.
        if d2.mag() > 1e-5 * l.lz * l.lz && w.im < 0.0 && w.re > 0.5 * e_cut {
            end = Some((w, d2.re / d2.im));
            p.push(Pole { w, d2, dw: 0.0 });
        }
    }
    for p in &mut l.poles {
        // The summed strength is a mean square radius, hence real. An imaginary part
        // would act as a spurious absorption ~ 1/omega at all frequencies.
        let s = sum(p, &|p| if p.w.im < 0.0 { p.d2 } else { c64(0.0, 0.0) });
        match end {
            // Transverse: the same missing final states, strength from Im s = 0.
            Some((w, slope)) => p.push(Pole { w, d2: c64(slope, 1.0).scale(-s.im), dw: 0.0 }),
            // Lines between bound states are real by themselves; remove the common
            // phase of the rest.
            None => {
                let turn = c64(s.re, -s.im).scale(1.0 / s.norm2().sqrt().max(f64::MIN_POSITIVE));
                p.iter_mut().filter(|p| p.w.im < 0.0).for_each(|p| p.d2 = p.d2 * turn);
            }
        }
    }
}

/// Far from the cyclotron line `c = +-w_cp` a pair absorbs circular light through the
/// Coulomb force alone. For a transition `i -> f` of energy `w`, `(w - c) d = [V, b^+]`
/// exactly, so with `sum d2 = D` real
///
/// `sum d2 (w_p - c)^2/(w_p - w) = (w - c)^2 sum d2/(w_p - w) + sum d2 w_p + (w - 2c) D`.
///
/// The left side is the absorption by the force. The first term on the right is the
/// response itself, and `Im sum d2 w_p` is the part of its wing that is false: it comes
/// from the width of an autoionising initial state, whose decay interferes with the
/// decay of the final state. Near the line both widths are real and `theta` hides the
/// correction.
fn false_wing(p: &[Pole], c: f64) -> Wing {
    let Some(line) = p.iter().max_by(|x, y| x.d2.mag().total_cmp(&y.d2.mag())) else {
        return Wing::default();
    };
    let m = -p.iter().map(|p| (p.d2 * p.w).im).sum::<f64>();
    Wing { m, c, theta: 9.0 * ((line.w.re - c).powi(2) + line.w.im.powi(2)) }
}

/// Threads for table building: `RAYON_NUM_THREADS` if set, else all cores.
pub fn threads() -> usize {
    match std::env::var("RAYON_NUM_THREADS") {
        Ok(s) => s.parse().ok().filter(|&n| n > 0).unwrap_or_else(|| panic!("RAYON_NUM_THREADS = {s:?} is not a positive integer")),
        Err(_) => std::thread::available_parallelism().map_or(4, |n| n.get()),
    }
}

/// Run `f(0..n)` on all cores and return the results in order.
pub(crate) fn par<T: Send>(n: usize, f: impl Fn(usize) -> T + Sync) -> Vec<T> {
    // A nested call runs on the thread that makes it.
    thread_local!(static BUSY: std::cell::Cell<bool> = const { std::cell::Cell::new(false) });
    if BUSY.get() {
        return (0..n).map(f).collect();
    }
    let next = std::sync::atomic::AtomicUsize::new(0);
    let threads = threads().min(n.max(1));
    let mut out: Vec<(usize, T)> = std::thread::scope(|s| {
        let h: Vec<_> = (0..threads)
            .map(|_| {
                s.spawn(|| {
                    BUSY.set(true);
                    let mut v = vec![];
                    loop {
                        let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        if i >= n {
                            return v;
                        }
                        v.push((i, f(i)));
                    }
                })
            })
            .collect();
        h.into_iter().flat_map(|h| h.join().expect("worker panicked")).collect()
    });
    out.sort_by_key(|x| x.0);
    out.into_iter().map(|x| x.1).collect()
}

/// Bump when anything that enters the table changes.
const VERSION: u64 = 17;
const MAGIC: u64 = u64::from_le_bytes(*b"nsatoms\0");

impl Atoms {
    /// [`Atoms::new`] with a file cache of our own result. The file is used only if
    /// version, field, grid and checksum all match; otherwise it is recomputed.
    pub fn cached(b_gauss: f64, g: &Grid, dir: &std::path::Path) -> std::io::Result<Atoms> {
        let key = Atoms::key(b_gauss, g);
        let path = dir.join(format!("atoms-{:016x}.bin", fnv(&key)));
        std::fs::create_dir_all(dir)?;
        // Processes that want the same table wait for the first one to finish it.
        let lock = std::fs::File::create(path.with_extension("lock"))?;
        lock.lock()?;
        if let Ok(raw) = std::fs::read(&path) {
            let w: Vec<u64> = raw.as_chunks::<8>().0.iter().map(|c| u64::from_le_bytes(*c)).collect();
            if raw.len() % 8 == 0 && w.len() > key.len() + 1 && w[..key.len()] == key && fnv(&w[..w.len() - 1]) == w[w.len() - 1] {
                return Ok(Atoms::unpack(&w[key.len()..w.len() - 1]));
            }
        }
        let a = Atoms::new(b_gauss, g);
        let mut w = key;
        a.pack(&mut w);
        w.push(fnv(&w));
        // Write aside and rename, so that a reader never sees half a file.
        let tmp = path.with_extension(format!("{}.tmp", std::process::id()));
        std::fs::write(&tmp, w.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<u8>>())?;
        std::fs::rename(&tmp, &path)?;
        Ok(a)
    }
    fn key(b: f64, g: &Grid) -> Vec<u64> {
        let text = format!("{b:e} {g:?}");
        vec![MAGIC, VERSION, b.to_bits(), fnv(&text.bytes().map(u64::from).collect::<Vec<_>>())]
    }
    fn pack(&self, w: &mut Vec<u64>) {
        let mut f = |x: &[f64]| w.extend(x.iter().map(|x| x.to_bits()));
        f(&[self.gamma, self.e0, self.levels as f64, self.e_cut, self.cells.len() as f64]);
        for c in &self.cells {
            f(&[c.k[0], c.k[1], c.mid, c.growth, c.levels.len() as f64]);
            for l in &c.levels {
                f(&[l.odd as f64, l.e, l.de, l.chi, l.lz, l.lperp, l.width]);
                l.wing.iter().for_each(|w| f(&[w.m, w.c, w.theta]));
                for p in &l.poles {
                    f(&[p.len() as f64]);
                    for p in p {
                        f(&[p.w.re, p.w.im, p.d2.re, p.d2.im, p.dw]);
                    }
                }
            }
        }
        let p = &self.pairs;
        f(&[p.seam, p.w[0], p.w[1], p.kt[0], p.kt[1], p.c.len() as f64, p.far.len() as f64]);
        f(&p.c);
        for d in &p.far {
            f(&[d.weight, d.h, d.e]);
            for p in &d.poles {
                f(&[p.len() as f64]);
                for p in p {
                    f(&[p.w.re, p.w.im, p.d2.re, p.d2.im, p.dw]);
                }
            }
        }
    }
    fn unpack(w: &[u64]) -> Atoms {
        let mut i = w.iter().map(|&x| f64::from_bits(x));
        let mut f = || i.next().expect("Atoms::unpack: file ends early");
        let (gamma, e0, levels, e_cut, n) = (f(), f(), f() as usize, f(), f() as usize);
        let cells = (0..n)
            .map(|_| {
                let (k, mid, growth, n) = ([f(), f()], f(), f(), f() as usize);
                let levels = (0..n)
                    .map(|_| Level {
                        odd: f() as usize,
                        e: f(),
                        de: f(),
                        chi: f(),
                        lz: f(),
                        lperp: f(),
                        width: f(),
                        wing: std::array::from_fn(|_| Wing { m: f(), c: f(), theta: f() }),
                        poles: std::array::from_fn(|_| {
                            (0..f() as usize).map(|_| Pole { w: c64(f(), f()), d2: c64(f(), f()), dw: f() }).collect()
                        }),
                    })
                    .collect();
                Cell { k, mid, levels, growth }
            })
            .collect();
        let (seam, w, kt, nc, nf) = (f(), [f(), f()], [f(), f()], f() as usize, f() as usize);
        let c = (0..nc).map(|_| f()).collect();
        let far = (0..nf)
            .map(|_| {
                let (weight, h, e) = (f(), f(), f());
                let poles = std::array::from_fn(|_| (0..f() as usize).map(|_| Pole { w: c64(f(), f()), d2: c64(f(), f()), dw: f() }).collect());
                Distant { weight, h, e, poles }
            })
            .collect();
        let pairs = Pairs { seam, w, kt, c, far };
        Atoms { gamma, e0, levels, e_cut, cells, pairs }
    }
}
fn fnv(w: &[u64]) -> u64 {
    w.iter().flat_map(|x| x.to_le_bytes()).fold(0xcbf2_9ce4_8422_2325, |h, b| (h ^ u64::from(b)).wrapping_mul(0x100_0000_01b3))
}
