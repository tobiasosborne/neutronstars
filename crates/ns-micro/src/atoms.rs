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
use crate::hydrogen::{Mesh, at_rest};
use crate::linalg::{C64, Num, c64};
use crate::moving::{Chan, Channels, Solved, ZMesh};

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
    /// Largest guiding-centre distance, a0.
    pub rc_max: f64,
}
impl Default for Grid {
    fn default() -> Self {
        Grid { dk: 0.07, e_cut: 70.0, z: ZMesh { z_max: 11.0, ..Default::default() }, levels: 10, extra: 3, rc_max: 3.0 }
    }
}

/// One pole of a dipole response: position above the initial state, strength,
/// and the slope of the position with `K`.
#[derive(Clone, Copy, Debug)]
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
}

/// Largest width of a state that is counted as bound, Hartree.
const WIDTH: f64 = 0.03;
/// Widths below this are noise of the contracted basis, Hartree.
const REAL: f64 = 1e-4;
/// Smallest binding energy that is followed, Hartree.
const CHI_MIN: f64 = 0.05;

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
        while *edges.last().unwrap() < g.rc_max * gamma {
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
                let ch: Vec<Chan> = (0..g.levels + if rc < 10.0 * am { g.extra } else { 1 }).map(|s| Chan { n: 0, s }).collect();
                let z = ZMesh { first: g.z.first.max(0.4 * rc / am), ..g.z };
                Channels::new(gamma, &ch, &z, rc, (40.0 / (rc * rc)).max(1.5 * g.e_cut)).at(mid).solve()
            };
            cell(&solved, k, mid, g.levels as f64 * w_cp, g.e_cut)
        });
        Atoms { gamma, e0, levels: g.levels, e_cut: g.e_cut, cells }
    }
}

fn cell(s: &Solved, k: [f64; 2], mid: f64, e_max: f64, e_cut: f64) -> Cell {
    let mut st = s.states(e_max, WIDTH);
    st.retain(|s| s.chi > CHI_MIN);
    let mut levels: Vec<Level> = st
        .iter()
        .map(|s| Level { odd: s.odd, e: s.e.re, de: s.de, chi: s.chi, lz: s.lz, lperp: s.lperp, width: if s.e.im.abs() < REAL { 0.0 } else { -2.0 * s.e.im }, poles: Default::default() })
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
            let slope = st.iter().find(|x| x.odd == odd && (x.e - *e).mag() < 1e-7 * (1.0 + e.mag())).map_or(0.0, |x| x.de);
            for (j, &(i, a)) in who.iter().enumerate() {
                let w = *e - st[i].e;
                // The state itself: a constant dipole moment, no response.
                if st[i].odd == odd && w.mag() < 1e-7 * (1.0 + e.mag()) {
                    continue;
                }
                if r[j].mag() > 1e-9 * total[j] {
                    let mut p = Pole { w: c64(w.re, e.im.min(0.0) + st[i].e.im.min(0.0)), d2: r[j], dw: slope - st[i].de };
                    if e.im.abs().max(st[i].e.im.abs()) < REAL {
                        // Both ends are bound: energy and dipole element are real.
                        (p.w.im, p.d2.im) = (0.0, 0.0);
                    }
                    levels[i].poles[a].push(p);
                }
            }
        }
    }
    levels.iter_mut().for_each(|l| complete(l, e_cut));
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

/// Run `f(0..n)` on all cores and return the results in order.
pub(crate) fn par<T: Send>(n: usize, f: impl Fn(usize) -> T + Sync) -> Vec<T> {
    // A nested call runs on the thread that makes it.
    thread_local!(static BUSY: std::cell::Cell<bool> = const { std::cell::Cell::new(false) });
    if BUSY.get() {
        return (0..n).map(f).collect();
    }
    let next = std::sync::atomic::AtomicUsize::new(0);
    let threads = std::thread::available_parallelism().map_or(4, |n| n.get()).min(n.max(1));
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
const VERSION: u64 = 9;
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
                for p in &l.poles {
                    f(&[p.len() as f64]);
                    for p in p {
                        f(&[p.w.re, p.w.im, p.d2.re, p.d2.im, p.dw]);
                    }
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
                        poles: std::array::from_fn(|_| {
                            (0..f() as usize).map(|_| Pole { w: c64(f(), f()), d2: c64(f(), f()), dw: f() }).collect()
                        }),
                    })
                    .collect();
                Cell { k, mid, levels, growth }
            })
            .collect();
        Atoms { gamma, e0, levels, e_cut, cells }
    }
}
fn fnv(w: &[u64]) -> u64 {
    w.iter().flat_map(|x| x.to_le_bytes()).fold(0xcbf2_9ce4_8422_2325, |h, b| (h ^ u64::from(b)).wrapping_mul(0x100_0000_01b3))
}
