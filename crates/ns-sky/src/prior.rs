//! Pass 0 over the whole reduced archive: what the sky itself tells us
//! about distances and colours before any single star is placed.
//!
//! * parallax zero point against quasar candidates, per G and solution type;
//! * prior scale length L per sky cell and G bin, by EM on all parallaxes;
//! * colour prior (median and spread of BP-RP) per sky cell and G bin;
//! * source counts and flux moments per G bin, which decide the point/diffuse cut.

use crate::distance;
use crate::raw::{RawSource, flag};
use rayon::prelude::*;

pub const CELL_LEVEL: u32 = 4;
pub const N_CELL: usize = 3072;
/// G bins: < 9, then 1 mag wide to 21, then the rest.
pub const N_BIN: usize = 14;
pub const PER_BIN: usize = 256;
/// Extragalactic candidates are put here, kpc.
pub const FAR_KPC: f64 = 1e4;

#[inline]
pub fn g_bin(g: f64) -> usize {
    ((g - 8.0).floor()).clamp(0.0, (N_BIN - 1) as f64) as usize
}
/// Level-4 cell straight from Gaia's level-12 nested pixel in source_id.
#[inline]
pub fn cell_of(source_id: u64) -> usize {
    (source_id >> (35 + 2 * (12 - CELL_LEVEL))) as usize
}

/// Quasar candidate with quasar astrometry: no proper motion, no parallax.
#[inline]
pub fn is_extragalactic(r: &RawSource) -> bool {
    r.flags & (flag::QSO_CANDIDATE | flag::GALAXY_CANDIDATE) != 0
        && (r.parallax.is_nan() || (r.parallax.abs() < 4.0 * r.parallax_error && r.pmra.hypot(r.pmdec) < 1.0 + 4.0 * r.parallax_error))
}

/// Uniform reservoir of (parallax, sigma, colour) per (cell, bin).
pub struct Samples {
    seen: Vec<u32>,
    data: Vec<[f32; 3]>,
}

/// SplitMix64: a good, stateless 64-bit mixer; `seed` selects the ensemble member.
#[inline]
pub fn mix(id: u64, seed: u64) -> u64 {
    let mut z = id.wrapping_add(seed.wrapping_mul(0x9e37_79b9_7f4a_7c15)).wrapping_add(0x9e37_79b9_7f4a_7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}
/// Uniform deviate in (0, 1).
#[inline]
pub fn uniform(id: u64, seed: u64) -> f64 {
    ((mix(id, seed) >> 12) as f64 + 0.5) / (1u64 << 52) as f64
}

impl Default for Samples {
    fn default() -> Self {
        Self { seen: vec![0; N_CELL * N_BIN], data: vec![[f32::NAN; 3]; N_CELL * N_BIN * PER_BIN] }
    }
}
impl Samples {
    pub fn add(&mut self, r: &RawSource, g: f64, colour: f64) {
        let k = cell_of(r.source_id) * N_BIN + g_bin(g);
        let n = self.seen[k] as usize;
        self.seen[k] += 1;
        let j = if n < PER_BIN { n } else { (mix(r.source_id, 77) % (n as u64 + 1)) as usize };
        if j < PER_BIN {
            self.data[k * PER_BIN + j] = [r.parallax, r.parallax_error, colour as f32];
        }
    }
    fn slot(&self, k: usize) -> &[[f32; 3]] {
        &self.data[k * PER_BIN..k * PER_BIN + (self.seen[k] as usize).min(PER_BIN)]
    }
}

/// Everything pass 1 needs.
#[derive(Clone, Debug, PartialEq)]
pub struct Prior {
    /// mas, to subtract: [5-parameter, 6-parameter][G bin]
    pub zero: [[f64; N_BIN]; 2],
    /// kpc, [cell * N_BIN + bin]
    pub scale: Vec<f32>,
    /// BP-RP median and robust spread
    pub colour: Vec<[f32; 2]>,
}

fn median(v: &mut [f64]) -> f64 {
    let m = v.len() / 2;
    *v.select_nth_unstable_by(m, f64::total_cmp).1
}

impl Prior {
    /// `qso[type][bin]`: parallaxes of extragalactic sources with their sigmas.
    /// Bins with fewer than 200 quasars (the bright ones) take the value of the
    /// brightest bin that has them.
    pub fn zero_point(qso: &[Vec<Vec<(f32, f32)>>; 2]) -> [[f64; N_BIN]; 2] {
        let mut z = [[f64::NAN; N_BIN]; 2];
        for t in 0..2 {
            for b in 0..N_BIN {
                if qso[t][b].len() >= 200 {
                    // inverse-variance weighted mean of the central 4 sigma
                    let (mut s, mut w) = (0.0, 0.0);
                    for (p, e) in &qso[t][b] {
                        let q = 1.0 / (*e as f64).powi(2);
                        s += q * *p as f64;
                        w += q;
                    }
                    z[t][b] = s / w;
                }
            }
            let first = (0..N_BIN).find(|b| z[t][*b].is_finite()).unwrap_or_else(|| panic!("no quasars in any bin of type {t}"));
            for b in 0..N_BIN {
                if z[t][b].is_nan() {
                    z[t][b] = if b < first { z[t][first] } else { z[t][b - 1] };
                }
            }
        }
        z
    }

    pub fn fit(s: &Samples, zero: [[f64; N_BIN]; 2]) -> Self {
        // All-sky values per bin fill cells with fewer than 20 stars.
        let pool = |b: usize, f: &dyn Fn(&[f32; 3]) -> bool| -> Vec<[f32; 3]> {
            (0..N_CELL).step_by(3).flat_map(|c| s.slot(c * N_BIN + b).iter().filter(|x| f(x)).take(6).copied().collect::<Vec<_>>()).collect()
        };
        let fit_l = |v: &[[f32; 3]], b: usize, start: f64| {
            let p: Vec<(f64, f64)> = v.iter().filter(|x| !x[0].is_nan()).map(|x| (x[0] as f64 - zero[0][b], x[1] as f64)).collect();
            (p.len() >= 20).then(|| distance::fit_scale(&p, start))
        };
        let fit_c = |v: &[[f32; 3]]| {
            let mut c: Vec<f64> = v.iter().filter(|x| !x[2].is_nan()).map(|x| x[2] as f64).collect();
            (c.len() >= 20).then(|| {
                let m = median(&mut c);
                let s = 1.4826 * median(&mut c.iter().map(|x| (x - m).abs()).collect::<Vec<_>>());
                [m as f32, s.max(0.02) as f32]
            })
        };
        let sky: Vec<(f64, [f32; 2])> = (0..N_BIN).into_par_iter().map(|b| {
            let l = fit_l(&pool(b, &|x| !x[0].is_nan()), b, 1.0);
            let c = fit_c(&pool(b, &|x| !x[2].is_nan()));
            (l.unwrap_or(f64::NAN), c.unwrap_or([f32::NAN; 2]))
        }).collect();
        let near = |b: usize, ok: &dyn Fn(usize) -> bool| (0..N_BIN).filter(|j| ok(*j)).min_by_key(|j| j.abs_diff(b)).expect("no bin has data");
        let v: Vec<(f32, [f32; 2])> = (0..N_CELL * N_BIN).into_par_iter().map(|k| {
            let b = k % N_BIN;
            let l0 = sky[near(b, &|j| !sky[j].0.is_nan())].0;
            let c0 = sky[near(b, &|j| !sky[j].1[0].is_nan())].1;
            (fit_l(s.slot(k), b, l0).unwrap_or(l0) as f32, fit_c(s.slot(k)).unwrap_or(c0))
        }).collect();
        Self { zero, scale: v.iter().map(|x| x.0).collect(), colour: v.iter().map(|x| x.1).collect() }
    }

    pub fn save(&self, p: &std::path::Path) -> std::io::Result<()> {
        let mut b: Vec<u8> = bytemuck::cast_slice(self.zero.as_flattened()).to_vec();
        b.extend_from_slice(bytemuck::cast_slice(&self.scale));
        b.extend_from_slice(bytemuck::cast_slice(self.colour.as_flattened()));
        std::fs::write(p, b)
    }
    pub fn load(p: &std::path::Path) -> Result<Self, String> {
        let b = std::fs::read(p).map_err(|e| format!("{}: {e}", p.display()))?;
        let (n0, n1) = (2 * N_BIN * 8, N_CELL * N_BIN * 4);
        if b.len() != n0 + 3 * n1 {
            return Err(format!("{}: {} bytes, expected {}", p.display(), b.len(), n0 + 3 * n1));
        }
        let z: Vec<f64> = bytemuck::pod_collect_to_vec(&b[..n0]);
        let mut zero = [[0.0; N_BIN]; 2];
        zero.as_flattened_mut().copy_from_slice(&z);
        let c: Vec<f32> = bytemuck::pod_collect_to_vec(&b[n0 + n1..]);
        let out = Self { zero, scale: bytemuck::pod_collect_to_vec(&b[n0..n0 + n1]), colour: c.chunks_exact(2).map(|x| [x[0], x[1]]).collect() };
        if out.scale.iter().any(|l| !(*l > 0.0)) || out.colour.iter().flatten().any(|c| !c.is_finite()) {
            return Err(format!("{}: non-finite prior", p.display()));
        }
        Ok(out)
    }

    /// What is known about the distance of a source; ask it for quantiles.
    #[inline]
    pub fn knowledge(&self, r: &RawSource, g: f64) -> Knowledge {
        if is_extragalactic(r) {
            return Knowledge::Extragalactic;
        }
        let b = g_bin(g);
        let l = self.scale[cell_of(r.source_id) * N_BIN + b] as f64;
        if r.parallax.is_nan() {
            return Knowledge::PriorOnly(l);
        }
        let six = (r.flags & flag::SIX_PARAM != 0) as usize;
        Knowledge::Parallax(distance::posterior(r.parallax as f64 - self.zero[six][b], r.parallax_error as f64, l))
    }
    /// Distance quantile `q` of a source, kpc.
    #[inline]
    pub fn distance(&self, r: &RawSource, g: f64, q: f64) -> f64 {
        self.knowledge(r, g).quantile(q)
    }
}

pub enum Knowledge {
    Extragalactic,
    /// no parallax: the prior with this scale length, kpc
    PriorOnly(f64),
    Parallax(distance::Posterior),
}
impl Knowledge {
    #[inline]
    pub fn quantile(&self, q: f64) -> f64 {
        match self {
            Self::Extragalactic => FAR_KPC,
            Self::PriorOnly(l) => distance::prior_quantile(q, *l),
            Self::Parallax(p) => p.quantile(q),
        }
    }
}

/// Fraction-of-sky moments per 0.25 mag of G, for |b| < 10 deg and the rest.
#[derive(Clone)]
pub struct Counts {
    pub n: Vec<[f64; 2]>,
    pub f: Vec<[f64; 2]>,
    pub f2: Vec<[f64; 2]>,
}
pub const COUNT_BINS: usize = 96;
impl Default for Counts {
    fn default() -> Self {
        Self { n: vec![[0.0; 2]; COUNT_BINS], f: vec![[0.0; 2]; COUNT_BINS], f2: vec![[0.0; 2]; COUNT_BINS] }
    }
}
impl Counts {
    #[inline]
    pub fn add(&mut self, g: f64, flux: f64, high_lat: bool) {
        let i = ((g * 4.0) as usize).min(COUNT_BINS - 1);
        let h = high_lat as usize;
        self.n[i][h] += 1.0;
        self.f[i][h] += flux;
        self.f2[i][h] += flux * flux;
    }
    pub fn merge(&mut self, o: &Self) {
        for i in 0..COUNT_BINS {
            for h in 0..2 {
                self.n[i][h] += o.n[i][h];
                self.f[i][h] += o.f[i][h];
                self.f2[i][h] += o.f2[i][h];
            }
        }
    }
}
