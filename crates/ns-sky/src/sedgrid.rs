//! The SED family: one shape per cell of a (BP-RP, offset-from-locus) grid.
//!
//! Colours are VEGAMAG catalogue colours. The locus is the running median of
//! BP-G against BP-RP of Gaia's own bright stars (a measurement, not a fit
//! from the literature). Each grid shape reproduces its cell's G, BP and RP exactly
//! (`solve_shape`), so a star's photometric residual is the grid quantisation only.

use crate::photometry::*;
use crate::sed::*;
use rayon::prelude::*;

pub const NC: usize = 1200;
pub const ND: usize = 33;
pub const C_MIN: f64 = -0.7;
pub const C_MAX: f64 = 5.9;
/// Offsets reach +-D_MAX mag, spaced by a sinh law: 3 mmag at the locus.
pub const D_MAX: f64 = 0.35;
const SINH: f64 = 4.0;
/// Row 0 of a catalogue's shape table is the Sun.
pub const FIRST_GRID_SED: usize = 1;

pub fn colour_of(ic: usize) -> f64 {
    C_MIN + (C_MAX - C_MIN) * ic as f64 / (NC - 1) as f64
}
pub fn offset_of(id: usize) -> f64 {
    let t = 2.0 * id as f64 / (ND - 1) as f64 - 1.0;
    D_MAX * (SINH * t).sinh() / SINH.sinh()
}

/// Running median of BP-G in BP-RP.
#[derive(Clone, Debug)]
pub struct Locus {
    pub c: Vec<f64>,
    pub bp_g: Vec<f64>,
}

impl Locus {
    /// From (BP-RP, BP-G) pairs: medians in 0.1 mag bins holding >= 15 stars.
    pub fn measure(pairs: &[(f64, f64)]) -> Self {
        let (mut c, mut bp_g) = (vec![], vec![]);
        for k in 0..80 {
            let (a, b) = (-0.7 + 0.1 * k as f64, -0.6 + 0.1 * k as f64);
            let mut v: Vec<(f64, f64)> = pairs.iter().copied().filter(|p| p.0 >= a && p.0 < b).collect();
            if v.len() >= 15 {
                let mid = v.len() / 2;
                bp_g.push(v.select_nth_unstable_by(mid, |x, y| x.1.total_cmp(&y.1)).1.1);
                c.push(v.select_nth_unstable_by(mid, |x, y| x.0.total_cmp(&y.0)).1.0);
            }
        }
        assert!(c.len() >= 10, "locus has only {} bins", c.len());
        Self { c, bp_g }
    }
    /// Linear, continued with the end slopes (the grid is wider than the data; how
    /// far the end slopes were used is reported by the builder).
    pub fn at(&self, c: f64) -> f64 {
        let n = self.c.len();
        let i = self.c.partition_point(|v| *v <= c).clamp(1, n - 1) - 1;
        self.bp_g[i] + (self.bp_g[i + 1] - self.bp_g[i]) * (c - self.c[i]) / (self.c[i + 1] - self.c[i])
    }
    pub fn save(&self, p: &std::path::Path) -> std::io::Result<()> {
        let s: String = self.c.iter().zip(&self.bp_g).map(|(a, b)| format!("{a},{b}\n")).collect();
        std::fs::write(p, format!("bp_rp,bp_g_median\n{s}"))
    }
    pub fn load(p: &std::path::Path) -> Result<Self, String> {
        let t = std::fs::read_to_string(p).map_err(|e| format!("{}: {e}", p.display()))?;
        let mut l = Self { c: vec![], bp_g: vec![] };
        for r in t.lines().skip(1) {
            let (a, b) = r.split_once(',').ok_or(format!("bad row {r}"))?;
            l.c.push(a.parse().map_err(|e| format!("{r}: {e}"))?);
            l.bp_g.push(b.parse().map_err(|e| format!("{r}: {e}"))?);
        }
        Ok(l)
    }
}

/// ln 5: no single star of these colours differs more from its peers.
pub const MAX_BEND: f64 = 1.61;
/// BP-RP beyond which the library is sparse.
const COOL: f64 = 2.5;

pub struct SedGrid {
    pub locus: Locus,
    /// NC * ND rows of N_NU; colour index runs slowest
    pub shapes: Vec<f32>,
    /// offset index used for each cell: itself if solvable, else the one nearest the locus
    alias: Vec<u16>,
    pub unsolved: usize,
}

/// How a source got its colour.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Fit {
    /// inside the grid: G, BP, RP reproduced to the quantisation step
    Exact,
    /// colours no single star has (blends, contamination): on-locus spectrum of that BP-RP
    Clipped,
}

impl SedGrid {
    /// Bends are limited to `MAX_BEND` where HST measured many stars; to ln F = 5
    /// for cooler (`COOL`) or hotter ones, whose blue (red) end is a faint tail.
    /// `base(BP-RP, BP-G)` supplies the spectrum that is bent to the cell's colours.
    pub fn build(w: &BandWeights, pb: &Passbands, locus: Locus, measured: (f64, f64), base: impl Fn(f64, f64) -> Vec<f64> + Sync) -> Self {
        // VEGAMAG colour -> ratio of <F_nu>
        let k = |b: Band| pb.catalogue_f_nu(b, 10f64.powf(0.4 * pb.zp_vega[b as usize]));
        let (kg, kb, kr) = (k(Band::G), k(Band::Bp), k(Band::Rp));
        let mut shapes = vec![0f32; NC * ND * N_NU];
        let mut alias = vec![u16::MAX; NC * ND];
        shapes.par_chunks_mut(ND * N_NU).zip(alias.par_chunks_mut(ND)).enumerate().for_each(|(ic, (row, al))| {
            let c = colour_of(ic);
            let bend = if (measured.0..=measured.1).contains(&c) && c < COOL { MAX_BEND } else { 5.0 };
            let mut ok = [false; ND];
            for id in 0..ND {
                let bp_g = locus.at(c) + offset_of(id);
                let b0 = base(c, bp_g);
                let bp = kb / kg * 10f64.powf(-0.4 * bp_g);
                let rp = kr / kg * 10f64.powf(-0.4 * (bp_g - c));
                if let Some((s, _)) = solve_shape(w, &b0, bp, rp, bend) {
                    ok[id] = true;
                    row[id * N_NU..(id + 1) * N_NU].iter_mut().zip(&s).for_each(|(o, v)| *o = *v as f32);
                }
            }
            // no single star has these three fluxes (blend in the BP/RP windows):
            // keep G and BP-RP, take the spectrum closest to the locus
            if let Some(j) = (0..ND).filter(|j| ok[*j]).min_by_key(|j| j.abs_diff(ND / 2)) {
                (0..ND).for_each(|id| al[id] = if ok[id] { id } else { j } as u16);
            }
        });
        let unsolved = alias.iter().enumerate().filter(|(i, a)| **a as usize != i % ND).count();
        assert!(alias.iter().all(|a| *a != u16::MAX), "a colour of the grid has no solvable offset");
        Self { locus, shapes, alias, unsolved }
    }

    pub fn save(&self, dir: &std::path::Path) -> std::io::Result<()> {
        std::fs::create_dir_all(dir)?;
        self.locus.save(&dir.join("locus.csv"))?;
        std::fs::write(dir.join("shapes.bin"), bytemuck::cast_slice(&self.shapes))?;
        std::fs::write(dir.join("alias.bin"), bytemuck::cast_slice(&self.alias))
    }
    pub fn load(dir: &std::path::Path) -> Result<Self, String> {
        let rd = |n: &str| std::fs::read(dir.join(n)).map_err(|e| format!("{}/{n}: {e}", dir.display()));
        let shapes: Vec<f32> = bytemuck::pod_collect_to_vec(&rd("shapes.bin")?);
        let alias: Vec<u16> = bytemuck::pod_collect_to_vec(&rd("alias.bin")?);
        if shapes.len() != NC * ND * N_NU || alias.len() != NC * ND {
            return Err(format!("SED grid in {} has the wrong size", dir.display()));
        }
        let unsolved = alias.iter().enumerate().filter(|(i, a)| **a as usize != i % ND).count();
        Ok(Self { locus: Locus::load(&dir.join("locus.csv"))?, shapes, alias, unsolved })
    }

    /// Grid cell for a VEGAMAG colour pair.
    #[inline]
    pub fn assign(&self, bp_rp: f64, bp_g: f64) -> (u16, Fit) {
        assert!(bp_rp.is_finite() && bp_g.is_finite(), "colours {bp_rp} {bp_g}");
        let tc = (bp_rp - C_MIN) / (C_MAX - C_MIN) * (NC - 1) as f64;
        let d = bp_g - self.locus.at(bp_rp);
        let td = ((d / D_MAX * SINH.sinh()).asinh() / SINH + 1.0) * 0.5 * (ND - 1) as f64;
        let inside = (-0.5..NC as f64 - 0.5).contains(&tc) && (-0.5..ND as f64 - 0.5).contains(&td);
        let ic = tc.round().clamp(0.0, (NC - 1) as f64) as usize;
        let id = td.round().clamp(0.0, (ND - 1) as f64) as usize;
        let a = self.alias[ic * ND + id] as usize;
        ((FIRST_GRID_SED + ic * ND + a) as u16, if inside && a == id { Fit::Exact } else { Fit::Clipped })
    }
}

/// Planck spectrum whose BP-RP equals `c`, the hottest available one for bluer
/// colours: fills unmeasured ends of the library, and is the control in its test.
pub fn planck_base(w: &BandWeights, pb: &Passbands, c: f64) -> Vec<f64> {
    let colour = |t: f64| {
        let f = planck_shape(t);
        let m = |b: Band| -2.5 * pb.electron_flux(b, w.mean(b, &f)).log10() + pb.zp_vega[b as usize];
        m(Band::Bp) - m(Band::Rp)
    };
    let (mut lo, mut hi) = (1000f64, 300_000f64);
    if colour(hi) >= c {
        return planck_shape(hi);
    }
    for _ in 0..50 {
        let m = (lo * hi).sqrt();
        if colour(m) > c { lo = m } else { hi = m }
    }
    planck_shape((lo * hi).sqrt())
}
