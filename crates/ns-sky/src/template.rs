//! Base spectra for the SED grid, measured by HST.
//!
//! The library is every CALSPEC and STIS NGSL spectrum that covers the Gaia
//! passbands. The base spectrum at a colour is a local log-linear regression
//! of the library in BP-RP and BP-G, node by node; `solve_shape` then bends it to the
//! exact G, BP, RP of a grid cell.

use crate::{photometry::*, sed::*, sedgrid::planck_base};
use rayon::prelude::*;
use std::path::Path;

/// Spectra entering each local regression, the relative scales of BP-RP and
/// BP-G in the distance between stars, and how far from the library's own BP-G
/// the regression may be evaluated (mag). Chosen by leave-one-out error.
const NEIGHBOURS: usize = 30;
const SCALE: [f64; 2] = [0.06, 0.02];
const OFFSET: f64 = 0.05;

pub struct Spectrum {
    pub name: String,
    /// synthetic VEGAMAG BP-RP and BP-G
    pub c: f64,
    pub bp_g: f64,
    /// F_nu / <F_nu>_G on the grid; nodes with `seen` = false are filled in
    pub f: Vec<f64>,
    pub seen: Vec<bool>,
}

pub struct Library {
    /// ascending in colour
    pub spectra: Vec<Spectrum>,
    /// samples left out because noise made the measured flux <= 0 (UV of cool stars)
    pub dropped: usize,
    /// files without coverage of 335..1000 nm
    pub partial: usize,
}

impl Library {
    pub fn load(calib: &Path, w: &BandWeights, pb: &Passbands) -> Result<Self, String> {
        let mut files = vec![];
        for d in ["calspec", "ngsl"] {
            let dir = calib.join(d);
            for e in std::fs::read_dir(&dir).map_err(|e| format!("{}: {e}", dir.display()))? {
                let p = e.map_err(|e| e.to_string())?.path();
                if p.extension().is_some_and(|x| x == "fits") && !p.to_string_lossy().contains("sun_reference") {
                    files.push(p);
                }
            }
        }
        files.sort();
        let rows: Vec<Option<(Spectrum, usize)>> = files.par_iter().map(|p| {
            let (x, y) = read_calspec(p)?;
            Ok::<_, String>(resample(&x, &y).map(|(f, seen, bad)| (finish(p.file_stem().unwrap().to_string_lossy().into(), f, seen, w, pb), bad)))
        }).collect::<Result<_, _>>()?;
        let partial = rows.iter().filter(|r| r.is_none()).count();
        let mut spectra = vec![];
        let mut dropped = 0;
        for (s, bad) in rows.into_iter().flatten() {
            dropped += bad;
            spectra.push(s);
        }
        spectra.sort_by(|a, b| a.c.total_cmp(&b.c));
        Ok(Self { spectra, dropped, partial })
    }

    /// BP-G of the library at BP-RP = `c`: line through the 12 nearest spectra.
    fn offset_at(&self, c: f64) -> f64 {
        let mut v: Vec<(f64, f64)> = self.spectra.iter().map(|s| (s.c - c, s.bp_g)).collect();
        v.sort_by(|a, b| a.0.abs().total_cmp(&b.0.abs()));
        v.truncate(12);
        let n = v.len() as f64;
        let (mx, my) = (v.iter().map(|p| p.0).sum::<f64>() / n, v.iter().map(|p| p.1).sum::<f64>() / n);
        let (sxx, sxy) = v.iter().fold((0.0, 0.0), |a, p| (a.0 + (p.0 - mx).powi(2), a.1 + (p.0 - mx) * (p.1 - my)));
        my - mx * sxy / sxx
    }

    /// Base spectrum at BP-RP = `c`, BP-G = `bp_g`, optionally without spectrum
    /// `skip`: local regression of ln F_nu on both colours over the nearest
    /// `NEIGHBOURS` spectra. The two colours are first moved to within
    /// `OFFSET` of the library, so nothing is extrapolated; `solve_shape`
    /// bends the result to the colours asked for.
    pub fn base(&self, c: f64, bp_g: f64, skip: Option<usize>) -> Vec<f64> {
        let c = c.clamp(self.spectra[0].c, self.spectra.last().unwrap().c);
        let d = { let m = self.offset_at(c); bp_g.clamp(m - OFFSET, m + OFFSET) };
        let mut near: Vec<(f64, usize)> = self.spectra.iter().enumerate().filter(|(i, _)| Some(*i) != skip)
            .map(|(i, s)| (((s.c - c) / SCALE[0]).hypot((s.bp_g - d) / SCALE[1]), i)).collect();
        near.sort_by(|a, b| a.0.total_cmp(&b.0));
        (0..N_NU).map(|k| {
            let own: Vec<(f64, &Spectrum)> = near.iter().filter(|(_, i)| self.spectra[*i].seen[k]).take(NEIGHBOURS + 1).map(|(u, i)| (*u, &self.spectra[*i])).collect();
            assert!(own.len() > NEIGHBOURS, "only {} library spectra at {:.0} nm", own.len(), lambda_node(k));
            let h = own[NEIGHBOURS].0;
            let (mut a, mut y) = ([[0.0f64; 3]; 3], [0.0f64; 3]);
            for (u, s) in &own[..NEIGHBOURS] {
                let q = (1.0 - (u / h).powi(3)).powi(3);
                let x = [1.0, (s.c - c) / SCALE[0] / h, (s.bp_g - d) / SCALE[1] / h];
                let l = s.f[k].ln();
                for i in 0..3 {
                    y[i] += q * x[i] * l;
                    for j in 0..3 { a[i][j] += q * x[i] * x[j]; }
                }
            }
            // weak ridge on the slopes: a one-sided neighbourhood falls back to its mean
            let r = 1e-3 * a[0][0];
            a[1][1] += r;
            a[2][2] += r;
            solve3(a, y)[0].exp()
        }).collect()
    }
}

fn solve3(a: [[f64; 3]; 3], y: [f64; 3]) -> [f64; 3] {
    let det = |m: [[f64; 3]; 3]| m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    let d = det(a);
    assert!(d > 0.0, "singular regression {a:?}");
    std::array::from_fn(|k| {
        let mut m = a;
        (0..3).for_each(|i| m[i][k] = y[i]);
        det(m) / d
    })
}

/// (F_nu, seen, non-positive samples) or None without coverage of the passbands.
fn resample(x: &[f64], y: &[f64]) -> Option<(Vec<f64>, Vec<bool>, usize)> {
    if x[0] > 335.0 || *x.last().unwrap() < 1000.0 {
        return None;
    }
    let mut f = from_f_lambda_partial(x, y);
    let mut bad = 0;
    let seen: Vec<bool> = f.iter_mut().map(|v| {
        bad += (*v <= 0.0) as usize;
        *v > 0.0 // false for NaN: not covered
    }).collect();
    Some((f, seen, bad))
}

fn finish(name: String, mut f: Vec<f64>, seen: Vec<bool>, w: &BandWeights, pb: &Passbands) -> Spectrum {
    let colours = |f: &[f64]| {
        let m = |b: Band| -2.5 * pb.electron_flux(b, w.mean(b, f)).log10() + pb.zp_vega[b as usize];
        (m(Band::Bp) - m(Band::Rp), m(Band::Bp) - m(Band::G))
    };
    // Unseen nodes follow the Planck spectrum of the star's colour, scaled to the
    // nearest seen nodes. Two rounds, because the colour needs the last 5 % of RP.
    let fill = |f: &mut Vec<f64>, p: &[f64]| {
        let ends = |it: &mut dyn Iterator<Item = usize>| { let v: Vec<f64> = it.filter(|k| seen[*k]).take(5).map(|k| f[k] / p[k]).collect(); v.iter().sum::<f64>() / v.len() as f64 };
        let (red, blue) = (ends(&mut (0..N_NU)), ends(&mut (0..N_NU).rev()));
        let mid = N_NU / 2;
        for k in 0..N_NU {
            if !seen[k] { f[k] = p[k] * if k < mid { red } else { blue }; }
        }
    };
    fill(&mut f, &planck_shape(6000.0));
    let c = colours(&f).0;
    fill(&mut f, &planck_base(w, pb, c));
    let (c, bp_g) = colours(&f);
    let g = w.mean(Band::G, &f);
    f.iter_mut().for_each(|v| *v /= g);
    Spectrum { name, c, bp_g, f, seen }
}
