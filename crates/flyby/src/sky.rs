//! `ns-sky` behind the renderer's `PointCatalogue` and `DiffuseSky`.

use ns_render::math::*;
use ns_render::spectra::Interp;
use ns_render::{DiffuseSky, PointCatalogue, Provenance, SpectralLibrary};
use ns_sky::catalogue::Sky;
use ns_sky::healpix;
use rayon::prelude::*;
use std::path::Path;

/// `truth/` entries behind the catalogue, as `ns-sky` names them.
pub const TRUTH: [&str; 12] = [
    "obs.gaia-dr3-astrometric-parameters",
    "obs.gaia-reference-epoch-j2016",
    "obs.gaia-reference-frame-crf3",
    "obs.gaia-standard-model-of-stellar-motion",
    "obs.gaia-synthetic-mean-fluxes",
    "obs.gaia-band-flux-integral",
    "obs.gaia-ab-definition",
    "obs.bl-proper-motion-components",
    "obs.hipparcos-five-parameter-set",
    "obs.hipparcos-reference-epoch-j1991-25",
    "obs.rxj1856-distance",
    "obs.rxj1856-proper-motion-total",
];

/// Sources in Gaia DR3, `obs.gaia-dr3-astrometric-parameters`.
pub const GAIA_SOURCES: u64 = 1_811_709_771;

/// How much of the sky a catalogue holds.
#[derive(Clone, Debug, serde::Serialize)]
pub struct Coverage {
    pub catalogue: String,
    /// Sources that went into the catalogue, as stars or as diffuse light.
    pub sources: u64,
    pub sources_in_gaia_dr3: u64,
    /// Files of the Gaia archive read, if the catalogue says.
    pub files: Option<u64>,
    pub stars: usize,
    /// Fraction of the sphere with any diffuse light; None without a map.
    pub sky_with_diffuse_light: Option<f64>,
    /// Where and when the catalogue is seen from, in its own words.
    pub vantage: String,
}

impl Coverage {
    /// What a viewer must know: how much of the sky is missing.
    pub fn statement(&self) -> String {
        let share = self.sources as f64 / self.sources_in_gaia_dr3 as f64;
        let lit = self.sky_with_diffuse_light;
        // A complete catalogue lights nearly every pixel of its map.
        let partial = share < 0.99 || lit.is_none_or(|l| l < 0.99);
        let files = self.files.map_or(String::new(), |f| format!(", read from {f} files of the archive"));
        let map = lit.map_or("There is no diffuse light: fainter stars are missing altogether".to_string(), |l| format!("Diffuse light covers {:.2} % of the sphere", 100.0 * l));
        format!(
            "{}: catalogue \"{}\" holds {} of the {} sources of Gaia DR3 ({:.2} %){files}. {map}.{}",
            if partial { "PARTIAL SKY" } else { "Sky" }, self.catalogue, self.sources, self.sources_in_gaia_dr3, 100.0 * share,
            if partial { " Where the frame is black, data are missing; the sky there is not dark." } else { "" }
        )
    }
}

pub struct SkyModel {
    pub coverage: Coverage,
    pub points: PointCatalogue,
    pub diffuse: Option<CubeSky>,
    /// Unit vector from the star to the Sun, ICRS.
    pub sun_dir: V3,
    pub provenance: Provenance,
}

pub fn load(dir: &Path) -> Result<SkyModel, String> {
    let sky = Sky::open(dir)?;
    let get = |k: &str| sky.meta().get(k).cloned();
    let need = |k: &str| get(k).filter(|v| !v.is_empty()).ok_or(format!("{}/meta.txt lacks {k}", dir.display()));
    let count = |k: &str| get(k).map(|v| v.trim().parse::<u64>().map_err(|e| format!("{}/meta.txt: {k} = {v}: {e}", dir.display()))).transpose();
    let name = need("name")?;
    let lit = sky.diffuse_level().map(|l| {
        let n = healpix::npix(l);
        (0..n).into_par_iter().filter(|p| sky.diffuse_coeffs(*p).iter().any(|v| *v != 0.0)).count() as f64 / n as f64
    });
    let coverage = Coverage {
        // A catalogue without a total holds its stars and nothing else.
        sources: count("sources_total")?.unwrap_or(sky.len() as u64),
        catalogue: name.clone(), sources_in_gaia_dr3: GAIA_SOURCES, files: count("files")?, stars: sky.len() as usize, sky_with_diffuse_light: lit, vantage: need("vantage")?,
    };
    if coverage.sources < sky.len() as u64 {
        return Err(format!("{}: {} stars, but {} sources in all", dir.display(), sky.len(), coverage.sources));
    }
    let mut files: Vec<_> = std::fs::read_dir(dir).map_err(|e| format!("{}: {e}", dir.display()))?.map(|e| e.unwrap().path()).filter(|p| p.is_file()).collect();
    files.sort();
    let data = files.par_iter().map(|p| Ok((p.display().to_string(), crate::hash::file(p)?))).collect::<Result<Vec<_>, String>>()?;
    let label = format!("ns-sky catalogue {name:?}: {} stars{}", sky.len(), if sky.has_diffuse() { " and diffuse light" } else { ", no diffuse light" });
    let provenance = Provenance { data, ..Provenance::new(&label, &TRUTH) };
    let cells: Vec<Vec<(V3, f32, u16)>> = sky
        .par_cells()
        .map(|c| {
            let mut v = vec![];
            sky.for_each_in_cell(c, 0.0, |s| v.push((unit(s.dir), s.flux_g as f32, s.sed as u16)));
            v
        })
        .collect();
    let rows: Vec<_> = cells.concat();
    let (dirs, amp, sed) = (rows.iter().map(|r| r.0).collect::<Vec<_>>(), rows.iter().map(|r| r.1).collect::<Vec<_>>(), rows.iter().map(|r| r.2).collect::<Vec<_>>());
    let (lo, hi) = sky.nu_range();
    let n_nu = sky.nu_grid().len();
    let shapes = (0..sky.n_sed() as u32).flat_map(|s| sky.shape(s).iter().copied()).collect();
    let lib = SpectralLibrary::new(lo, hi, n_nu, shapes, Interp::Linear);
    let points = PointCatalogue::build(&dirs, &amp, &sed, lib, provenance.clone());
    let diffuse = sky.has_diffuse().then(|| CubeSky::new(&sky, 1024, provenance.clone())).transpose()?;
    let sun = sky.meta().get("sun_dir").ok_or("meta.txt lacks sun_dir")?;
    let v: Vec<f64> = sun.split_whitespace().map(|x| x.parse().map_err(|e| format!("sun_dir: {e}"))).collect::<Result<_, _>>()?;
    Ok(SkyModel { coverage, points, diffuse, sun_dir: unit([v[0], v[1], v[2]]), provenance })
}

/// Diffuse light resampled on the faces of a cube, with halved copies down to
/// 16 texels, so that a wide ray footprint reads an average and not a sample.
pub struct CubeSky {
    lib: SpectralLibrary,
    k: usize,
    levels: Vec<Level>,
    source: Provenance,
    /// Largest change of a coefficient's whole-sky integral, relative to all.
    pub resampling_error: f64,
}

struct Level {
    n: usize,
    /// [face][row][col][k], one texel of border on every side.
    v: Vec<f32>,
}

/// Face and face coordinates in [-1, 1] of a direction.
#[inline(always)]
fn to_face(d: V3) -> (usize, f64, f64) {
    let a = [d[0].abs(), d[1].abs(), d[2].abs()];
    let m = if a[0] >= a[1] && a[0] >= a[2] { 0 } else if a[1] >= a[2] { 1 } else { 2 };
    let i = 1.0 / a[m];
    (2 * m + (d[m] < 0.0) as usize, d[(m + 1) % 3] * i, d[(m + 2) % 3] * i)
}
fn from_face(face: usize, u: f64, v: f64) -> V3 {
    let m = face / 2;
    let mut d = [0.0; 3];
    d[m] = if face % 2 == 0 { 1.0 } else { -1.0 };
    d[(m + 1) % 3] = u;
    d[(m + 2) % 3] = v;
    unit(d)
}

impl Level {
    #[inline(always)]
    fn at(&self, k: usize, face: usize, row: usize, col: usize) -> &[f32] {
        let s = self.n + 2;
        &self.v[((face * s + row) * s + col) * k..][..k]
    }
    /// Bilinear value towards `d`, times `w`, added to `out`.
    #[inline(always)]
    fn add(&self, k: usize, d: V3, w: f64, out: &mut [f32]) {
        let (f, u, v) = to_face(d);
        let g = |t: f64| {
            let x = (t + 1.0) * 0.5 * self.n as f64 + 0.5;
            let i = (x as usize).min(self.n);
            (i, x - i as f64)
        };
        let ((c, x), (r, y)) = (g(u), g(v));
        let (a, b, p, q) = (self.at(k, f, r, c), self.at(k, f, r, c + 1), self.at(k, f, r + 1, c), self.at(k, f, r + 1, c + 1));
        let w = [(1.0 - x) * (1.0 - y) * w, x * (1.0 - y) * w, (1.0 - x) * y * w, x * y * w].map(|v| v as f32);
        for i in 0..k {
            out[i] += a[i] * w[0] + b[i] * w[1] + p[i] * w[2] + q[i] * w[3];
        }
    }
    /// Fill the border from the neighbouring faces' nearest texels.
    fn borders(&mut self, k: usize) {
        let (n, s) = (self.n, self.n + 2);
        for f in 0..6 {
            for e in 0..4 * (n + 1) {
                let (side, i) = (e / (n + 1), e % (n + 1));
                let (r, c) = [(0, i), (i, n + 1), (n + 1, n + 1 - i), (n + 1 - i, 0)][side];
                let t = |i: usize| (2.0 * i as f64 - 1.0) / n as f64 - 1.0;
                let (g, u, v) = to_face(from_face(f, t(c), t(r)));
                let q = |t: f64| (((t + 1.0) * 0.5 * n as f64) as usize).min(n - 1) + 1;
                let src = ((g * s + q(v)) * s + q(u)) * k;
                self.v.copy_within(src..src + k, ((f * s + r) * s + c) * k);
            }
        }
    }
}

impl CubeSky {
    pub fn new(sky: &Sky, n: usize, source: Provenance) -> Result<Self, String> {
        assert!(n.is_power_of_two() && n >= 16, "cube size {n}");
        let lvl = sky.diffuse_level().ok_or("no diffuse map")?;
        let (k, basis) = sky.diffuse_basis();
        let (lo, hi) = sky.nu_range();
        let lib = SpectralLibrary::signed(lo, hi, basis.len() / k, basis.to_vec(), Interp::Linear);
        let s = n + 2;
        const SUB: usize = 6;
        let mut v = vec![0f32; 6 * s * s * k];
        v.par_chunks_mut(s * k).enumerate().for_each(|(j, row)| {
            let (f, r) = (j / s, j % s);
            if r == 0 || r == n + 1 {
                return;
            }
            for c in 1..=n {
                let o = &mut row[c * k..][..k];
                // Neighbouring samples mostly share a pixel: read each run once.
                let (mut last, mut run) = (u64::MAX, 0u32);
                let mut flush = |p: u64, run: u32| {
                    if run > 0 {
                        let w = run as f32 / (SUB * SUB) as f32;
                        o.iter_mut().zip(sky.diffuse_coeffs(p as usize)).for_each(|(o, v)| *o += v * w);
                    }
                };
                for a in 0..SUB * SUB {
                    let t = |i: usize, a: usize| 2.0 * ((i - 1) as f64 + (a as f64 + 0.5) / SUB as f64) / n as f64 - 1.0;
                    // To and fro, so that a run goes on from row to row.
                    let x = if a / SUB % 2 == 0 { a % SUB } else { SUB - 1 - a % SUB };
                    let p = healpix::vec2pix(lvl, from_face(f, t(c, x), t(r, a / SUB)));
                    if p != last {
                        flush(last, run);
                        (last, run) = (p, 0);
                    }
                    run += 1;
                }
                flush(last, run);
            }
        });
        let mut levels = vec![Level { n, v }];
        levels[0].borders(k);
        while levels.last().unwrap().n > 16 {
            let a = levels.last().unwrap();
            let (n, s) = (a.n / 2, a.n / 2 + 2);
            let mut v = vec![0f32; 6 * s * s * k];
            v.par_chunks_mut(s * k).enumerate().for_each(|(j, row)| {
                let (f, r) = (j / s, j % s);
                if r == 0 || r == n + 1 {
                    return;
                }
                for c in 1..=n {
                    for (y, x) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
                        for (o, v) in row[c * k..][..k].iter_mut().zip(a.at(k, f, 2 * r - 1 + y, 2 * c - 1 + x)) {
                            *o += 0.25 * v;
                        }
                    }
                }
            });
            let mut l = Level { n, v };
            l.borders(k);
            levels.push(l);
        }
        let mut c = CubeSky { lib, k, levels, source, resampling_error: 0.0 };
        // Whole-sky integral of every coefficient, map against cube: the
        // largest difference relative to the sum over the coefficients.
        let sum = |v: Vec<f64>, o: &[f32], w: f64| v.iter().zip(o).map(|(a, b)| a + *b as f64 * w).collect::<Vec<f64>>();
        let join = |a: Vec<f64>, b: Vec<f64>| a.iter().zip(&b).map(|(a, b)| a + b).collect::<Vec<f64>>();
        let zero = || vec![0f64; k];
        let map = (0..healpix::npix(lvl)).into_par_iter().fold(zero, |v, p| sum(v, sky.diffuse_coeffs(p), healpix::pixel_area(lvl))).reduce(zero, join);
        let l = &c.levels[0];
        let cube = (0..6 * n * n)
            .into_par_iter()
            .fold(zero, |v, i| {
                let (f, r, q) = (i / (n * n), i / n % n, i % n);
                let t = |i: usize| (2 * i + 1) as f64 / n as f64 - 1.0;
                let w = 4.0 / (n * n) as f64 / (1.0 + t(q).powi(2) + t(r).powi(2)).powf(1.5);
                sum(v, l.at(k, f, r + 1, q + 1), w)
            })
            .reduce(zero, join);
        let size: f64 = map.iter().map(|v| v.abs()).sum();
        c.resampling_error = if size == 0.0 { 0.0 } else { map.iter().zip(&cube).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max) / size };
        if !(c.resampling_error < 3e-3) {
            return Err(format!("diffuse resampling changes the sky integral by {:e}", c.resampling_error));
        }
        Ok(c)
    }
}

impl CubeSky {
    /// The coefficients are those of a signed basis; their sums must be
    /// radiances. Largest dip below zero over the texels, relative to the
    /// texel's peak, at the grid frequencies in [lo, hi] and their neighbours.
    pub fn deepest_dip(&self, (lo, hi): (f64, f64)) -> f64 {
        let (n_nu, b) = (self.lib.n_nu, &self.lib.spectra);
        let at = |nu: f64| (nu.ln() - self.lib.ln_nu0) / self.lib.dln_nu;
        let (j0, j1) = (at(lo).floor(), at(hi).ceil());
        assert!(j0 >= 0.0 && j1 <= (n_nu - 1) as f64, "[{lo:e}, {hi:e}] Hz leaves the diffuse map's grid");
        self.levels[0]
            .v
            .par_chunks(self.k)
            .map(|c| {
                if c.iter().all(|v| *v == 0.0) {
                    return 0.0;
                }
                let (mut lo, mut hi) = (f64::MAX, 0f64);
                for j in j0 as usize..=j1 as usize {
                    let i: f64 = c.iter().enumerate().map(|(m, a)| *a as f64 * b[m * n_nu + j] as f64).sum();
                    (lo, hi) = (lo.min(i), hi.max(i));
                }
                if hi > 0.0 { (-lo / hi).max(0.0) } else { f64::INFINITY }
            })
            .reduce(|| 0.0, f64::max)
    }
}

impl DiffuseSky for CubeSky {
    fn source(&self) -> Provenance {
        self.source.clone()
    }
    fn components(&self) -> &SpectralLibrary {
        &self.lib
    }
    fn weights(&self, d: V3, width_rad: f64, out: &mut [f32]) {
        out.fill(0.0);
        // A texel at a face centre is 2/n rad across.
        let u = (width_rad * 0.5 * self.levels[0].n as f64).log2().clamp(0.0, (self.levels.len() - 1) as f64);
        let (i, f) = (u as usize, u.fract());
        self.levels[i].add(self.k, d, 1.0 - f, out);
        if f > 0.0 {
            self.levels[i + 1].add(self.k, d, f, out);
        }
    }
}
