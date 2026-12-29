//! The memory-mapped projected catalogue.
//!
//! `stars.bin` holds 16-byte records grouped by HEALPix nested cell (level
//! `LEVEL`), brightest first inside a cell. `cells.bin` holds npix+1 u64
//! offsets. `sed.bin` holds the spectral shapes (f32, N_NU per row).
//! `diffuse.bin` (optional) holds per pixel the coefficients of the diffuse
//! intensity on a small basis of spectra stored in `basis.bin`.
//! `meta.txt` is `key = value`; sizes are checked against it on open.

use crate::healpix::*;
use crate::sed::{N_NU, locate, nu_grid};
use crate::vec3::*;
use bytemuck::{Pod, Zeroable};
use memmap2::Mmap;
use std::collections::BTreeMap;
use std::path::Path;

pub const VERSION: &str = "ns-sky-2";
/// Cells of 0.46 deg: a tangent-plane step of 1 uas and about 1 uas/2 rounding.
pub const LEVEL: u32 = 7;

#[derive(Clone, Copy, Debug, Pod, Zeroable, PartialEq)]
#[repr(C)]
pub struct Record {
    /// Tangent-plane offsets from the cell centre, 2^32 steps across +-extent.
    pub x: u32,
    pub y: u32,
    /// <F_nu>_G, erg s^-1 cm^-2 Hz^-1
    pub flux: f32,
    pub sed: u16,
    /// 13 bits of ln(distance), 3 bits of route
    pub dr: u16,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
#[repr(u8)]
pub enum Route {
    /// Individual spectrum reconstructed from Gaia XP coefficients
    XpOwn = 0,
    /// SED family solved for the source's own G, BP, RP
    Bands = 1,
    /// Colour from Hipparcos V-I, magnitude from Hp
    HipBV = 2,
    /// Only G is known (or BP/RP unusable): prior colour
    GOnly = 3,
    /// CALSPEC solar spectrum
    SunMeasured = 4,
}
impl Route {
    fn from_bits(b: u16) -> Self {
        match b {
            0 => Self::XpOwn,
            1 => Self::Bands,
            2 => Self::HipBV,
            3 => Self::GOnly,
            4 => Self::SunMeasured,
            _ => panic!("route bits {b}"),
        }
    }
}

const LN_D0: f64 = -4.605_170_185_988_091; // ln 0.01 pc
const LN_D_STEP: f64 = 23.025_850_929_940_457 / 8191.0; // ten decades

/// Half-width of the tangent-plane square of a cell; every point of any cell fits.
pub fn cell_extent(level: u32) -> f64 {
    // Largest centre-to-corner angle over the sphere, found by scanning corners.
    let mut c: f64 = 1.0;
    for p in 0..npix(level) as u64 {
        let u = pix2vec(level, p);
        for (x, y) in [(0.0, 0.0), (0.0, 1.0), (1.0, 0.0), (1.0, 1.0)] {
            c = c.min(dot(u, pix2vec_at(level, p, x, y)));
        }
    }
    c.acos().tan() * 1.000_001
}

/// Orthonormal frame of a cell: centre and two tangent vectors.
#[inline]
fn frame(level: u32, cell: u64) -> (V3, V3, V3) {
    let c = pix2vec(level, cell);
    let h = c[0].hypot(c[1]); // never 0: no cell is centred on a pole
    let e1 = [-c[1] / h, c[0] / h, 0.0];
    (c, e1, cross(c, e1))
}

#[derive(Clone, Copy, Debug)]
pub struct Star {
    pub dir: V3,
    pub flux_g: f64,
    pub sed: u32,
    pub distance_pc: f64,
    pub route: Route,
}

/// One source on its way into a catalogue.
#[derive(Clone, Copy, Debug)]
pub struct Entry {
    pub dir: V3,
    pub flux_g: f64,
    pub sed: u16,
    pub distance_pc: f64,
    pub route: Route,
}

pub struct Encoder {
    extent: f64,
}
impl Encoder {
    pub fn new() -> Self {
        Self { extent: cell_extent(LEVEL) }
    }
    #[inline]
    pub fn encode(&self, e: &Entry) -> (u32, Record) {
        let cell = vec2pix(LEVEL, e.dir);
        let (c, e1, e2) = frame(LEVEL, cell);
        let k = dot(e.dir, c);
        let q = |a: f64| {
            let t = (a / k / self.extent + 1.0) * 0.5 * 4_294_967_296.0;
            assert!((0.0..4_294_967_295.5).contains(&t), "direction {:?} outside its cell {cell}", e.dir);
            t.round() as u32
        };
        let d = (e.distance_pc.ln() - LN_D0) / LN_D_STEP;
        assert!((-0.5..8191.5).contains(&d), "distance {} pc not representable", e.distance_pc);
        assert!(e.flux_g > 0.0 && (e.flux_g as f32) > 0.0 && e.flux_g.is_finite(), "flux {}", e.flux_g);
        (cell as u32, Record {
            x: q(dot(e.dir, e1)),
            y: q(dot(e.dir, e2)),
            flux: e.flux_g as f32,
            sed: e.sed,
            dr: (d.round() as u16) << 3 | e.route as u16,
        })
    }
}
impl Default for Encoder {
    fn default() -> Self {
        Self::new()
    }
}

pub fn write_meta(dir: &Path, m: &BTreeMap<String, String>) -> std::io::Result<()> {
    let s: String = m.iter().map(|(k, v)| format!("{k} = {v}\n")).collect();
    std::fs::write(dir.join("meta.txt"), s)
}

/// Write a catalogue from memory (tier 0 and tests; the deep tier streams).
pub fn write(dir: &Path, entries: &[Entry], shapes: &[f32], mut meta: BTreeMap<String, String>) -> std::io::Result<()> {
    assert_eq!(shapes.len() % N_NU, 0);
    let n_sed = shapes.len() / N_NU;
    std::fs::create_dir_all(dir)?;
    let enc = Encoder::new();
    let mut r: Vec<(u32, Record)> = entries.iter().map(|e| {
        assert!((e.sed as usize) < n_sed, "sed {} of {n_sed}", e.sed);
        enc.encode(e)
    }).collect();
    r.sort_by(|a, b| a.0.cmp(&b.0).then(b.1.flux.total_cmp(&a.1.flux)));
    let mut off = vec![0u64; npix(LEVEL) + 1];
    r.iter().for_each(|x| off[x.0 as usize + 1] += 1);
    for i in 0..npix(LEVEL) {
        off[i + 1] += off[i];
    }
    let rec: Vec<Record> = r.iter().map(|x| x.1).collect();
    std::fs::write(dir.join("stars.bin"), bytemuck::cast_slice(&rec))?;
    std::fs::write(dir.join("cells.bin"), bytemuck::cast_slice(&off))?;
    std::fs::write(dir.join("sed.bin"), bytemuck::cast_slice(shapes))?;
    meta.insert("version".into(), VERSION.into());
    meta.insert("n_stars".into(), rec.len().to_string());
    meta.insert("n_sed".into(), n_sed.to_string());
    meta.insert("extent".into(), format!("{:e}", enc.extent));
    write_meta(dir, &meta)
}

pub const BATCH: usize = 64;
/// Decoded stars: unit vectors in `dx, dy, dz`, the rest in `recs`; the first `n` count.
pub struct Batch {
    pub n: usize,
    pub dx: [f64; BATCH],
    pub dy: [f64; BATCH],
    pub dz: [f64; BATCH],
    pub recs: [Record; BATCH],
}
impl Default for Batch {
    fn default() -> Self {
        Self { n: 0, dx: [0.0; BATCH], dy: [0.0; BATCH], dz: [0.0; BATCH], recs: [Record::zeroed(); BATCH] }
    }
}
impl Record {
    /// Distance from RX J1856, pc (0.3 % steps).
    pub fn distance_pc(&self) -> f64 {
        (LN_D0 + LN_D_STEP * (self.dr >> 3) as f64).exp()
    }
    pub fn route(&self) -> Route {
        Route::from_bits(self.dr & 7)
    }
}

struct Diffuse {
    level: u32,
    k: usize,
    map: Mmap,
    /// k rows of N_NU
    basis: Vec<f32>,
}

/// Number of spectral coefficients per pixel of the diffuse map.
pub const DIFFUSE_K: usize = crate::basis::K;

pub struct Sky {
    stars: Mmap,
    cells: Mmap,
    sed: Mmap,
    n_sed: usize,
    extent: f64,
    cap: f64,
    centres: Vec<V3>,
    /// distance code -> pc
    dist: Vec<f32>,
    nu: Vec<f64>,
    meta: BTreeMap<String, String>,
    diffuse: Option<Diffuse>,
}

fn map(p: &Path) -> Result<Mmap, String> {
    let f = std::fs::File::open(p).map_err(|e| format!("{}: {e}", p.display()))?;
    // SAFETY: catalogue files are written once, then renamed into place and never modified.
    unsafe { Mmap::map(&f) }.map_err(|e| format!("{}: {e}", p.display()))
}

impl Sky {
    pub fn open(dir: impl AsRef<Path>) -> Result<Self, String> {
        let dir = dir.as_ref();
        let txt = std::fs::read_to_string(dir.join("meta.txt")).map_err(|e| format!("{}/meta.txt: {e}", dir.display()))?;
        let meta: BTreeMap<String, String> =
            txt.lines().filter_map(|l| l.split_once(" = ")).map(|(a, b)| (a.to_string(), b.to_string())).collect();
        let get = |k: &str| meta.get(k).ok_or(format!("meta.txt lacks {k}"));
        let num = |k: &str| get(k)?.parse::<f64>().map_err(|e| format!("{k}: {e}"));
        if get("version")? != VERSION {
            return Err(format!("catalogue version {}, reader {VERSION}", get("version")?));
        }
        let (n, n_sed, extent) = (num("n_stars")? as usize, num("n_sed")? as usize, num("extent")?);
        let (stars, cells, sed) = (map(&dir.join("stars.bin"))?, map(&dir.join("cells.bin"))?, map(&dir.join("sed.bin"))?);
        let off: &[u64] = bytemuck::cast_slice(&cells);
        if stars.len() != n * 16 || off.len() != npix(LEVEL) + 1 || off[npix(LEVEL)] != n as u64 || sed.len() != n_sed * N_NU * 4 {
            return Err(format!("{}: file sizes disagree with meta.txt", dir.display()));
        }
        let diffuse = match meta.get("diffuse_level") {
            None => None,
            Some(l) => {
                let level: u32 = l.parse().map_err(|e| format!("diffuse_level: {e}"))?;
                let basis: Vec<f32> = bytemuck::cast_slice(&map(&dir.join("basis.bin"))?).to_vec();
                let k = basis.len() / N_NU;
                let m = map(&dir.join("diffuse.bin"))?;
                if m.len() != npix(level) * k * 4 || basis.len() != k * N_NU || k != DIFFUSE_K {
                    return Err("diffuse.bin size disagrees with meta.txt".into());
                }
                Some(Diffuse { level, k, map: m, basis })
            }
        };
        Ok(Self { stars, cells, sed, n_sed, extent, cap: (extent * std::f64::consts::SQRT_2).atan().min(extent.atan() * 1.000_01), centres: (0..npix(LEVEL) as u64).map(|p| pix2vec(LEVEL, p)).collect(), dist: (0..8192u16).map(|d| Record { x: 0, y: 0, flux: 0.0, sed: 0, dr: d << 3 }.distance_pc() as f32).collect(), nu: nu_grid(), meta, diffuse })
    }

    pub fn meta(&self) -> &BTreeMap<String, String> {
        &self.meta
    }
    pub fn len(&self) -> usize {
        self.stars.len() / 16
    }
    pub fn is_empty(&self) -> bool {
        self.stars.is_empty()
    }
    pub fn n_cells(&self) -> usize {
        npix(LEVEL)
    }
    pub fn n_sed(&self) -> usize {
        self.n_sed
    }
    /// Raw records of a cell, brightest first.
    #[inline]
    pub fn cell(&self, cell: usize) -> &[Record] {
        let off: &[u64] = bytemuck::cast_slice(&self.cells);
        &bytemuck::cast_slice(&self.stars)[off[cell] as usize..off[cell + 1] as usize]
    }

    /// Fast path: the stars of one cell with flux >= `min_flux`, decoded in
    /// structure-of-arrays batches of up to `BATCH` (vectorised).
    #[inline]
    pub fn for_each_batch(&self, cell: usize, min_flux: f64, mut f: impl FnMut(&Batch)) {
        let recs = self.cell(cell);
        let min = min_flux as f32;
        if recs.is_empty() || recs[0].flux < min {
            return;
        }
        let recs = if recs[recs.len() - 1].flux >= min { recs } else { &recs[..recs.partition_point(|r| r.flux >= min)] };
        let c = self.centres[cell];
        // e1, e2 as in `frame`, scaled so that the integer offsets enter directly
        let h = c[0].hypot(c[1]);
        let e1 = [-c[1] / h, c[0] / h, 0.0];
        let e2 = cross(c, e1);
        let k = self.extent / 2_147_483_648.0;
        let mut b = Batch::default();
        let (mut x, mut y) = ([0.0f64; BATCH], [0.0f64; BATCH]);
        for ch in recs.chunks(BATCH) {
            b.n = ch.len();
            b.recs[..ch.len()].copy_from_slice(ch);
            // Two passes over whole fixed-size arrays (stale lanes are harmless), because
            // the compiler vectorises neither a mixed loop nor one of variable length.
            for ((x, y), r) in x.iter_mut().zip(&mut y).zip(&b.recs) {
                // flipping the top bit subtracts 2^31 and leaves a signed integer
                *x = (r.x ^ 0x8000_0000) as i32 as f64 * k;
                *y = (r.y ^ 0x8000_0000) as i32 as f64 * k;
            }
            for i in 0..BATCH {
                let (x, y) = (x[i], y[i]);
                // (1 + t)^(-1/2); t < 2 extent^2 = 1.4e-4, so the next term is < 1e-20
                let t = x * x + y * y;
                let n = 1.0 - t * (0.5 - t * (0.375 - t * (0.3125 - t * 0.2734375)));
                b.dx[i] = (c[0] + x * e1[0] + y * e2[0]) * n;
                b.dy[i] = (c[1] + x * e1[1] + y * e2[1]) * n;
                b.dz[i] = (c[2] + y * e2[2]) * n;
            }
            f(&b);
        }
    }

    #[inline(always)]
    fn star(&self, b: &Batch, i: usize) -> Star {
        let r = &b.recs[i];
        Star {
            dir: [b.dx[i], b.dy[i], b.dz[i]],
            flux_g: r.flux as f64,
            sed: r.sed as u32,
            distance_pc: self.dist[(r.dr >> 3) as usize] as f64,
            route: Route::from_bits(r.dr & 7),
        }
    }

    /// Stars of one cell with flux >= `min_flux`.
    #[inline]
    pub fn for_each_in_cell(&self, cell: usize, min_flux: f64, mut f: impl FnMut(Star)) {
        self.for_each_batch(cell, min_flux, |b| (0..b.n).for_each(|i| f(self.star(b, i))));
    }

    pub fn for_each(&self, min_flux: f64, mut f: impl FnMut(Star)) {
        (0..self.n_cells()).for_each(|c| self.for_each_in_cell(c, min_flux, &mut f));
    }

    /// Cells that may contain part of the cone.
    pub fn cells_in_cone(&self, centre: V3, radius: f64) -> impl Iterator<Item = usize> + '_ {
        assert!((norm(centre) - 1.0).abs() < 1e-9, "cone axis {centre:?} is not a unit vector");
        assert!((0.0..=std::f64::consts::PI).contains(&radius), "cone radius {radius}");
        let lim = (radius + self.cap).min(std::f64::consts::PI).cos();
        self.centres.iter().enumerate().filter(move |(_, c)| dot(centre, **c) >= lim).map(|(i, _)| i)
    }

    /// Every star within `radius` (rad) of `centre` with <F_nu>_G >= `min_flux`.
    pub fn for_each_in_cone(&self, centre: V3, radius: f64, min_flux: f64, mut f: impl FnMut(Star)) {
        // chord^2 comparison keeps precision for tiny cones
        let ch = 2.0 * (radius / 2.0).sin();
        for c in self.cells_in_cone(centre, radius) {
            self.for_each_batch(c, min_flux, |b| {
                for i in 0..b.n {
                    let d = [b.dx[i] - centre[0], b.dy[i] - centre[1], b.dz[i] - centre[2]];
                    if dot(d, d) <= ch * ch {
                        f(self.star(b, i));
                    }
                }
            });
        }
    }

    /// Rayon iterator over cell indices, for `for_each_in_cell`.
    pub fn par_cells(&self) -> rayon::range::Iter<usize> {
        use rayon::prelude::*;
        (0..self.n_cells()).into_par_iter()
    }

    /// The Sun as this catalogue holds it.
    pub fn sun(&self) -> Option<Star> {
        let v: Vec<f64> = self.meta.get("sun_dir")?.split(' ').map(|x| x.parse().unwrap()).collect();
        let mut hit = None;
        self.for_each_in_cone(unit([v[0], v[1], v[2]]), 1e-8, 0.0, |s| {
            if s.route == Route::SunMeasured {
                hit = Some(s);
            }
        });
        hit
    }

    pub fn nu_grid(&self) -> &[f64] {
        &self.nu
    }
    pub fn nu_range(&self) -> (f64, f64) {
        (self.nu[0], self.nu[N_NU - 1])
    }
    #[inline]
    pub fn shape(&self, sed: u32) -> &[f32] {
        assert!((sed as usize) < self.n_sed, "sed {sed} of {}", self.n_sed);
        &bytemuck::cast_slice(&self.sed)[sed as usize * N_NU..(sed as usize + 1) * N_NU]
    }
    /// F_nu of a star, erg s^-1 cm^-2 Hz^-1. `nu` must lie in `nu_range()`.
    pub fn star_flux_nu(&self, s: &Star, nu: f64) -> f64 {
        let (i, t) = locate(nu);
        let q = self.shape(s.sed);
        s.flux_g * (q[i] as f64 * (1.0 - t) + q[i + 1] as f64 * t)
    }

    pub fn has_diffuse(&self) -> bool {
        self.diffuse.is_some()
    }
    pub fn diffuse_level(&self) -> Option<u32> {
        self.diffuse.as_ref().map(|d| d.level)
    }
    /// Coefficients of the diffuse intensity in pixel `pix` on `diffuse_basis`.
    pub fn diffuse_coeffs(&self, pix: usize) -> &[f32] {
        let d = self.diffuse.as_ref().expect("catalogue has no diffuse light");
        &bytemuck::cast_slice(&d.map)[pix * d.k..(pix + 1) * d.k]
    }
    /// (k, basis): `k` rows of N_NU samples on `nu_grid()`.
    pub fn diffuse_basis(&self) -> (usize, &[f32]) {
        let d = self.diffuse.as_ref().expect("catalogue has no diffuse light");
        (d.k, &d.basis)
    }
    /// Spectral coefficients of the diffuse light towards `dir`, bilinear
    /// between pixel centres. Multiply by `diffuse_at_nu` rows (or your own
    /// band integrals of `diffuse_basis`) to get intensities at many
    /// frequencies for the price of one lookup.
    #[inline]
    pub fn diffuse_spectrum(&self, dir: V3) -> [f32; DIFFUSE_K] {
        let d = self.diffuse.as_ref().expect("catalogue has no diffuse light");
        let all: &[f32] = bytemuck::cast_slice(&d.map);
        let mut c = [0f32; DIFFUSE_K];
        for (p, w) in crate::healpix::interp4(d.level, dir) {
            let row: &[f32; DIFFUSE_K] = all[p as usize * DIFFUSE_K..][..DIFFUSE_K].try_into().unwrap();
            for k in 0..DIFFUSE_K {
                c[k] += w as f32 * row[k];
            }
        }
        c
    }
    /// Values of the basis spectra at `nu`: I_nu = sum_k spectrum[k] * row[k].
    pub fn diffuse_at_nu(&self, nu: f64) -> [f32; DIFFUSE_K] {
        let d = self.diffuse.as_ref().expect("catalogue has no diffuse light");
        let (i, t) = locate(nu);
        std::array::from_fn(|k| (d.basis[k * N_NU + i] as f64 * (1.0 - t) + d.basis[k * N_NU + i + 1] as f64 * t) as f32)
    }
    /// Diffuse I_nu, erg s^-1 cm^-2 Hz^-1 sr^-1; 0 if the catalogue has none.
    pub fn diffuse_i_nu(&self, dir: V3, nu: f64) -> f64 {
        if self.diffuse.is_none() {
            return 0.0;
        }
        let (c, b) = (self.diffuse_spectrum(dir), self.diffuse_at_nu(nu));
        (0..DIFFUSE_K).map(|k| c[k] as f64 * b[k] as f64).sum()
    }
}
