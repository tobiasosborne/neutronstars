//! Point sources: every catalogue star, lensed, aberrated, Doppler-shifted and
//! deposited. No sampling, no magnitude cut.
//!
//! Stars are sorted along a space-filling curve and cut into chunks of 64.
//! Over a chunk the lens map is smooth, so the image of a star is
//! `A(c) n + B(c) s_hat` with c = n . s_hat and A, B cubic polynomials fitted
//! at four exact points. The boost is linear in that vector, so the whole
//! transform is a short polynomial and one 4x4 product per star. Chunks near
//! the lens axis or the secondary-image limit take the exact path instead. A
//! chunk whose image is far smaller than a pixel is deposited as one source
//! carrying the exact summed spectrum.

use crate::camera::{Camera, Projection, View};
use crate::lens::{BitTable, LensTable, cubic};
use crate::math::*;
use crate::optics::Provenance;
use crate::spectra::SpectralLibrary;
use rayon::prelude::*;
use std::f64::consts::PI;

pub const CHUNK: usize = 64;
/// Chunks per group for the first culling step.
pub const GROUP: usize = 32;
/// Smallest 1 - cos(Phi) in the image tables (Phi = 1.4e-4 rad); closer to the
/// lens axis every star takes the exact map.
const X_LO: f64 = 1e-8;

pub struct Chunk {
    pub start: u32,
    pub len: u32,
    /// Flux-weighted mean direction, normalised, and bounding radius in rad.
    pub center: [f32; 3],
    pub radius: f32,
}

pub struct PointCatalogue {
    pub x: Vec<f32>,
    pub y: Vec<f32>,
    pub z: Vec<f32>,
    pub amp: Vec<f32>,
    pub spec: Vec<u16>,
    pub chunks: Vec<Chunk>,
    /// Bounding cones of `GROUP` consecutive chunks.
    pub groups: Vec<([f64; 3], f64)>,
    /// Summed spectrum of each chunk on the library grid.
    pub chunk_spec: SpectralLibrary,
    pub library: SpectralLibrary,
    pub source: Provenance,
}

/// Morton key on the faces of a cube, 2^26 cells per face.
fn morton(d: V3) -> u64 {
    let a = [d[0].abs(), d[1].abs(), d[2].abs()];
    let m = if a[0] >= a[1] && a[0] >= a[2] { 0 } else if a[1] >= a[2] { 1 } else { 2 };
    let face = 2 * m as u64 + (d[m] < 0.0) as u64;
    let q = |v: f64| (((v / a[m]).atan() / (0.25 * PI) * 0.5 + 0.5) * 8192.0).clamp(0.0, 8191.0) as u64;
    let (u, v) = (q(d[(m + 1) % 3]), q(d[(m + 2) % 3]));
    let spread = |mut x: u64| {
        x = (x | x << 8) & 0x00ff00ff;
        x = (x | x << 4) & 0x0f0f0f0f;
        x = (x | x << 2) & 0x33333333;
        (x | x << 1) & 0x55555555
    };
    face << 26 | spread(u) | spread(v) << 1
}

impl PointCatalogue {
    /// `dirs`: unit vectors at infinity, ICRS. F_nu(nu) of source i at infinity
    /// = amplitude[i] * library[spectrum[i]](nu), erg s^-1 cm^-2 Hz^-1.
    #[track_caller]
    pub fn build(dirs: &[V3], amplitude: &[f32], spectrum: &[u16], library: SpectralLibrary, source: Provenance) -> Self {
        let n = dirs.len();
        assert!(n < u32::MAX as usize && amplitude.len() == n && spectrum.len() == n, "column lengths differ: {n}, {}, {}", amplitude.len(), spectrum.len());
        let mut key: Vec<(u64, u32)> = dirs
            .par_iter()
            .enumerate()
            .map(|(i, d)| {
                assert_unit("source direction", *d);
                assert!(amplitude[i].is_finite() && amplitude[i] >= 0.0, "amplitude[{i}] = {}", amplitude[i]);
                assert!((spectrum[i] as usize) < library.len(), "spectrum[{i}] = {} of {}", spectrum[i], library.len());
                (morton(*d), i as u32)
            })
            .collect();
        key.par_sort_unstable();
        let col = |k: usize| key.par_iter().map(|&(_, i)| dirs[i as usize][k] as f32).collect::<Vec<f32>>();
        let (x, y, z) = (col(0), col(1), col(2));
        let amp: Vec<f32> = key.par_iter().map(|&(_, i)| amplitude[i as usize]).collect();
        let spec: Vec<u16> = key.par_iter().map(|&(_, i)| spectrum[i as usize]).collect();
        // A chunk never spans two coarse cells (6 x 4^4), which bounds its radius.
        let mut bounds: Vec<(u32, u32)> = Vec::with_capacity(n / CHUNK * 5 / 4 + 1);
        let mut s = 0;
        while s < n {
            let cell = key[s].0 >> 18;
            let mut e = s + 1;
            while e < n && e - s < CHUNK && key[e].0 >> 18 == cell {
                e += 1;
            }
            bounds.push((s as u32, (e - s) as u32));
            s = e;
        }
        let nk = library.n_nu;
        // Chunk spectra keep every `st`-th sample, at most 3.5% apart.
        let st = (1..=nk - 1).filter(|s| (nk - 1) % s == 0 && (nk - 1) / s >= 3 && *s as f64 * library.dln_nu <= 0.035).max().unwrap_or(1);
        let built: Vec<(Chunk, Vec<f32>)> = bounds
            .par_iter()
            .map(|&(start, len)| {
                let r = start as usize..(start + len) as usize;
                let (mut m, mut geo) = ([0f64; 3], [0f64; 3]);
                let mut sp = vec![0f64; nk];
                for i in r.clone() {
                    let d = [x[i] as f64, y[i] as f64, z[i] as f64];
                    m = add(m, scale(d, amp[i] as f64));
                    geo = add(geo, d);
                    let l = &library.spectra[spec[i] as usize * nk..][..nk];
                    for k in 0..nk {
                        sp[k] += amp[i] as f64 * l[k] as f64;
                    }
                }
                let c = unit(if norm(m) > 0.0 { m } else { geo });
                let rad = r.map(|i| norm(cross(c, [x[i] as f64, y[i] as f64, z[i] as f64])).asin()).fold(0.0, f64::max);
                (
                    Chunk { start, len, center: c.map(|v| v as f32), radius: rad as f32 * 1.0001 + 2e-7 },
                    sp.iter().step_by(st).map(|v| *v as f32).collect(),
                )
            })
            .collect();
        let mut chunks = Vec::with_capacity(built.len());
        let mut cs = Vec::with_capacity(built.len() * nk);
        for (c, s) in built {
            chunks.push(c);
            cs.extend(s);
        }
        let chunk_spec = SpectralLibrary { ln_nu0: library.ln_nu0, dln_nu: library.dln_nu * st as f64, n_nu: (nk - 1) / st + 1, spectra: cs };
        let groups = chunks
            .chunks(GROUP)
            .map(|g| {
                let c = unit(g.iter().fold([0.0; 3], |a, c| add(a, c.center.map(|v| v as f64))));
                let r = g.iter().map(|k| norm(cross(c, k.center.map(|v| v as f64))).atan2(dot(c, k.center.map(|v| v as f64))) + k.radius as f64);
                (c, r.fold(0.0, f64::max) + 1e-6)
            })
            .collect();
        PointCatalogue { x, y, z, amp, spec, chunks, groups, chunk_spec, library, source }
    }
    pub fn len(&self) -> usize {
        self.x.len()
    }
    pub fn is_empty(&self) -> bool {
        self.x.is_empty()
    }
}

/// Primary (direct) or secondary (around the far side) image.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Image {
    Primary,
    Secondary,
}

/// Image of one source direction: static-frame direction coefficients
/// m = a n + b s_hat, and the magnification |dOmega_image/dOmega_source|.
#[derive(Clone, Copy, Debug)]
pub struct Coef {
    pub a: f64,
    pub b: f64,
    pub mag: f64,
    pub theta: f64,
}

/// Exact image of a source at angle `phi` in (0, pi] from the star's
/// direction; None when the ray would hit the star.
#[inline]
pub fn image_coef(lens: &LensTable, phi: f64, which: Image) -> Option<Coef> {
    let sgn = if which == Image::Primary { 1.0 } else { -1.0 };
    let phis = sgn * phi;
    if phis < lens.phi_min {
        return None;
    }
    let (th, dth) = lens.image(phis);
    let (sp, cp) = phi.sin_cos();
    let (st, ct) = th.sin_cos();
    // At the antipode both sines vanish and their ratio is dtheta/dPhi.
    let a = if PI - phi < 1e-6 { dth } else { st / sp };
    let a = sgn * a;
    Some(Coef { a, b: ct - a * cp, mag: (a * dth).abs(), theta: th })
}

/// (a, b, mag) of [`Coef`] against x = 1 - cos(Phi), for both images. NaN
/// where a segment touches the end of the secondary branch.
pub struct ImageTables {
    primary: BitTable<3>,
    secondary: Option<BitTable<3>>,
}

impl ImageTables {
    pub fn new(lens: &LensTable) -> Self {
        let make = |w: Image| {
            BitTable::new(X_LO, |x| {
                let phi = 2.0 * (0.5 * x).sqrt().min(1.0).asin();
                image_coef(lens, phi, w).map(|k| [k.a, k.b, k.mag])
            })
        };
        ImageTables { primary: make(Image::Primary), secondary: (lens.phi_min < 0.0).then(|| make(Image::Secondary)) }
    }
    #[inline(always)]
    fn at(&self, x: f64, which: Image) -> [f64; 3] {
        match (which, &self.secondary) {
            (Image::Primary, _) => self.primary.at(x),
            (Image::Secondary, Some(t)) => t.at(x),
            _ => [f64::NAN; 3],
        }
    }
}

/// Frame-level constants of the star transform.
pub struct StarXform<'a> {
    pub tables: &'a ImageTables,
    pub cat: &'a PointCatalogue,
    pub lens: &'a LensTable,
    pub view: &'a View,
    pub cam: &'a Camera,
    s: [f32; 3],
    /// Rows (nu ratio, right, up, forward) of the boost acting on (1, n).
    rows: [[f32; 4]; 4],
    /// The same rows applied to (0, s_hat).
    rs: [f32; 4],
    cx: f32,
    cy: f32,
    f: f32,
    half_diag: f64,
    inv_lapse2: f64,
}

/// How a chunk's stars are transformed.
pub enum Path {
    Poly { c0: f32, a: [f32; 4], b: [f32; 4], m: [f32; 4] },
    Exact,
}

/// Structure of arrays for up to 64 transformed stars. `w` multiplies
/// S(nu/D_tot) to give F_nu in the camera frame; `z` <= 0 marks no image.
pub struct Batch {
    pub px: [f32; CHUNK],
    pub py: [f32; CHUNK],
    pub d: [f32; CHUNK],
    pub w: [f32; CHUNK],
    pub ok: [bool; CHUNK],
}

impl Default for Batch {
    fn default() -> Self {
        Batch { px: [0.0; CHUNK], py: [0.0; CHUNK], d: [1.0; CHUNK], w: [0.0; CHUNK], ok: [false; CHUNK] }
    }
}

/// atan(x) for x in [0, inf) times 1/x, f32, by reduction to [0, tan(pi/8)].
#[inline(always)]
fn atan2_pos(s: f32, z: f32) -> f32 {
    // Angle in [0, pi] of the point (z, s), s >= 0.
    let (a, off) = if z >= s {
        (s / z, 0.0)
    } else if z <= -s {
        (s / z, std::f32::consts::PI)
    } else {
        (-z / s, std::f32::consts::FRAC_PI_2)
    };
    // One more halving: atan a = 2 atan(a/(1 + sqrt(1 + a^2))).
    let h = a / (1.0 + a.mul_add(a, 1.0).sqrt());
    let q = h * h;
    let p = q.mul_add(q.mul_add(q.mul_add(q.mul_add(q.mul_add(-1.0 / 11.0, 1.0 / 9.0), -1.0 / 7.0), 1.0 / 5.0), -1.0 / 3.0), 1.0);
    (2.0 * h).mul_add(p, off)
}

impl<'a> StarXform<'a> {
    pub fn new(cat: &'a PointCatalogue, lens: &'a LensTable, tables: &'a ImageTables, view: &'a View, cam: &'a Camera) -> Self {
        let (b, t) = (&view.boost, &view.triad);
        let row = |f: &dyn Fn((f64, V3)) -> f64| {
            [f(b.forward(1.0, [0.0; 3])), f(b.forward(0.0, [1.0, 0.0, 0.0])), f(b.forward(0.0, [0.0, 1.0, 0.0])), f(b.forward(0.0, [0.0, 0.0, 1.0]))].map(|v| v as f32)
        };
        let rows = [row(&|(e, _)| e), row(&|(_, v)| dot(v, t[0])), row(&|(_, v)| dot(v, t[1])), row(&|(_, v)| dot(v, t[2]))];
        let (e, v) = b.forward(0.0, view.s_hat);
        StarXform {
            cat, lens, tables, view, cam,
            s: view.s_hat.map(|v| v as f32),
            rows,
            rs: [e, dot(v, t[0]), dot(v, t[1]), dot(v, t[2])].map(|v| v as f32),
            cx: 0.5 * cam.width as f32,
            cy: 0.5 * cam.height as f32,
            f: cam.f_px as f32,
            half_diag: cam.half_diagonal(),
            inv_lapse2: 1.0 / (view.lapse * view.lapse),
        }
    }

    /// (a, b, mag) for a unit vector `n`, from the tables, or from the exact
    /// map near the axis and at the end of the secondary branch.
    #[inline]
    fn coef(&self, n: V3, which: Image) -> Option<[f64; 3]> {
        let s = self.view.s_hat;
        let d = [n[0] - s[0], n[1] - s[1], n[2] - s[2]];
        let x = 0.5 * dot(d, d);
        if x > 2.0 * X_LO {
            let k = self.tables.at(x.min(2.0), which);
            if k[0].is_finite() {
                return Some(k);
            }
        }
        let phi = norm(cross(n, s)).atan2(dot(n, s));
        assert!(phi > 1e-9, "source exactly behind the star: its image is the Einstein ring, not a point (Phi = {phi:e})");
        image_coef(self.lens, phi, which).map(|k| [k.a, k.b, k.mag])
    }

    /// True when no star of the group can reach the image in this branch.
    pub fn group_hidden(&self, (c, rho): &(V3, f64), which: Image) -> bool {
        let s = self.view.s_hat;
        let phi = norm(cross(*c, s)).atan2(dot(*c, s));
        if which == Image::Secondary {
            return phi - rho > -self.lens.phi_min;
        }
        // Lensing pushes primary images away from the star, by less than the
        // displacement of the group's nearest point.
        if phi < 3.0 * rho || phi < 0.2 {
            return false;
        }
        let near = phi - rho;
        let Some(k) = image_coef(self.lens, near, which) else { return false };
        let shift = (k.theta - near).abs();
        let (d, v) = self.view.to_camera(*c);
        // The boost scales angles by 1/D_b; D_b varies by less than e^{2 rho}
        // over the group for beta < 0.9.
        let rad = (rho + shift) / d * (2.0 * (rho + shift)).exp();
        v[2].clamp(-1.0, 1.0).acos() > self.half_diag + rad + 5.0 / self.cam.f_px
    }

    /// Exact image of direction `n` (f64), with position, D_b and weight per
    /// unit amplitude: F_cam(nu) = mag D_tot^3/D_b^2 F_inf(nu/D_tot).
    pub fn exact(&self, n: V3, which: Image) -> Option<(f64, f64, f64, f64)> {
        let [a, b, mag] = self.coef(n, which)?;
        let (d, v) = self.view.to_camera(comb(n, a, self.view.s_hat, b));
        let (px, py) = self.cam.project(v)?;
        Some((px, py, d, mag * d * self.inv_lapse2 / self.view.lapse))
    }

    /// Classify a chunk for one image. Returns None when it cannot touch the
    /// frame. The second value is the bound on the image radius in pixels.
    pub fn classify(&self, ch: &Chunk, which: Image) -> Option<(Path, f64)> {
        let n = ch.center.map(|v| v as f64);
        // The cubic is fitted over at least 1e-3 rad: over a smaller range its
        // divided differences drown in rounding.
        let rho = (ch.radius as f64).max(1e-3);
        let c = dot(n, self.view.s_hat).clamp(-1.0, 1.0);
        let phi = c.acos();
        let reach = -self.lens.phi_min;
        if which == Image::Secondary && phi - rho > reach {
            return None;
        }
        let near_limit = if which == Image::Secondary { phi + rho >= reach } else { phi - rho <= -reach };
        // cos(Phi) in f32 carries 6e-8, a relative 6e-8/Phi^2 in the stretch.
        if phi < (6.0 * rho).max(0.08) || near_limit {
            return Some((Path::Exact, f64::INFINITY));
        }
        let [a, b, mag] = self.coef(n, which)?;
        let (d, v) = self.view.to_camera(comb(n, a, self.view.s_hat, b));
        // Local stretch of the image: tangential |a|, radial mag/|a|, then the
        // conformal aberration factor 1/D_b. Phi changes by at most a sixth
        // over the chunk, so a factor 1.6 covers the variation.
        let stretch = a.abs().max(mag / a.abs()) / d;
        let rad = 1.6 * ch.radius as f64 * stretch;
        let margin = 5.0 / self.cam.f_px;
        let off = v[2].clamp(-1.0, 1.0).acos();
        if off > self.half_diag + rad + margin {
            return None;
        }
        let (lo, hi) = ((phi + rho).min(PI).cos(), (phi - rho).cos());
        let (c0, h) = (0.5 * (lo + hi), 0.5 * (hi - lo));
        let mut y = [[0f64; 4]; 3];
        for (j, u) in [-1.0, -1.0 / 3.0, 1.0 / 3.0, 1.0].into_iter().enumerate() {
            let k = self.tables.at((1.0 - c0 - h * u).clamp(X_LO, 2.0), which);
            if !k[0].is_finite() {
                return Some((Path::Exact, f64::INFINITY));
            }
            (y[0][j], y[1][j], y[2][j]) = (k[0], k[1], k[2]);
        }
        let i = 1.0 / h;
        let fit = |y: [f64; 4]| {
            let p = cubic(y);
            [p[0] as f32, (p[1] * i) as f32, (p[2] * i * i) as f32, (p[3] * i * i * i) as f32]
        };
        Some((Path::Poly { c0: c0 as f32, a: fit(y[0]), b: fit(y[1]), m: fit(y[2]) }, rad * self.cam.f_px * 1.3))
    }

    #[inline(always)]
    pub fn transform(&self, ch: &Chunk, which: Image, path: &Path, out: &mut Batch) {
        let (s, l) = (ch.start as usize, ch.len as usize);
        let r = s..s + l;
        let (x, y, z, amp) = (&self.cat.x[r.clone()], &self.cat.y[r.clone()], &self.cat.z[r.clone()], &self.cat.amp[r]);
        match path {
            Path::Poly { c0, a, b, m } => {
                let g = (self.inv_lapse2 / self.view.lapse) as f32;
                let pinhole = self.cam.projection == Projection::Pinhole;
                let mut zc = [0f32; CHUNK];
                for i in 0..l {
                    let c = x[i].mul_add(self.s[0], y[i].mul_add(self.s[1], z[i] * self.s[2])) - c0;
                    let pa = c.mul_add(c.mul_add(c.mul_add(a[3], a[2]), a[1]), a[0]);
                    let pb = c.mul_add(c.mul_add(c.mul_add(b[3], b[2]), b[1]), b[0]);
                    let pm = c.mul_add(c.mul_add(c.mul_add(m[3], m[2]), m[1]), m[0]);
                    let lin = |k: usize| {
                        let q = &self.rows[k];
                        let t = x[i].mul_add(q[1], y[i].mul_add(q[2], z[i] * q[3]));
                        pa.mul_add(t, pb.mul_add(self.rs[k], q[0]))
                    };
                    let (d, u, v, w) = (lin(0), lin(1), lin(2), lin(3));
                    out.d[i] = d;
                    out.w[i] = amp[i] * pm * d * g;
                    out.px[i] = u;
                    out.py[i] = v;
                    zc[i] = w;
                }
                if pinhole {
                    for i in 0..l {
                        let k = self.f / zc[i];
                        out.px[i] = out.px[i].mul_add(k, self.cx);
                        out.py[i] = out.py[i].mul_add(-k, self.cy);
                        out.ok[i] = zc[i] > 0.0;
                    }
                } else {
                    for i in 0..l {
                        let (u, v) = (out.px[i], out.py[i]);
                        let s = u.mul_add(u, v * v).sqrt();
                        let k = if s > 0.0 { self.f * atan2_pos(s, zc[i]) / s } else { self.f / zc[i].abs() };
                        out.px[i] = u.mul_add(k, self.cx);
                        out.py[i] = v.mul_add(-k, self.cy);
                        out.ok[i] = true;
                    }
                }
            }
            Path::Exact => {
                for i in 0..l {
                    match self.exact(unit([x[i] as f64, y[i] as f64, z[i] as f64]), which) {
                        Some((px, py, d, w)) => {
                            out.px[i] = px as f32;
                            out.py[i] = py as f32;
                            out.d[i] = d as f32;
                            out.w[i] = amp[i] * w as f32;
                            out.ok[i] = true;
                        }
                        None => out.ok[i] = false,
                    }
                }
            }
        }
    }
}
