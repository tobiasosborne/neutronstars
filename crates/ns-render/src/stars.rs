//! Point sources: every catalogue star, lensed, aberrated, Doppler-shifted and
//! deposited. No sampling, no magnitude cut.
//!
//! Stars are sorted along a space-filling curve and cut into chunks of 64.
//! Over a chunk the lens map is smooth, so the image of a star is
//! `A(x) n + B(x) s_hat` with x = 1 - n . s_hat and A, B polynomials of degree
//! five through six exact points. The boost is linear in that vector, so the whole
//! transform is a short polynomial and one 4x4 product per star. Chunks near
//! the lens axis or the secondary-image limit take the exact path instead. A
//! chunk whose image is far smaller than a pixel, such as the crowd of
//! secondary images behind a distant star, is deposited once: its stars' summed
//! spectrum at their flux-weighted mean position.

use crate::camera::{Camera, Projection, View};
use crate::lens::{BitTable, LensTable};
use crate::math::*;
use crate::optics::Provenance;
use crate::simd::F8;
use crate::spectra::SpectralLibrary;
use rayon::prelude::*;
use std::f64::consts::PI;

pub const CHUNK: usize = 64;
const LANES: usize = 8;
/// Chunks per group for the first culling step.
pub const GROUP: usize = 32;
/// Smallest 1 - cos(Phi) in the image tables (Phi = 1.4e-4 rad); closer to the
/// lens axis every star takes the exact map.
const X_LO: f64 = 1e-8;
/// Smallest angle from the lens axis at which a chunk takes the cubics, rad.
const PHI_POLY: f64 = 0.03;

pub struct Chunk {
    pub start: u32,
    pub len: u32,
    /// Mean direction, normalised, and bounding radius in rad.
    pub center: [f32; 3],
    pub radius: f32,
}

pub struct PointCatalogue {
    /// Columns; x, y, z, amp carry `LANES` zeros past the last star, so that
    /// eight-lane loads at the end of the last chunk stay inside.
    pub x: Vec<f32>,
    pub y: Vec<f32>,
    pub z: Vec<f32>,
    pub amp: Vec<f32>,
    pub spec: Vec<u16>,
    pub chunks: Vec<Chunk>,
    /// Bounding cones of `GROUP` consecutive chunks.
    pub groups: Vec<([f64; 3], f64)>,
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

/// The library with its most used spectra first and unused ones dropped, and
/// the new index of each old one. A few hundred spectra serve most stars;
/// together they stay in cache.
fn by_popularity(lib: SpectralLibrary, used: &[u16]) -> (SpectralLibrary, Vec<u16>) {
    let mut count = vec![0u32; lib.len()];
    used.iter().for_each(|s| count[*s as usize] += 1);
    let mut order: Vec<usize> = (0..lib.len()).filter(|s| count[*s] > 0).collect();
    order.sort_by_key(|s| (std::cmp::Reverse(count[*s]), *s));
    let mut rank = vec![0u16; lib.len()];
    order.iter().enumerate().for_each(|(new, old)| rank[*old] = new as u16);
    let spectra = order.iter().flat_map(|s| lib.spectra[s * lib.n_nu..][..lib.n_nu].iter().copied()).collect();
    (SpectralLibrary { spectra, ..lib }, rank)
}

impl PointCatalogue {
    /// `dirs`: unit vectors at infinity, ICRS. F_nu(nu) of source i at infinity
    /// = amplitude[i] * library[spectrum[i]](nu), erg s^-1 cm^-2 Hz^-1. Stars
    /// and library are reordered.
    #[track_caller]
    pub fn build(dirs: &[V3], amplitude: &[f32], spectrum: &[u16], library: SpectralLibrary, source: Provenance) -> Self {
        let n = dirs.len();
        assert!(library.len() <= 1 << 16, "{} spectra do not fit a 16-bit index", library.len());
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
        let (library, rank) = by_popularity(library, spectrum);
        let col = |k: usize| key.par_iter().map(|&(_, i)| dirs[i as usize][k] as f32).collect::<Vec<f32>>();
        let (x, y, z) = (col(0), col(1), col(2));
        let amp: Vec<f32> = key.par_iter().map(|&(_, i)| amplitude[i as usize]).collect();
        let spec: Vec<u16> = key.par_iter().map(|&(_, i)| rank[spectrum[i as usize] as usize]).collect();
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
        let chunks: Vec<Chunk> = bounds
            .par_iter()
            .map(|&(start, len)| {
                let r = start as usize..(start + len) as usize;
                let at = |i: usize| [x[i] as f64, y[i] as f64, z[i] as f64];
                let c = unit(r.clone().fold([0f64; 3], |m, i| add(m, at(i))));
                let rad = r.map(|i| norm(cross(c, at(i))).asin()).fold(0.0, f64::max);
                Chunk { start, len, center: c.map(|v| v as f32), radius: rad as f32 * 1.0001 + 2e-7 }
            })
            .collect();
        let groups = chunks
            .chunks(GROUP)
            .map(|g| {
                let c = unit(g.iter().fold([0.0; 3], |a, c| add(a, c.center.map(|v| v as f64))));
                let r = g.iter().map(|k| norm(cross(c, k.center.map(|v| v as f64))).atan2(dot(c, k.center.map(|v| v as f64))) + k.radius as f64);
                (c, r.fold(0.0, f64::max) + 1e-6)
            })
            .collect();
        let pad = |mut v: Vec<f32>| {
            v.extend([0.0; LANES]);
            v
        };
        PointCatalogue { x: pad(x), y: pad(y), z: pad(z), amp: pad(amp), spec, chunks, groups, library, source }
    }
    pub fn len(&self) -> usize {
        self.spec.len()
    }
    pub fn is_empty(&self) -> bool {
        self.spec.is_empty()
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

/// cos((2 j + 1) pi/12): nodes of the Chebyshev polynomial T6.
const NODES6: [f64; 6] = [0.965_925_826_289_068_3, 0.707_106_781_186_547_5, 0.258_819_045_102_520_74, -0.258_819_045_102_520_74, -0.707_106_781_186_547_5, -0.965_925_826_289_068_3];

/// Row k: weights of the six values in the coefficient of u^k of the quintic
/// through them.
const FIT6: [[f64; 6]; 6] = {
    let mut m = [[0.0; 6]; 6];
    let mut j = 0;
    while j < 6 {
        // Discrete orthogonality: c_k = (2 - delta_k0)/6 sum_j y_j T_k(u_j).
        let u = NODES6[j];
        let mut t = [1.0, u, 0.0, 0.0, 0.0, 0.0];
        let mut k = 2;
        while k < 6 {
            t[k] = 2.0 * u * t[k - 1] - t[k - 2];
            k += 1;
        }
        let c = [t[0] / 6.0, t[1] / 3.0, t[2] / 3.0, t[3] / 3.0, t[4] / 3.0, t[5] / 3.0];
        // Powers of u from T0 .. T5.
        let p = [c[0] - c[2] + c[4], c[1] - 3.0 * c[3] + 5.0 * c[5], 2.0 * c[2] - 8.0 * c[4], 4.0 * c[3] - 20.0 * c[5], 8.0 * c[4], 16.0 * c[5]];
        let mut k = 0;
        while k < 6 {
            m[k][j] = p[k];
            k += 1;
        }
        j += 1;
    }
    m
};

/// How a chunk's stars are transformed.
pub enum Path {
    /// Polynomials for a, b and the magnification in u = (x - x0)/h,
    /// x = 1 - cos(Phi), |u| <= 1 over the chunk;
    /// Doppler factor at the chunk's centre and its logarithm.
    /// stars beyond `x_max` have no image.
    Poly { x0: f32, inv_h: f32, x_max: f32, a: [f32; 6], b: [f32; 6], m: [f32; 6], d: f32, ln_d: f32 },
    /// The same near the lens axis: sin(theta), cos(theta) and sin(theta)
    /// dtheta/dPhi against the chord w = 2 sin(Phi/2). They are smooth across
    /// the axis; the division by sin(Phi) is done star by star.
    Near { w0: f32, inv_h: f32, sgn: f32, s: [f32; 6], c: [f32; 6], m: [f32; 6], d: f32, ln_d: f32 },
    Exact,
}

/// Structure of arrays for up to 64 transformed stars. `w` multiplies
/// S(nu/D_tot) to give F_nu in the camera frame.
pub struct Batch {
    pub px: [f32; CHUNK],
    pub py: [f32; CHUNK],
    pub d: [f32; CHUNK],
    pub ln_d: [f32; CHUNK],
    pub w: [f32; CHUNK],
    /// Bit i is set when star i has an image.
    pub ok: u64,
}

impl Default for Batch {
    fn default() -> Self {
        let z = [0.0; CHUNK];
        Batch { px: z, py: z, d: z, ln_d: z, w: z, ok: 0 }
    }
}

impl Batch {
    /// Bits of the stars with x0 < px < x1 and y0 < py < y1, and the bounding
    /// box (x0, x1, y0, y1) of their positions.
    #[inline(always)]
    pub fn inside(&self, (x0, x1, y0, y1): (f32, f32, f32, f32)) -> (u64, (f32, f32, f32, f32)) {
        let s = F8::splat;
        let (big, mut lo, mut hi) = (s(f32::MAX), [s(f32::MAX); 2], [s(f32::MIN); 2]);
        let mut m = 0u64;
        let (px, py) = (self.px.as_chunks::<LANES>().0, self.py.as_chunks::<LANES>().0);
        for k in 0..CHUNK / LANES {
            let ok = (self.ok >> (k * LANES)) as u8;
            if ok == 0 {
                continue;
            }
            let (x, y) = (F8::load(&px[k]), F8::load(&py[k]));
            let t = s(x0).lt(x).and(x.lt(s(x1))).and(s(y0).lt(y)).and(y.lt(s(y1)));
            m |= ((t.bits() & ok) as u64) << (k * LANES);
            // Lanes without an image hold positions of earlier stars or of
            // none; they can only widen the box, never shrink it.
            for (i, v) in [x, y].into_iter().enumerate() {
                lo[i] = t.select(v, big).min(lo[i]);
                hi[i] = t.select(v, s(f32::MIN)).max(hi[i]);
            }
        }
        let red = |v: F8, f: fn(f32, f32) -> f32| {
            let mut o = [0f32; LANES];
            v.store(&mut o);
            o.into_iter().reduce(f).unwrap()
        };
        (m, (red(lo[0], f32::min), red(hi[0], f32::max), red(lo[1], f32::min), red(hi[1], f32::max)))
    }
}

/// Angle in [0, pi] of the point (z, s), s >= 0.
#[inline(always)]
fn atan2_pos(s: F8, z: F8) -> F8 {
    let (c, zero) = (F8::splat, F8::splat(0.0));
    let neg_z = zero.sub(z);
    // |z| < s: atan(-z/s) + pi/2. Otherwise atan(s/z), plus pi for z < 0.
    let mid = neg_z.lt(s).and(z.lt(s));
    let a = mid.select(neg_z, s).div(mid.select(s, z));
    let off = mid.select(c(std::f32::consts::FRAC_PI_2), z.lt(zero).select(c(std::f32::consts::PI), zero));
    // One more halving: atan a = 2 atan(a/(1 + sqrt(1 + a^2))).
    let h = a.div(a.mul_add(a, c(1.0)).sqrt().add(c(1.0)));
    let q = h.mul(h);
    let mut p = c(-1.0 / 11.0);
    for k in [1.0 / 9.0, -1.0 / 7.0, 1.0 / 5.0, -1.0 / 3.0, 1.0] {
        p = q.mul_add(p, c(k));
    }
    h.add(h).mul_add(p, off)
}

/// ln(d) near `r`: twice the Taylor series of artanh(z), z = (d - r)/(d + r),
/// to z^9. |z| < 0.2 gives an error below 4e-9.
#[inline(always)]
fn ln_near(d: F8, r: f32, ln_r: f32) -> F8 {
    let c = F8::splat;
    let z = d.sub(c(r)).div(d.add(c(r)));
    let q = z.mul(z);
    let mut p = c(1.0 / 9.0);
    for k in [1.0 / 7.0, 1.0 / 5.0, 1.0 / 3.0, 1.0] {
        p = q.mul_add(p, c(k));
    }
    z.add(z).mul_add(p, c(ln_r))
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
    /// frame. The second value bounds the image radius in pixels.
    pub fn classify(&self, ch: &Chunk, which: Image) -> Option<(Path, f64)> {
        let n = ch.center.map(|v| v as f64);
        // The polynomial spans at least 1e-3 rad: over a smaller range u would
        // drown in rounding.
        let rho = (ch.radius as f64).max(1e-3);
        let c = dot(n, self.view.s_hat).clamp(-1.0, 1.0);
        let phi = c.acos();
        let reach = -self.lens.phi_min;
        if which == Image::Secondary && phi - rho > reach {
            return None;
        }
        // The secondary image ends where its ray grazes the star, at Phi =
        // reach; so does the primary one behind a star too weak to focus.
        // The tables have a gap of up to 1/32 in x there, 1/64 in Phi.
        let ends = which == Image::Secondary && phi + rho >= reach * (1.0 - 1.0 / 50.0);
        // The map goes like 1/Phi near the axis: x = 0 is a singularity at a
        // distance of |u| = Phi/(2 rho). From 10 rho on the polynomial of
        // degree five follows it to 1e-6. Closer in, theta(Phi) itself is
        // smooth on the scale 2 theta_s of its hyperbola. PHI_POLY bounds the stretch of
        // rounding errors in the catalogue positions (6e-8).
        let theta_s = self.lens.theta_s();
        let near = phi < 10.0 * rho && phi - rho > PHI_POLY && phi + rho < 1.0 && !ends && phi.hypot(2.0 * theta_s) > 10.0 * rho;
        if !near && phi < (10.0 * rho).max(PHI_POLY) || which == Image::Primary && phi - rho <= -reach || ends && reach < 2.0 * PHI_POLY {
            return Some((Path::Exact, f64::INFINITY));
        }
        let [a, b, mag] = if ends {
            let k = image_coef(self.lens, phi.min(reach), which).expect("inside the branch");
            [k.a, k.b, k.mag]
        } else {
            self.coef(n, which)?
        };
        let (d, v) = self.view.to_camera(comb(n, a, self.view.s_hat, b));
        // Local stretch of the image: tangential |a|, radial mag/|a|, then the
        // conformal aberration factor 1/D_b. Phi changes by at most a tenth
        // over the chunk, so a factor 1.6 covers the variation; near the axis
        // the stretch is that of the nearest point.
        let stretch = a.abs().max(mag / a.abs()) / d;
        let rad = 1.6 * ch.radius as f64 * stretch * if near { phi / (phi - rho) } else { 1.0 };
        let margin = 5.0 / self.cam.f_px;
        let off = v[2].clamp(-1.0, 1.0).acos();
        if off > self.half_diag + rad + margin {
            return None;
        }
        let fit = |y: [f64; 6]| FIT6.map(|w| (0..6).map(|j| w[j] * y[j]).sum::<f64>() as f32);
        if near {
            let (lo, hi) = (2.0 * (0.5 * (phi - rho)).sin(), 2.0 * (0.5 * (phi + rho)).sin());
            let (w0, h) = (0.5 * (lo + hi), 0.5 * (hi - lo));
            let sgn = if which == Image::Primary { 1.0 } else { -1.0 };
            let y = NODES6.map(|u| {
                let (th, dth) = self.lens.image(sgn * 2.0 * (0.5 * (w0 + h * u)).asin());
                let (s, c) = th.sin_cos();
                [s, c, s * dth]
            });
            let col = |k: usize| fit(std::array::from_fn(|j| y[j][k]));
            let path = Path::Near { w0: w0 as f32, inv_h: (1.0 / h) as f32, sgn: sgn as f32, s: col(0), c: col(1), m: col(2), d: d as f32, ln_d: d.ln() as f32 };
            return Some((path, rad * self.cam.f_px));
        }
        let x_of = |phi: f64| 2.0 * (0.5 * phi).sin().powi(2);
        let (lo, hi) = if ends { (x_of((phi - rho).min(reach - 2e-3)), x_of((phi + rho).min(reach))) } else { (x_of(phi - rho), x_of((phi + rho).min(PI))) };
        let (x0, h) = (0.5 * (lo + hi), 0.5 * (hi - lo));
        let mut y = [[0f64; 6]; 3];
        for j in 0..6 {
            let x = (x0 + h * NODES6[j]).clamp(X_LO, 2.0);
            let k = if ends {
                let k = image_coef(self.lens, (2.0 * (0.5 * x).sqrt().asin()).min(reach), which).expect("inside the branch");
                [k.a, k.b, k.mag]
            } else {
                self.tables.at(x, which)
            };
            if !k[0].is_finite() {
                return Some((Path::Exact, f64::INFINITY));
            }
            (y[0][j], y[1][j], y[2][j]) = (k[0], k[1], k[2]);
        }
        let x_max = if ends { x_of(reach) as f32 } else { f32::MAX };
        let path = Path::Poly { x0: x0 as f32, inv_h: (1.0 / h) as f32, x_max, a: fit(y[0]), b: fit(y[1]), m: fit(y[2]), d: d as f32, ln_d: d.ln() as f32 };
        Some((path, rad * self.cam.f_px))
    }

    /// Transform every star of a chunk.
    #[inline(always)]
    pub fn transform(&self, ch: &Chunk, which: Image, path: &Path, out: &mut Batch) {
        let (s, l) = (ch.start as usize, ch.len as usize);
        assert!(l > 0 && l <= CHUNK, "chunk of {l} stars");
        out.ok = 0;
        let c = F8::splat;
        let poly = |p: &[f32; 6], u: F8| {
            let mut s = c(p[5]);
            for k in (0..5).rev() {
                s = u.mul_add(s, c(p[k]));
            }
            s
        };
        match path {
            Path::Poly { x0, inv_h, x_max, a, b, m, d, ln_d } => self.lanes(s, l, (*d, *ln_d), out, |e2| {
                let x = e2.mul(c(0.5));
                let u = x.sub(c(*x0)).mul(c(*inv_h));
                (poly(a, u), poly(b, u), poly(m, u), x.lt(c(*x_max)))
            }),
            Path::Near { w0, inv_h, sgn, s: ps, c: pc, m, d, ln_d } => self.lanes(s, l, (*d, *ln_d), out, |e2| {
                let w = e2.sqrt();
                let u = w.sub(c(*w0)).mul(c(*inv_h));
                // 1/sin(Phi), sin(Phi) = w sqrt(1 - w^2/4).
                let q = c(1.0).div(w.mul(e2.mul_add(c(-0.25), c(1.0)).sqrt()));
                let a = poly(ps, u).mul(q).mul(c(*sgn));
                let cos = e2.mul_add(c(-0.5), c(1.0));
                (a, poly(pc, u).sub(a.mul(cos)), poly(m, u).mul(q), c(0.0).lt(c(1.0)))
            }),
            Path::Exact => {
                for i in 0..l {
                    let n = [self.cat.x[s + i], self.cat.y[s + i], self.cat.z[s + i]];
                    if let Some((px, py, d, w)) = self.exact(unit(n.map(|v| v as f64)), which) {
                        out.px[i] = px as f32;
                        out.py[i] = py as f32;
                        out.d[i] = d as f32;
                        out.ln_d[i] = d.ln() as f32;
                        out.w[i] = self.cat.amp[s + i] * w as f32;
                        out.ok |= 1 << i;
                    }
                }
            }
        }
    }

    /// Stars s .. s + l, eight at a time. `map` gives (a, b, magnification,
    /// has an image) from |n - s_hat|^2 = 2 (1 - cos Phi).
    #[inline(always)]
    fn lanes(&self, s: usize, l: usize, (dc, ln_dc): (f32, f32), out: &mut Batch, map: impl Fn(F8) -> (F8, F8, F8, F8)) {
        let c = F8::splat;
        // l <= CHUNK, and the columns extend LANES beyond the last star.
        let n = l.div_ceil(LANES);
        let col = |v: &'a [f32]| &v[s..s + n * LANES].as_chunks::<LANES>().0[..n];
        let (xs, ys, zs, amps) = (col(&self.cat.x), col(&self.cat.y), col(&self.cat.z), col(&self.cat.amp));
        let g = c((self.inv_lapse2 / self.view.lapse) as f32);
        let (cx, cy, f) = (c(self.cx), c(self.cy), c(self.f));
        let zero = c(0.0);
        let pinhole = self.cam.projection == Projection::Pinhole;
        for k in 0..n {
            let (x, y, z) = (F8::load(&xs[k]), F8::load(&ys[k]), F8::load(&zs[k]));
            // 1 - cos(Phi) = |n - s|^2/2, without cancellation.
            let e = (x.sub(c(self.s[0])), y.sub(c(self.s[1])), z.sub(c(self.s[2])));
            let (pa, pb, pm, seen) = map(e.0.mul_add(e.0, e.1.mul_add(e.1, e.2.mul(e.2))));
            let lin = |k: usize| {
                let q = &self.rows[k];
                let t = x.mul_add(c(q[1]), y.mul_add(c(q[2]), z.mul(c(q[3]))));
                pa.mul_add(t, pb.mul_add(c(self.rs[k]), c(q[0])))
            };
            let (d, u, v, w) = (lin(0), lin(1), lin(2), lin(3));
            let (q, ok) = if pinhole {
                (f.div(w), zero.lt(w).and(seen))
            } else {
                let r = u.mul_add(u, v.mul(v)).sqrt();
                // On the optical axis the angle over its sine is one.
                let on = zero.lt(r);
                (on.select(f.mul(atan2_pos(r, w)).div(on.select(r, c(1.0))), f), seen)
            };
            let o = k * LANES;
            let at = |v: &'_ mut [f32; CHUNK], x: F8| x.store((&mut v[o..o + LANES]).try_into().unwrap());
            at(&mut out.px, u.mul_add(q, cx));
            at(&mut out.py, zero.sub(v).mul_add(q, cy));
            at(&mut out.d, d);
            at(&mut out.ln_d, ln_near(d, dc, ln_dc));
            at(&mut out.w, F8::load(&amps[k]).mul(pm).mul(d).mul(g));
            out.ok |= (ok.bits() as u64) << o;
        }
        if l < CHUNK {
            out.ok &= (1 << l) - 1;
        }
    }
}
