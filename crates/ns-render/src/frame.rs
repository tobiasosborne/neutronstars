//! Frame assembly: tiles, compositing, and the frame report.
//!
//! Work is cut into tiles whose content depends only on the scene, never on
//! which thread runs them, and every sum runs in a fixed order, so frames are
//! bit-identical for any thread count.

use crate::camera::{Camera, View};
use crate::diffuse::DiffuseSky;
use crate::disc::*;
use crate::lens::{BitTable, LensTable};
use crate::math::*;
use crate::optics::*;
use crate::psf::{self, TAPS};
use crate::simd::*;
use crate::spectra::ShiftTable;
use crate::stars::*;
use crate::surface::SurfaceRadiance;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

pub const TILE_W: usize = 128;
pub const TILE_H: usize = 48;
/// Half the support of the core PSF.
const REACH: f32 = 0.5 * TAPS as f32;
/// Apron of the point-source buffer: footprints overhang without clipping.
const PAD: usize = 4;
/// Stellar fluxes near 1e-27 erg s^-1 cm^-2 Hz^-1 times PSF tails leave the
/// normal range of f32, where arithmetic is a hundred times slower and loses
/// digits. Point sources are summed in units of 2^-64, an exact factor.
const FLUX_SCALE: f32 = (1u128 << 64) as f32;
/// Chunks whose image radius is below this many pixels are deposited once. The
/// flux and the centroid are exact; the image is at most this much sharper.
const MERGE_PX: f64 = 0.05;
/// Largest negative sum of the diffuse components that counts as truncation of
/// their basis, relative to the sum of the terms' magnitudes.
const DIFFUSE_DIP_MAX: f32 = 1e-2;
/// Star pixels at least this far inside the limb take the PSF from samples at
/// pixel centres; nearer ones integrate half-pixel cells in closed form.
const SMOOTH_PX: f64 = 4.5;
/// The half-pixel cells of the PSF reach 1.5 px along each axis, 2.12 px in all.
const PSF_REACH: f64 = 2.2;
/// Diffuse light is evaluated at the corners of blocks of this many pixels.
pub const BLOCK: usize = 8;

pub struct Scene<'a> {
    pub optics: &'a dyn Optics,
    pub surface: &'a dyn SurfaceRadiance,
    pub stars: Option<&'a PointCatalogue>,
    pub diffuse: Option<&'a dyn DiffuseSky>,
    pub pose: StarPose,
    pub disc_grid: DiscGrid,
}

/// A finished tile. `i[(y*w + x)*nb + b]`; `quv[((y*w + x)*3 + s)*nb + b]`.
pub struct Tile<'a> {
    pub x0: usize,
    pub y0: usize,
    pub w: usize,
    pub h: usize,
    pub nb: usize,
    pub i: &'a [f32],
    pub quv: Option<&'a [f32]>,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct FrameReport {
    /// Limb radius of the star in pixels.
    pub star_radius_px: f64,
    /// "cloud" (point-like, deposited through the PSF) or "raster".
    pub star_mode: String,
    pub star_polarised: bool,
    /// Reference flux of the star per band, erg s^-1 cm^-2 Hz^-1 at the camera.
    pub star_flux: Vec<f64>,
    /// Sum of pixel * Omega_pix over the image of the star alone, per band.
    pub star_flux_image: Vec<f64>,
    /// Relative flux error of the interpolated surface grid against the model.
    pub disc_grid_residual: f64,
    /// Images of catalogue stars in the frame, and how many of them were
    /// deposited through the summed spectrum of a chunk below `MERGE_PX`.
    pub sources_drawn: u64,
    pub sources_merged: u64,
    /// Diffuse ray values (per band) that came out negative and were set to
    /// zero, and the largest of them relative to the sum of its terms.
    pub diffuse_negatives: (u64, f64),
    /// Largest residual of the lens interpolant, rad.
    pub lens_residual_rad: f64,
    /// Range of nu_cam/nu_static over the image.
    pub doppler_range: (f64, f64),
}

/// Rectangular block of Q, U, V; zero outside.
#[derive(Clone, Debug, PartialEq)]
pub struct Patch {
    pub x0: usize,
    pub y0: usize,
    pub w: usize,
    pub h: usize,
    /// `[((y*w + x)*3 + s)*nb + b]`, s = 0, 1, 2 for Q, U, V.
    pub v: Vec<f32>,
}

#[derive(Clone, Debug)]
pub struct Frame {
    pub width: usize,
    pub height: usize,
    pub nu: Vec<f64>,
    pub i: Vec<f32>,
    pub quv: Option<Patch>,
    pub report: FrameReport,
}

impl Frame {
    /// Copy band `p` as a row-major plane, row 0 at the top.
    pub fn plane(&self, p: usize) -> Vec<f32> {
        let nb = self.nu.len();
        assert!(p < nb, "band {p} of {nb}");
        self.i.par_iter().skip(p).step_by(nb).copied().collect()
    }
}

struct Vis {
    chunk: u32,
    which: Image,
    kind: Kind,
}
enum Kind {
    Stars(Path),
    /// Pixel position of a merged chunk, or of a star that took the exact map;
    /// `chunk` indexes its spectrum.
    Point(f32, f32),
}

struct Ctx<'a, const NB: usize> {
    cam: &'a Camera,
    view: View,
    nb: usize,
    lens: LensTable,
    disc: DiscImage<NB>,
    forms: RowForms,
    disc_box: Option<(f64, f64, f64, f64)>,
    /// Cloud points in pixels, and `nc` fluxes each.
    cloud: Option<(Vec<(f64, f64)>, Vec<f64>)>,
    diffuse: Option<(&'a dyn DiffuseSky, ShiftTable<NB>, BitTable<3>)>,
    stars: Option<(&'a PointCatalogue, ShiftTable<NB>, ImageTables)>,
}

struct Buf<const NB: usize> {
    pts: Vec<[f32; NB]>,
    out: Vec<[f32; NB]>,
    /// NS blocks per pixel.
    star: Vec<[f32; NB]>,
    raster: Vec<[f32; NB]>,
    rows: Vec<[f32; NB]>,
    r2: Vec<f32>,
    /// Pixels where a temperature map bends.
    sharp: Vec<bool>,
    /// Half-pixel cells of the star's edge, valid where `stamp` == `epoch`.
    cells: Vec<[f32; NB]>,
    stamp: Vec<u32>,
    epoch: u32,
    /// The same cells holding the sky that the star leaves open.
    sky_cells: Vec<[f32; NB]>,
    sky_stamp: Vec<u32>,
    nodes: Vec<[f32; NB]>,
    hidden: Vec<bool>,
    weights: Vec<f32>,
    quv: Vec<f32>,
    pack: Vec<f32>,
    batch: Batch,
    prints: psf::Footprints<CHUNK>,
    geom: Box<RowGeom>,
}

impl<const NB: usize> Buf<NB> {
    fn new() -> Self {
        Buf {
            pts: vec![], out: vec![], star: vec![], raster: vec![], rows: vec![], r2: vec![], sharp: vec![], cells: vec![], stamp: vec![], epoch: 0, sky_cells: vec![], sky_stamp: vec![], nodes: vec![],
            hidden: vec![], weights: vec![], quv: vec![], pack: vec![], batch: Batch::default(), prints: Default::default(),
            geom: Box::new(RowGeom { r2: [0.0; ROW], t: [0.0; ROW], az: [0.0; ROW], x: [0.0; ROW], y: [0.0; ROW], e: [0.0; ROW] }),
        }
    }
}

/// Resize without clearing: every user overwrites the content.
fn size<const NB: usize>(v: &mut Vec<[f32; NB]>, n: usize) -> &mut [[f32; NB]] {
    if v.len() < n {
        v.resize(n, [0.0; NB]);
    }
    &mut v[..n]
}

#[derive(Default)]
struct TileStats {
    star: Vec<f64>,
    negative: (u64, f32),
}

/// Render one frame into memory.
pub fn render_frame(scene: &Scene, cam: &Camera, tau_s: f64, nu: &[f64]) -> Frame {
    let nb = nu.len();
    let (w, h) = (cam.width, cam.height);
    let mut i = vec![0f32; w * h * nb];
    struct Ptr(*mut f32);
    unsafe impl Sync for Ptr {}
    let p = Ptr(i.as_mut_ptr());
    let patches = std::sync::Mutex::new(Vec::new());
    let report = render_tiles(scene, cam, tau_s, nu, &|t: &Tile| {
        let p = &p;
        for y in 0..t.h {
            // Safety: tiles are disjoint rectangles inside the image.
            unsafe {
                let dst = p.0.add(((t.y0 + y) * w + t.x0) * nb);
                std::ptr::copy_nonoverlapping(t.i[y * t.w * nb..].as_ptr(), dst, t.w * nb);
            }
        }
        if let Some(q) = t.quv {
            patches.lock().unwrap().push((t.x0, t.y0, t.w, t.h, q.to_vec()));
        }
    });
    let patches = patches.into_inner().unwrap();
    let quv = (!patches.is_empty()).then(|| {
        let x0 = patches.iter().map(|p| p.0).min().unwrap();
        let y0 = patches.iter().map(|p| p.1).min().unwrap();
        let pw = patches.iter().map(|p| p.0 + p.2).max().unwrap() - x0;
        let ph = patches.iter().map(|p| p.1 + p.3).max().unwrap() - y0;
        let mut v = vec![0f32; pw * ph * 3 * nb];
        for (tx, ty, tw, th, q) in &patches {
            for y in 0..*th {
                let d = ((ty + y - y0) * pw + tx - x0) * 3 * nb;
                v[d..d + tw * 3 * nb].copy_from_slice(&q[y * tw * 3 * nb..][..tw * 3 * nb]);
            }
        }
        Patch { x0, y0, w: pw, h: ph, v }
    });
    Frame { width: w, height: h, nu: nu.to_vec(), i, quv, report }
}

/// Render one frame, handing finished tiles to `sink` (called concurrently, in
/// no particular order).
pub fn render_tiles(scene: &Scene, cam: &Camera, tau_s: f64, nu: &[f64], sink: &(dyn Fn(&Tile) + Sync)) -> FrameReport {
    assert!(!nu.is_empty() && nu.iter().all(|v| *v > 0.0 && v.is_finite()), "bad frequency list {nu:?}");
    if nu.len() <= 4 {
        return run::<4>(scene, cam, tau_s, nu, sink);
    }
    match nu.len().div_ceil(8) {
        1 => run::<8>(scene, cam, tau_s, nu, sink),
        2 => run::<16>(scene, cam, tau_s, nu, sink),
        3 => run::<24>(scene, cam, tau_s, nu, sink),
        4 => run::<32>(scene, cam, tau_s, nu, sink),
        5..=8 => run::<64>(scene, cam, tau_s, nu, sink),
        _ => panic!("at most 64 spectral bands per pass, got {}", nu.len()),
    }
}

fn run<const NB: usize>(scene: &Scene, cam: &Camera, tau_s: f64, nu_in: &[f64], sink: &(dyn Fn(&Tile) + Sync)) -> FrameReport {
    let nb = nu_in.len();
    let nu: [f64; NB] = std::array::from_fn(|b| nu_in[b.min(nb - 1)]);
    let ev = scene.optics.event(tau_s);
    let view = View::new(cam, &ev);
    let radial = scene.optics.lens(ev.r_cm);
    let lens = LensTable::new(&*radial);
    assert!(
        scene.stars.is_none() || lens.phi_min > -std::f64::consts::PI,
        "the star is so compact that light comes {:.3} rad round it, more than half a turn: stars have a third image, which is not drawn",
        -lens.phi_min
    );
    let (disc, cloud) =
        DiscImage::<NB>::new(cam, &view, &ev, scene.optics, &*radial, &lens, scene.surface, &scene.pose, &nu, scene.disc_grid);
    let cloud = cloud.map(|c| {
        // Directions the projection cannot show are placed far off the image.
        (c.dirs.iter().map(|n| cam.project(*n).unwrap_or((-1e6, -1e6))).collect::<Vec<_>>(), c.flux)
    });
    let doppler = doppler_range(cam, &view);
    let ctx = Ctx::<NB> {
        cam,
        view,
        nb,
        forms: RowForms::new(&disc.geom, &view),
        disc_box: disc_box(cam, &disc.geom),
        cloud,
        diffuse: scene.diffuse.map(|d| (d, ShiftTable::new(d.components(), &nu, view.lapse, doppler), sky_table(&lens))),
        stars: scene.stars.map(|s| (s, ShiftTable::new(&s.library, &nu, view.lapse, doppler), ImageTables::new(&lens))),
        disc,
        lens,
    };
    let (tw, th) = (cam.width.div_ceil(TILE_W), cam.height.div_ceil(TILE_H));
    let bins = bin_stars(&ctx, tw, th);
    // Scratch buffers, as many as tiles are ever in work at once. (`map_init`
    // would make a new one for every tile.)
    let pool = std::sync::Mutex::new(Vec::<Buf<NB>>::new());
    let stats: Vec<TileStats> = (0..tw * th)
        .into_par_iter()
        .with_max_len(1)
        .map(|t| {
            let mut buf = pool.lock().unwrap().pop().unwrap_or_else(Buf::new);
            let s = tile(&ctx, &bins.jobs, bins.lists.of(t), t % tw, t / tw, &mut buf, sink);
            pool.lock().unwrap().push(buf);
            s
        })
        .collect();
    let mut img = vec![0.0; ctx.disc.nc];
    for s in &stats {
        for (a, b) in img.iter_mut().zip(&s.star) {
            *a += b;
        }
    }
    // Drop the padding bands.
    let trim = |v: &[f64]| v.chunks_exact(NB).flat_map(|b| b[..nb].to_vec()).collect::<Vec<f64>>();
    FrameReport {
        star_radius_px: ctx.disc.geom.radius_px,
        star_mode: if ctx.cloud.is_some() { "cloud" } else { "raster" }.into(),
        star_polarised: ctx.disc.polarised,
        star_flux: trim(&ctx.disc.flux),
        star_flux_image: trim(&img),
        disc_grid_residual: ctx.disc.grid_residual,
        sources_drawn: bins.jobs.iter().map(|j| j.drawn).sum(),
        sources_merged: bins.jobs.iter().map(|j| j.merged).sum(),
        diffuse_negatives: stats.iter().fold((0, 0.0), |a, s| (a.0 + s.negative.0, f64::max(a.1, s.negative.1 as f64))),
        lens_residual_rad: ctx.lens.residual,
        doppler_range: doppler,
    }
}

/// Bounds of D_b = nu_cam/nu_static over the image plus the source apron.
/// D_b = 1/(gamma (1 - beta.N')) depends only on the angle to the velocity, so
/// the extremes lie on the border or at the velocity poles.
fn doppler_range(cam: &Camera, view: &View) -> (f64, f64) {
    let (mut lo, mut hi) = (f64::INFINITY, 0.0f64);
    let mut take = |n: V3| {
        let d = view.to_static(n).0;
        lo = lo.min(d);
        hi = hi.max(d);
    };
    let (w, h, m) = (cam.width as f64, cam.height as f64, PAD as f64);
    for k in 0..=256 {
        let t = k as f64 / 256.0;
        let (x, y) = (-m + t * (w + 2.0 * m), -m + t * (h + 2.0 * m));
        for (x, y) in [(x, -m), (x, h + m), (-m, y), (w + m, y)] {
            take(cam.ray(x, y));
        }
    }
    let b = view.boost.beta;
    if norm(b) > 0.0 {
        for s in [1.0, -1.0] {
            let v = scale(b, s / norm(b));
            let c = [dot(v, view.triad[0]), dot(v, view.triad[1]), dot(v, view.triad[2])];
            if let Some((x, y)) = cam.project(c) {
                if x > -m && x < w + m && y > -m && y < h + m {
                    take(c);
                }
            }
        }
    }
    // Sampling the border at 1/256 leaves a second-order gap.
    let pad = 1e-3 * hi;
    (lo - pad, hi + pad)
}

/// What each tile has to draw: `job << 16 | index` into `Bins::jobs`.
struct Lists {
    start: Vec<u32>,
    items: Vec<u32>,
}
impl Lists {
    fn of(&self, t: usize) -> &[u32] {
        &self.items[self.start[t] as usize..self.start[t + 1] as usize]
    }
}

/// Visible images of a run of `JOB` chunks: at most 2 * JOB * CHUNK < 2^16.
struct Job<const NB: usize> {
    vis: Vec<Vis>,
    /// (tile, index in `vis`)
    tiles: Vec<(u32, u32)>,
    drawn: u64,
    merged: u64,
    /// Fluxes of the `Kind::Point`s, in units of 1/FLUX_SCALE.
    spec: Vec<[f32; NB]>,
}
const JOB: usize = 8 * GROUP;
const _: () = assert!(2 * JOB * CHUNK < 1 << 16);

struct Bins<const NB: usize> {
    jobs: Vec<Job<NB>>,
    lists: Lists,
}

/// Classify every chunk for both images and list the tiles it touches.
fn bin_stars<const NB: usize>(ctx: &Ctx<NB>, tw: usize, th: usize) -> Bins<NB> {
    let Some((cat, shift, tables)) = &ctx.stars else {
        return Bins { jobs: vec![], lists: Lists { start: vec![0; tw * th + 1], items: vec![] } };
    };
    let sx = StarXform::new(cat, &ctx.lens, tables, &ctx.view, ctx.cam);
    let (w, h) = (ctx.cam.width as f32, ctx.cam.height as f32);
    let jobs: Vec<Job<NB>> = cat
        .chunks
        .par_chunks(JOB)
        .enumerate()
        .map_init(Batch::default, |batch, (j, chunks)| {
            let mut o = Job { vis: vec![], tiles: vec![], drawn: 0, merged: 0, spec: vec![] };
            let push = |tiles: &mut Vec<(u32, u32)>, v: usize, (x0, x1, y0, y1): (f32, f32, f32, f32)| {
                let m = REACH;
                let t = |v: f32, n: usize, size: usize| ((v / size as f32).floor().max(0.0) as usize).min(n - 1);
                for ty in t(y0 - m, th, TILE_H)..=t(y1 + m, th, TILE_H) {
                    for tx in t(x0 - m, tw, TILE_W)..=t(x1 + m, tw, TILE_W) {
                        tiles.push(((ty * tw + tx) as u32, v as u32));
                    }
                }
            };
            let mut hidden = [false; 2];
            for (k, ch) in chunks.iter().enumerate() {
                if k % GROUP == 0 {
                    let g = &cat.groups[(j * JOB + k) / GROUP];
                    hidden = [sx.group_hidden(g, Image::Primary), sx.group_hidden(g, Image::Secondary)];
                }
                for which in [Image::Primary, Image::Secondary] {
                    if hidden[(which == Image::Secondary) as usize] {
                        continue;
                    }
                    let Some((path, rad)) = sx.classify(ch, which) else { continue };
                    let id = (j * JOB + k) as u32;
                    sx.transform(ch, which, &path, batch);
                    let (hit, (x0, x1, y0, y1)) = batch.inside((-REACH, w + REACH, -REACH, h + REACH));
                    let n = hit.count_ones() as u64;
                    if n > 1 && rad < MERGE_PX {
                        // Every image of the chunk lies within 2 rad pixels.
                        let (mut m, mut f) = ([0f64; 3], [0f32; NB]);
                        let spec = &cat.spec[ch.start as usize..][..ch.len as usize];
                        for i in bits(batch.ok) {
                            let wt = batch.w[i];
                            m = [m[0] + wt as f64, m[1] + wt as f64 * batch.px[i] as f64, m[2] + wt as f64 * batch.py[i] as f64];
                            axpy(&mut f, &shift.at(spec[i] as usize, batch.d[i], batch.ln_d[i]), wt * FLUX_SCALE);
                        }
                        if m[0] > 0.0 {
                            let (x, y) = ((m[1] / m[0]) as f32, (m[2] / m[0]) as f32);
                            if x > -REACH && y > -REACH && x < w + REACH && y < h + REACH {
                                push(&mut o.tiles, o.vis.len(), (x, x, y, y));
                                o.vis.push(Vis { chunk: o.spec.len() as u32, which, kind: Kind::Point(x, y) });
                                o.spec.push(f);
                            }
                        }
                        o.drawn += n;
                        o.merged += n;
                    } else if n > 0 && matches!(path, Path::Exact) {
                        // Next to the lens axis a chunk is torn into arcs
                        // across many tiles. Its stars go one by one.
                        for i in bits(hit) {
                            let s = shift.at(cat.spec[ch.start as usize + i] as usize, batch.d[i], batch.ln_d[i]);
                            let (x, y) = (batch.px[i], batch.py[i]);
                            push(&mut o.tiles, o.vis.len(), (x, x, y, y));
                            o.vis.push(Vis { chunk: o.spec.len() as u32, which, kind: Kind::Point(x, y) });
                            o.spec.push(scaled(&s, batch.w[i] * FLUX_SCALE));
                        }
                        o.drawn += n;
                    } else if n > 0 {
                        push(&mut o.tiles, o.vis.len(), (x0, x1, y0, y1));
                        o.vis.push(Vis { chunk: id, which, kind: Kind::Stars(path) });
                        o.drawn += n;
                    }
                }
            }
            o
        })
        .collect();
    // Lists per tile, in catalogue order. Only the lists are merged, never the
    // entries: this part runs on one thread.
    assert!(jobs.len() <= 1 << 16, "{} jobs of {JOB} chunks do not fit the tile lists", jobs.len());
    let mut start = vec![0u32; tw * th + 1];
    for t in jobs.iter().flat_map(|o| &o.tiles) {
        start[t.0 as usize + 1] += 1;
    }
    for t in 0..tw * th {
        start[t + 1] += start[t];
    }
    let mut items = vec![0u32; start[tw * th] as usize];
    let mut next = start.clone();
    for (j, o) in jobs.iter().enumerate() {
        for (t, v) in &o.tiles {
            assert!(*v < 1 << 16);
            items[next[*t as usize] as usize] = (j as u32) << 16 | v;
            next[*t as usize] += 1;
        }
    }
    Bins { lists: Lists { start, items }, jobs }
}

/// Positions of the set bits, lowest first.
#[inline(always)]
fn bits(mut m: u64) -> impl Iterator<Item = usize> {
    std::iter::from_fn(move || {
        let i = m.trailing_zeros() as usize;
        m &= m.wrapping_sub(1);
        (i < 64).then_some(i)
    })
}

/// Add `v` to the padded tile buffer through the PSF: first pixel of the
/// footprint in tile coordinates, column `i` of the weights.
#[inline(always)]
fn add_footprint<const NB: usize, const N: usize>(
    pts: &mut [[f32; NB]], stride: usize, (ix, iy): (i32, i32), wx: &[[f32; N]; TAPS], wy: &[[f32; N]; TAPS], i: usize, v: &[f32; NB],
) {
    // The caller has checked -2 < x < w + 2, so the footprint fits the apron.
    let base = (iy + PAD as i32) as usize * stride + (ix + PAD as i32) as usize;
    let block = &mut pts[base..base + (TAPS - 1) * stride + TAPS];
    if NB == 4 {
        // Two pixels per register.
        let v = lane(v, 0).twice();
        let w = [F8::halves(wx[0][i], wx[1][i]), F8::halves(wx[2][i], wx[3][i])];
        for r in 0..TAPS {
            let vr = v.mul(F8::splat(wy[r][i]));
            let row: &mut [f32; 16] = (&mut block[r * stride..r * stride + TAPS].as_flattened_mut()[..16]).try_into().unwrap();
            for c in 0..2 {
                let o = vr.mul_add(w[c], lane(row, c));
                put(row, c, o);
            }
        }
        return;
    }
    for c in 0..groups::<NB>() {
        let v = lane(v, c);
        for r in 0..TAPS {
            let vr = v.mul(F8::splat(wy[r][i]));
            let row = &mut block[r * stride..r * stride + TAPS];
            for t in 0..TAPS {
                let p = vr.mul_add(F8::splat(wx[t][i]), lane(&row[t], c));
                put(&mut row[t], c, p);
            }
        }
    }
}

fn tile<const NB: usize>(ctx: &Ctx<NB>, jobs: &[Job<NB>], list: &[u32], tx: usize, ty: usize, buf: &mut Buf<NB>, sink: &(dyn Fn(&Tile) + Sync)) -> TileStats {
    let cam = ctx.cam;
    let (x0, y0) = (tx * TILE_W, ty * TILE_H);
    let (w, h) = (TILE_W.min(cam.width - x0), TILE_H.min(cam.height - y0));
    let nb = ctx.nb;
    let mut stats = TileStats::default();

    // 1. Point sources: flux through the PSF, then divided by Omega_pix.
    if list.is_empty() {
        size(&mut buf.out, w * h).as_flattened_mut().fill(0.0);
    } else {
        points_tile(ctx, jobs, list, x0, y0, w, h, buf);
    }
    // 2. Diffuse light behind the star.
    if ctx.diffuse.is_some() {
        stats.negative = diffuse_tile(ctx, x0, y0, w, h, buf);
    }
    // 3. The star itself.
    let ns = ctx.disc.nc / NB;
    let has_star = match (&ctx.cloud, ns) {
        (Some(cloud), _) => cloud_tile(ctx, cloud, x0, y0, w, h, &mut buf.star),
        (None, 1) => raster_tile::<NB, 1>(ctx, x0, y0, w, h, buf),
        (None, _) => raster_tile::<NB, 4>(ctx, x0, y0, w, h, buf),
    };
    if has_star {
        let mut sum = vec![[0f64; NB]; ns];
        let mut om = [0f32; TILE_W];
        for y in 0..h {
            cam.inv_omega_row(x0, y0 + y, &mut om[..w]);
            om[..w].iter_mut().for_each(|v| *v = 1.0 / *v);
            for (s, sum) in sum.iter_mut().enumerate() {
                let mut line = [0f32; NB];
                for x in 0..w {
                    axpy(&mut line, &buf.star[(y * w + x) * ns + s], om[x]);
                }
                sum.iter_mut().zip(line).for_each(|(s, v)| *s += v as f64);
            }
            for x in 0..w {
                axpy(&mut buf.out[y * w + x], &buf.star[(y * w + x) * ns], 1.0);
            }
        }
        stats.star = sum.concat();
    }
    let polarised = has_star && ns == 4;
    if polarised {
        buf.quv.clear();
        for p in buf.star[..w * h * ns].chunks_exact(ns) {
            for s in 1..4 {
                buf.quv.extend_from_slice(&p[s][..nb]);
            }
        }
    }
    let i: &[f32] = if nb == NB {
        buf.out[..w * h].as_flattened()
    } else {
        buf.pack.clear();
        for p in &buf.out[..w * h] {
            buf.pack.extend_from_slice(&p[..nb]);
        }
        &buf.pack
    };
    let (lo, finite) = survey(i);
    if lo < 0.0 || !finite {
        let k = i.iter().position(|v| *v < 0.0 || !v.is_finite()).unwrap();
        panic!("radiance {:e} at pixel {:?}, band {}", i[k], (x0 + k / nb % w, y0 + k / nb / w), k % nb);
    }
    if polarised && !survey(&buf.quv).1 {
        panic!("non-finite Q, U or V in tile ({x0}, {y0})");
    }
    sink(&Tile { x0, y0, w, h, nb, i, quv: polarised.then_some(&buf.quv[..]) });
    stats
}

#[allow(clippy::too_many_arguments)]
#[inline(never)]
fn points_tile<const NB: usize>(ctx: &Ctx<NB>, jobs: &[Job<NB>], list: &[u32], x0: usize, y0: usize, w: usize, h: usize, buf: &mut Buf<NB>) {
    let (cat, shift, tables) = ctx.stars.as_ref().unwrap();
    let sx = StarXform::new(cat, &ctx.lens, tables, &ctx.view, ctx.cam);
    let stride = w + 2 * PAD;
    let pts = size(&mut buf.pts, stride * (h + 2 * PAD));
    pts.as_flattened_mut().fill(0.0);
    let (ox, oy) = (x0 as f32, y0 as f32);
    let (xm, ym) = (w as f32 + REACH, h as f32 + REACH);
    for &vi in list {
        let job = &jobs[(vi >> 16) as usize];
        let v = &job.vis[(vi & 0xffff) as usize];
        let path = match &v.kind {
            Kind::Point(px, py) => {
                let ((ix, wx), (iy, wy)) = (psf::weights(px - ox), psf::weights(py - oy));
                add_footprint(pts, stride, (ix, iy), &wx.map(|w| [w]), &wy.map(|w| [w]), 0, &job.spec[v.chunk as usize]);
                continue;
            }
            Kind::Stars(path) => path,
        };
        let ch = &cat.chunks[v.chunk as usize];
        let batch = &mut buf.batch;
        sx.transform(ch, v.which, path, batch);
        let (hit, _) = batch.inside((ox - REACH, ox + xm, oy - REACH, oy + ym));
        let spec = &cat.spec[ch.start as usize..][..ch.len as usize];
        buf.prints.fill(&batch.px, &batch.py, (ox, oy), ch.len as usize);
        let p = &buf.prints;
        for i in bits(hit) {
            let s = shift.at(spec[i] as usize, batch.d[i], batch.ln_d[i]);
            let s = scaled(&s, batch.w[i] * FLUX_SCALE);
            add_footprint(pts, stride, (p.ix[i], p.iy[i]), &p.wx, &p.wy, i, &s);
        }
    }
    // Divide by the solid angle and close up the rows in place: every pixel
    // moves towards the start of the buffer.
    let mut inv = [0f32; TILE_W];
    for y in 0..h {
        ctx.cam.inv_omega_row(x0, y0 + y, &mut inv[..w]);
        let (from, to) = ((y + PAD) * stride + PAD, y * w);
        let (done, rest) = pts.split_at_mut(from);
        for ((o, v), k) in done[to..to + w].iter_mut().zip(&rest[..w]).zip(&inv[..w]) {
            *o = scaled(v, k * (1.0 / FLUX_SCALE));
        }
    }
    std::mem::swap(&mut buf.pts, &mut buf.out);
}

/// Coefficients (a, b) of the asymptotic direction a m + b s_hat of a ray seen
/// at m, and dPhi/dtheta, against x = 1 - cos(theta), for theta outside the limb.
fn sky_table(lens: &LensTable) -> BitTable<3> {
    let tl = lens.theta_limb;
    BitTable::new(2.0 * (0.5 * tl).sin().powi(2) * (1.0 - 1e-12), |x| {
        let th = 2.0 * (0.5 * x).sqrt().min(1.0).asin();
        (th >= tl * (1.0 - 1e-11)).then(|| sky_coef(lens, th.max(tl)))
    })
}

fn sky_coef(lens: &LensTable, th: f64) -> [f64; 3] {
    let (phi, d) = lens.sky_angle_d(th);
    let a = if std::f64::consts::PI - th < 1e-6 { d } else { phi.sin() / th.sin() };
    [a, phi.cos() - a * th.cos(), d]
}

/// Diffuse radiance: exact rays at block corners, bilinear inside. In blocks
/// near the limb every pixel has its own ray, and where the core PSF reaches
/// the star the sky comes through it as the star does: over the same half-pixel
/// cells, each with the share of its area that the star leaves open. The two
/// shares of a cell add up to one, so a star in equilibrium with the sky is
/// invisible.
#[inline(never)]
fn diffuse_tile<const NB: usize>(ctx: &Ctx<NB>, x0: usize, y0: usize, w: usize, h: usize, buf: &mut Buf<NB>) -> (u64, f32) {
    let (sky, shift, table) = ctx.diffuse.as_ref().unwrap();
    let nc = shift.n_spec;
    let wt = &mut buf.weights;
    wt.resize(nc, 0.0);
    let x_l = 2.0 * (0.5 * ctx.lens.theta_limb).sin().powi(2);
    let pix = 1.0 / ctx.cam.f_px;
    let mut neg = (0u64, 0f32);
    // None inside the star's limb. `clip` moves the ray to the limb instead,
    // for cells whose centre is covered: a shift below half a pixel.
    let mut ray = |x: f64, y: f64, px: f64, clip: bool| -> Option<[f32; NB]> {
        let (d, m) = ctx.view.to_static(ctx.cam.ray(x, y));
        let s = ctx.view.s_hat;
        let e = [m[0] - s[0], m[1] - s[1], m[2] - s[2]];
        let x = 0.5 * dot(e, e);
        let (m, [a, b, dr]) = if x < x_l {
            if !clip {
                return None;
            }
            let (st, ct) = ctx.lens.theta_limb.sin_cos();
            let p = comb(m, 1.0, s, -dot(m, s));
            (comb(p, st / norm(p), s, ct), sky_coef(&ctx.lens, ctx.lens.theta_limb))
        } else {
            let k = table.at(x.min(2.0));
            (m, if k[0].is_finite() { k } else { sky_coef(&ctx.lens, 2.0 * (0.5 * x).sqrt().asin()) })
        };
        // `px` pixels here cover this angle at infinity: the lens stretches the
        // sky by |a| across and dPhi/dtheta along the radius, the boost by D_b.
        sky.weights(comb(m, a, s, b), px * pix * d * a.abs().max(dr), wt);
        // I_cam(nu) = D_tot^3 I_inf(nu/D_tot).
        let dt = (d / ctx.view.lapse) as f32;
        let (d3, ln_d) = (dt * dt * dt, d.ln() as f32);
        let mut o = scaled(&shift.mix(wt, d as f32, ln_d), d3);
        // Components may be negative, light not. A small negative sum is the
        // rounding or truncation of the basis: it becomes zero and is reported.
        for b in 0..NB {
            if o[b] < 0.0 {
                let size: f32 = wt.iter().enumerate().map(|(c, w)| (w * d3 * shift.at(c, d as f32, ln_d)[b]).abs()).sum();
                let dip = -o[b] / size;
                assert!(dip < DIFFUSE_DIP_MAX, "diffuse light is negative: {:e} in band {b}, {dip:e} of its terms", o[b]);
                neg.0 += 1;
                neg.1 = neg.1.max(dip);
                o[b] = 0.0;
            }
        }
        Some(o)
    };
    let (bw, bh) = (w.div_ceil(BLOCK), h.div_ceil(BLOCK));
    buf.nodes.clear();
    buf.hidden.clear();
    for j in 0..=bh {
        for i in 0..=bw {
            let v = ray((x0 + i * BLOCK) as f64, (y0 + j * BLOCK) as f64, BLOCK as f64, false);
            buf.hidden.push(v.is_none());
            buf.nodes.push(v.unwrap_or([0.0; NB]));
        }
    }
    let g = &ctx.disc.geom;
    let at = |x: f64, y: f64| g.plane(ctx.cam.ray(x0 as f64 + x, y0 as f64 + y));
    let (cw, ch) = (2 * w + 4, 2 * h + 4);
    let cells = size(&mut buf.sky_cells, cw * ch);
    buf.sky_stamp.resize(buf.sky_stamp.len().max(cw * ch), 0);
    buf.epoch += 1;
    let epoch = buf.epoch;
    let out = &mut buf.out;
    let touches = ctx.disc_box.is_none_or(|(a, b, c, d)| (x0 as f64) < b && (x0 + w) as f64 > a && (y0 as f64) < d && (y0 + h) as f64 > c);
    for by in 0..bh {
        for bx in 0..bw {
            let k = by * (bw + 1) + bx;
            let hid = [k, k + 1, k + bw + 1, k + bw + 2].map(|k| buf.hidden[k]);
            let (px, py) = (bx * BLOCK, by * BLOCK);
            // Distance of the block's centre from the limb, in plane units,
            // and its half diagonal (5.7 px) with 1.6 times the room: the PSF
            // reaches 2.1 px.
            let (gap, reach) = {
                let (x, y, b) = (px as f64, py as f64, BLOCK as f64);
                match (at(x + 0.5 * b, y + 0.5 * b), at(x, y), at(x + b, y)) {
                    (Some(m), Some(p), Some(q)) if touches => (m.0.hypot(m.1) - 1.0, 1.6 * (m.0 - p.0).hypot(m.1 - p.1).max((m.0 - q.0).hypot(m.1 - q.1))),
                    _ => (f64::INFINITY, 0.0),
                }
            };
            // The limb is a convex curve: four corners inside it mean the
            // whole block is hidden.
            if hid.iter().all(|v| *v) && gap < -reach {
                continue;
            }
            let near = hid.iter().any(|v| *v) || gap < reach;
            if !near {
                let (a, b, c, d) = (&buf.nodes[k], &buf.nodes[k + 1], &buf.nodes[k + bw + 1], &buf.nodes[k + bw + 2]);
                for y in 0..BLOCK.min(h - py) {
                    let fy = (y as f32 + 0.5) / BLOCK as f32;
                    let l = blend([a, c], [1.0 - fy, fy]);
                    let r = blend([b, d], [1.0 - fy, fy]);
                    let row = &mut out[(py + y) * w + px..][..BLOCK.min(w - px)];
                    for (x, o) in row.iter_mut().enumerate() {
                        let fx = (x as f32 + 0.5) / BLOCK as f32;
                        for c in 0..groups::<NB>() {
                            let v = lane(&l, c).mul_add(F8::splat(1.0 - fx), lane(&r, c).mul_add(F8::splat(fx), lane(o, c)));
                            put(o, c, v);
                        }
                    }
                }
                continue;
            }
            for y in 0..BLOCK.min(h - py) {
                for x in 0..BLOCK.min(w - px) {
                    let (x, y) = (px + x, py + y);
                    let (xx, yy) = (x as f64, y as f64);
                    let o = &mut out[y * w + x];
                    // Distance from the limb in pixels, negative on the star.
                    let gap = match (at(xx + 0.5, yy + 0.5), at(xx + 1.5, yy + 0.5), at(xx + 0.5, yy + 1.5)) {
                        (Some(m), Some(p), Some(q)) => (m.0.hypot(m.1) - 1.0) / (m.0 - p.0).hypot(m.1 - p.1).max((m.0 - q.0).hypot(m.1 - q.1)),
                        _ => f64::INFINITY,
                    };
                    if gap > PSF_REACH {
                        let v = ray(x0 as f64 + xx + 0.5, y0 as f64 + yy + 0.5, 1.0, false).expect("rays outside the limb leave");
                        axpy(o, &v, 1.0);
                        continue;
                    }
                    if gap < -PSF_REACH {
                        continue;
                    }
                    // The cells of `raster_tile`.
                    for (j, wy) in psf::HALF_CELLS.iter().enumerate() {
                        for (i, wx) in psf::HALF_CELLS.iter().enumerate() {
                            let (ci, cj) = (2 * x + i, 2 * y + j);
                            let k = cj * cw + ci;
                            if buf.sky_stamp[k] != epoch {
                                buf.sky_stamp[k] = epoch;
                                let (cx, cy) = (0.5 * ci as f64 - 1.0, 0.5 * cj as f64 - 1.0);
                                let open = match [at(cx, cy), at(cx + 0.5, cy), at(cx + 0.5, cy + 0.5), at(cx, cy + 0.5)] {
                                    [Some(a), Some(b), Some(c), Some(d)] => {
                                        let p = [a, b, c, d];
                                        1.0 - crate::limb::moments(&p).area / crate::limb::polygon_area(&p)
                                    }
                                    _ => 1.0,
                                };
                                cells[k] = if open > 1e-12 {
                                    let v = ray(x0 as f64 + cx + 0.25, y0 as f64 + cy + 0.25, 0.5, true).expect("clipped rays always leave");
                                    scaled(&v, open as f32)
                                } else {
                                    [0.0; NB]
                                };
                            }
                            axpy(o, &cells[k], (wx * wy) as f32);
                        }
                    }
                }
            }
        }
    }
    neg
}

/// Pixel box around the star's limb with a one-pixel margin, from the limb
/// cone sampled at 64 azimuths; None when it is not on the image plane.
fn disc_box(cam: &Camera, g: &DiscGeom) -> Option<(f64, f64, f64, f64)> {
    let mut b = (f64::MAX, f64::MIN, f64::MAX, f64::MIN);
    for k in 0..64 {
        let (s, c) = (k as f64 * std::f64::consts::PI / 32.0).sin_cos();
        // 1/cos(pi/64) = 1.0012: the polygon circumscribes the limb.
        let t = g.tan_c * 1.0013;
        let (x, y) = cam.project(unit(add(g.axis, scale(comb(g.e1, c, g.e2, s), t))))?;
        b = (b.0.min(x), b.1.max(x), b.2.min(y), b.3.max(y));
    }
    Some((b.0 - 1.0, b.1 + 1.0, b.2 - 1.0, b.3 + 1.0))
}

#[inline(never)]
fn cloud_tile<const NB: usize>(ctx: &Ctx<NB>, (pos, flux): &(Vec<(f64, f64)>, Vec<f64>), x0: usize, y0: usize, w: usize, h: usize, star: &mut Vec<[f32; NB]>) -> bool {
    if let Some((a, b, c, d)) = ctx.disc_box {
        let r = TAPS as f64;
        if b + r < x0 as f64 || a - r > (x0 + w) as f64 || d + r < y0 as f64 || c - r > (y0 + h) as f64 {
            return false;
        }
    }
    let ns = ctx.disc.nc / NB;
    // Thousands of nodes share a pixel: sum in f64.
    let mut acc: Vec<[f64; NB]> = vec![];
    for ((px, py), f) in pos.iter().zip(flux.as_chunks::<NB>().0.chunks_exact(ns)) {
        let ((ix, wx), (iy, wy)) = (psf::weights_f64(*px), psf::weights_f64(*py));
        let (ix, iy) = (ix - x0 as i32, iy - y0 as i32);
        if ix <= -(TAPS as i32) || iy <= -(TAPS as i32) || ix >= w as i32 || iy >= h as i32 {
            continue;
        }
        if acc.is_empty() {
            acc.resize(w * h * ns, [0.0; NB]);
        }
        for r in 0..TAPS as i32 {
            for c in 0..TAPS as i32 {
                let (x, y) = (ix + c, iy + r);
                if x >= 0 && y >= 0 && x < w as i32 && y < h as i32 {
                    let k = wx[c as usize] * wy[r as usize];
                    let o = &mut acc[(y as usize * w + x as usize) * ns..][..ns];
                    for (o, f) in o.iter_mut().zip(f) {
                        for b in 0..NB {
                            o[b] = f[b].mul_add(k, o[b]);
                        }
                    }
                }
            }
        }
    }
    if acc.is_empty() {
        return false;
    }
    star.clear();
    for (k, p) in acc.chunks_exact(ns).enumerate() {
        let om = ctx.cam.omega_pix((x0 + k % w) as f64 + 0.5, (y0 + k / w) as f64 + 0.5);
        star.extend(p.iter().map(|b| b.map(|v| (v / om) as f32)));
    }
    true
}

/// The resolved disc through the PSF. Well inside the limb the surface is
/// smooth and samples at pixel centres suffice; at the limb the PSF is
/// integrated over half-pixel cells, each cut by the limb in closed form.
#[inline(never)]
fn raster_tile<const NB: usize, const NS: usize>(ctx: &Ctx<NB>, x0: usize, y0: usize, w: usize, h: usize, buf: &mut Buf<NB>) -> bool {
    if let Some((a, b, c, d)) = ctx.disc_box {
        let k = 3.0;
        if x0 as f64 > b + k || ((x0 + w) as f64) < a - k || y0 as f64 > d + k || ((y0 + h) as f64) < c - k {
            return false;
        }
    }
    let g = &ctx.disc.geom;
    let at = |x: f64, y: f64| g.plane(ctx.cam.ray(x0 as f64 + x, y0 as f64 + y));
    // Largest plane step of one pixel in this tile.
    let mut step = 0f64;
    let (wf, hf) = (w as f64, h as f64);
    for (x, y) in [(0.0, 0.0), (wf, 0.0), (0.0, hf), (wf, hf), (0.5 * wf, 0.5 * hf)] {
        let (Some(a), Some(b), Some(c)) = (at(x, y), at(x + 1.0, y), at(x, y + 1.0)) else { continue };
        step = step.max((a.0 - b.0).hypot(a.1 - b.1)).max((a.0 - c.0).hypot(a.1 - c.1));
    }
    let inside = |px: f64| ((1.0 - px * step).max(0.0) as f32).powi(2);
    // Pixel values, their horizontal sums one row away, and the samples below.
    let (r_smooth, r_line, r_sample) = (inside(SMOOTH_PX), inside(SMOOTH_PX - 1.1), inside(SMOOTH_PX - 2.2));
    // The PSF reaches 2 pixels along each axis.
    let r_out = ((1.0 + 3.0 * step) as f32).powi(2);
    let (rw, rh) = (w + 2, h + 2);
    let raster = size(&mut buf.raster, rw * rh * NS);
    buf.r2.resize(buf.r2.len().max(rw * rh), 0.0);
    let r2 = &mut buf.r2[..rw * rh];
    buf.sharp.clear();
    buf.sharp.resize(rw * rh, false);
    let sharp = &mut buf.sharp;
    let rg = &mut *buf.geom;
    let mut any = false;
    for y in 0..rh {
        g.row(ctx.cam, &ctx.forms, x0 as f64 - 0.5, y0 as f64 + y as f64 - 0.5, rw, rg);
        r2[y * rw..][..rw].copy_from_slice(&rg.r2[..rw]);
        for x in 0..rw {
            any |= rg.r2[x] < r_out;
            if rg.r2[x] < r_sample {
                let mut v = ctx.disc.eval_blocks::<NS>(rg.t[x], rg.az[x]);
                if let Some(h) = &ctx.disc.heat {
                    let c = h.cosine(rg.t[x], rg.x[x], rg.y[x]);
                    let p = h.at(c, rg.e[x]);
                    v.iter_mut().for_each(|v| *v = std::array::from_fn(|b| v[b] * p[b]));
                    // The cosine turns by at most 1.3/mu radii per radius.
                    let s = (1.0 - rg.t[x] * rg.t[x]) / (1.0 + rg.t[x] * rg.t[x]);
                    sharp[y * rw + x] = c.abs() * s * s < (SHARP_PX * step) as f32;
                }
                raster[(y * rw + x) * NS..][..NS].copy_from_slice(&v);
            }
        }
    }
    if !any {
        return false;
    }
    // Horizontal sums [row][x], then vertical ones.
    let rows = size(&mut buf.rows, w * rh * NS);
    for y in 0..rh {
        for x in 0..w {
            if r2[y * rw + x + 1] < r_line {
                for s in 0..NS {
                    let p = |k: usize| &raster[(y * rw + k) * NS + s];
                    rows[(y * w + x) * NS + s] = blend([p(x), p(x + 1), p(x + 2)], psf::SAMPLED);
                }
            }
        }
    }
    let star = size(&mut buf.star, w * h * NS);
    let (cw, ch) = (2 * w + 4, 2 * h + 4);
    let cells = size(&mut buf.cells, cw * ch * NS);
    buf.stamp.resize(buf.stamp.len().max(cw * ch), 0);
    buf.epoch += 1;
    let epoch = buf.epoch;
    for y in 0..h {
        for x in 0..w {
            let r = r2[(y + 1) * rw + x + 1];
            let o = &mut star[(y * w + x) * NS..][..NS];
            if r < r_smooth && !sharp[(y + 1) * rw + x + 1] {
                for (s, o) in o.iter_mut().enumerate() {
                    let p = |k: usize| &rows[(k * w + x) * NS + s];
                    *o = blend([p(y), p(y + 1), p(y + 2)], psf::SAMPLED);
                }
                continue;
            }
            o.fill([0.0; NB]);
            if r > r_out {
                continue;
            }
            // Cell (i, j) covers [i/2 - 1, i/2 - 1/2] in tile coordinates; the
            // PSF of pixel x is centred on x + 1/2 and starts at cell 2x.
            for (j, wy) in psf::HALF_CELLS.iter().enumerate() {
                for (i, wx) in psf::HALF_CELLS.iter().enumerate() {
                    let (ci, cj) = (2 * x + i, 2 * y + j);
                    let k = cj * cw + ci;
                    if buf.stamp[k] != epoch {
                        buf.stamp[k] = epoch;
                        let (cx, cy) = (0.5 * ci as f64 - 1.0, 0.5 * cj as f64 - 1.0);
                        let c = [at(cx, cy), at(cx + 0.5, cy), at(cx + 0.5, cy + 0.5), at(cx, cy + 0.5)];
                        let v = match c {
                            [Some(a), Some(b), Some(c), Some(d)] => ctx.disc.limb_cell::<NS>(&ctx.view, &[a, b, c, d], step),
                            _ => [[0.0; NB]; NS],
                        };
                        cells[k * NS..][..NS].copy_from_slice(&v);
                    }
                    let wt = (wx * wy) as f32;
                    for (o, v) in o.iter_mut().zip(&cells[k * NS..][..NS]) {
                        axpy(o, v, wt);
                    }
                }
            }
        }
    }
    true
}
