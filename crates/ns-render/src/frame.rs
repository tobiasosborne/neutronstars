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
use crate::psf::{PHASES, Psf, TAPS};
use crate::spectra::ShiftTable;
use crate::stars::*;
use crate::surface::SurfaceRadiance;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

pub const TILE_W: usize = 128;
pub const TILE_H: usize = 48;
/// Apron of the point-source buffer: footprints overhang without clipping.
const PAD: usize = 6;
/// Half width of the PSF kernel.
const KH: usize = 3;
/// Apron of the star raster: the kernel plus one pixel for the mean-value
/// correction.
const RA: usize = KH + 1;
/// Diffuse light is evaluated at the corners of blocks of this many pixels.
pub const BLOCK: usize = 8;

pub struct Scene<'a> {
    pub optics: &'a dyn Optics,
    pub surface: &'a dyn SurfaceRadiance,
    pub stars: Option<&'a PointCatalogue>,
    pub diffuse: Option<&'a dyn DiffuseSky>,
    pub pose: StarPose,
    pub disc_grid: DiscGrid,
    /// Chunks whose image radius is below this many pixels are deposited as
    /// one source; 0 draws every star on its own.
    pub lod_px: f64,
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
    /// Star images deposited one by one, and through summed chunks.
    pub sources_drawn: u64,
    pub sources_aggregated: u64,
    /// Largest residual of the lens interpolant, rad.
    pub lens_residual_rad: f64,
    pub psf_truncated: f64,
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
    /// Pixel position and weight; the spectrum is in `chunk_shift`.
    Whole(f32, f32, f32),
}

struct Ctx<'a, const NB: usize> {
    cam: &'a Camera,
    view: View,
    nu: [f64; NB],
    nb: usize,
    lens: LensTable,
    psf: Psf,
    disc: DiscImage,
    forms: RowForms,
    disc_box: Option<(f64, f64, f64, f64)>,
    /// Cloud points in pixels, and `nc` fluxes each.
    cloud: Option<(Vec<(f32, f32)>, Vec<f64>)>,
    diffuse: Option<(&'a dyn DiffuseSky, ShiftTable<NB>, BitTable<2>)>,
    stars: Option<(&'a PointCatalogue, ShiftTable<NB>, ImageTables)>,
    chunk_shift: Vec<[f32; NB]>,
}

struct Buf<const NB: usize> {
    pts: Vec<[f32; NB]>,
    out: Vec<[f32; NB]>,
    /// NS blocks per pixel.
    star: Vec<[f32; NB]>,
    raster: Vec<[f32; NB]>,
    rows: Vec<[f32; NB]>,
    line: Vec<[f32; NB]>,
    interior: Vec<bool>,
    nodes: Vec<[f32; NB]>,
    hidden: Vec<bool>,
    weights: Vec<f32>,
    quv: Vec<f32>,
    pack: Vec<f32>,
    batch: Batch,
    geom: Box<RowGeom>,
}

impl<const NB: usize> Buf<NB> {
    fn new() -> Self {
        Buf {
            pts: vec![], out: vec![], star: vec![], raster: vec![], rows: vec![], line: vec![], interior: vec![], nodes: vec![],
            hidden: vec![], weights: vec![], quv: vec![], pack: vec![], batch: Batch::default(),
            geom: Box::new(RowGeom { r2: [0.0; ROW], q: [0.0; ROW], az: [0.0; ROW] }),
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
    let psf = Psf::new(cam.psf_sigma_px);
    let (disc, cloud) =
        DiscImage::new(cam, &view, &ev, scene.optics, &*radial, &lens, scene.surface, &scene.pose, &nu, scene.disc_grid);
    let cloud = cloud.map(|c| {
        // Directions the projection cannot show are placed far off the image.
        let off = -1e6f32;
        (c.dirs.iter().map(|n| cam.project(*n).map_or((off, off), |(x, y)| (x as f32, y as f32))).collect::<Vec<_>>(), c.flux)
    });
    let doppler = doppler_range(cam, &view);
    let shift = |lib: &crate::spectra::SpectralLibrary| ShiftTable::<NB>::new(lib, &nu, view.lapse, doppler, 256);
    let ctx = Ctx::<NB> {
        cam,
        view,
        nu,
        nb,
        psf,
        forms: RowForms::new(&disc.geom, &view),
        disc_box: disc_box(cam, &disc.geom),
        cloud,
        diffuse: scene.diffuse.map(|d| (d, shift(d.components()), sky_table(&lens))),
        stars: scene.stars.map(|s| (s, shift(&s.library), ImageTables::new(&lens))),
        chunk_shift: vec![],
        disc,
        lens,
    };
    let (tw, th) = (cam.width.div_ceil(TILE_W), cam.height.div_ceil(TILE_H));
    let (vis, lists, drawn, aggregated, chunk_shift) = bin_stars(&ctx, scene.lod_px, tw, th);
    let ctx = Ctx { chunk_shift, ..ctx };
    let stats: Vec<TileStats> = (0..tw * th)
        .into_par_iter()
        .with_max_len(1)
        .map_init(Buf::<NB>::new, |buf, t| tile(&ctx, &vis, lists.of(t), t % tw, t / tw, buf, sink))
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
        sources_drawn: drawn,
        sources_aggregated: aggregated,
        lens_residual_rad: ctx.lens.residual,
        psf_truncated: ctx.psf.truncated,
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

struct Lists {
    start: Vec<u32>,
    items: Vec<u32>,
}
impl Lists {
    fn of(&self, t: usize) -> &[u32] {
        &self.items[self.start[t] as usize..self.start[t + 1] as usize]
    }
}

type Binned<const NB: usize> = (Vec<Vis>, Lists, u64, u64, Vec<[f32; NB]>);

/// Classify every chunk for both images and list the tiles it touches.
fn bin_stars<const NB: usize>(ctx: &Ctx<NB>, lod_px: f64, tw: usize, th: usize) -> Binned<NB> {
    let Some((cat, _, tables)) = &ctx.stars else {
        return (vec![], Lists { start: vec![0; tw * th + 1], items: vec![] }, 0, 0, vec![]);
    };
    let sx = StarXform::new(cat, &ctx.lens, tables, &ctx.view, ctx.cam);
    let (w, h) = (ctx.cam.width as f32, ctx.cam.height as f32);
    const JOB: usize = 8 * GROUP;
    struct Out<const NB: usize> {
        vis: Vec<Vis>,
        tiles: Vec<(u32, u32)>,
        drawn: u64,
        agg: u64,
        spec: Vec<[f32; NB]>,
    }
    let jobs: Vec<Out<NB>> = cat
        .chunks
        .par_chunks(JOB)
        .enumerate()
        .map_init(Batch::default, |batch, (j, chunks)| {
            let mut o = Out { vis: vec![], tiles: vec![], drawn: 0, agg: 0, spec: vec![] };
            let push = |tiles: &mut Vec<(u32, u32)>, v: usize, (x0, x1, y0, y1): (f32, f32, f32, f32)| {
                let m = 0.5 * TAPS as f32;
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
                    if rad < lod_px && ch.len > 1 {
                        if let Some((px, py, d, w1)) = sx.exact(unit(ch.center.map(|v| v as f64)), which) {
                            let (px, py) = (px as f32, py as f32);
                            if px > -3.0 && py > -3.0 && px < w + 3.0 && py < h + 3.0 {
                                push(&mut o.tiles, o.vis.len(), (px, px, py, py));
                                // The chunk's own spectrum at this Doppler factor.
                                let lib = &cat.chunk_spec;
                                let sp = &lib.spectra[id as usize * lib.n_nu..][..lib.n_nu];
                                let v = std::array::from_fn(|b| crate::spectra::SpectralLibrary::apply(sp, &lib.stencil(ctx.nu[b] * ctx.view.lapse / d)));
                                o.vis.push(Vis { chunk: o.spec.len() as u32, which, kind: Kind::Whole(px, py, w1 as f32) });
                                o.spec.push(v);
                                o.agg += ch.len as u64;
                            }
                        }
                        continue;
                    }
                    sx.transform(ch, which, &path, batch);
                    let (mut x0, mut x1, mut y0, mut y1, mut n) = (f32::MAX, f32::MIN, f32::MAX, f32::MIN, 0u64);
                    for i in 0..ch.len as usize {
                        let (x, y) = (batch.px[i], batch.py[i]);
                        if batch.ok[i] && x > -3.0 && y > -3.0 && x < w + 3.0 && y < h + 3.0 {
                            (x0, x1, y0, y1) = (x0.min(x), x1.max(x), y0.min(y), y1.max(y));
                            n += 1;
                        }
                    }
                    if n > 0 {
                        push(&mut o.tiles, o.vis.len(), (x0, x1, y0, y1));
                        o.vis.push(Vis { chunk: id, which, kind: Kind::Stars(path) });
                        o.drawn += n;
                    }
                }
            }
            o
        })
        .collect();
    let mut start = vec![0u32; tw * th + 1];
    for o in &jobs {
        for t in &o.tiles {
            start[t.0 as usize + 1] += 1;
        }
    }
    for t in 0..tw * th {
        start[t + 1] += start[t];
    }
    let mut items = vec![0u32; start[tw * th] as usize];
    let mut next = start.clone();
    let (mut vis, mut spec, mut drawn, mut agg) = (Vec::new(), Vec::new(), 0, 0);
    for o in jobs {
        let (v0, s0) = (vis.len() as u32, spec.len() as u32);
        for (t, v) in o.tiles {
            items[next[t as usize] as usize] = v0 + v;
            next[t as usize] += 1;
        }
        vis.extend(o.vis.into_iter().map(|mut v| {
            if matches!(v.kind, Kind::Whole(..)) {
                v.chunk += s0;
            }
            v
        }));
        spec.extend(o.spec);
        drawn += o.drawn;
        agg += o.agg;
    }
    (vis, Lists { start, items }, drawn, agg, spec)
}

/// Add `v` through the PSF at tile coordinates (x, y) of the padded buffer.
#[inline(always)]
fn deposit<const NB: usize>(pts: &mut [[f32; NB]], stride: usize, psf: &Psf, x: f32, y: f32, v: &[f32; NB]) {
    let (ix, px) = Psf::locate(x);
    let (iy, py) = Psf::locate(y);
    // The caller has checked -3 < x < w + 3, so the footprint fits the apron.
    let (wx, wy) = (&psf.table[px.min(PHASES)], &psf.table[py.min(PHASES)]);
    let base = (iy + PAD as i32) as usize * stride + (ix + PAD as i32) as usize;
    for r in 0..TAPS {
        let row = &mut pts[base + r * stride..][..TAPS];
        let vr: [f32; NB] = std::array::from_fn(|b| v[b] * wy[r]);
        for (c, p) in row.iter_mut().enumerate() {
            for b in 0..NB {
                p[b] = vr[b].mul_add(wx[c], p[b]);
            }
        }
    }
}

fn tile<const NB: usize>(ctx: &Ctx<NB>, vis: &[Vis], list: &[u32], tx: usize, ty: usize, buf: &mut Buf<NB>, sink: &(dyn Fn(&Tile) + Sync)) -> TileStats {
    let cam = ctx.cam;
    let (x0, y0) = (tx * TILE_W, ty * TILE_H);
    let (w, h) = (TILE_W.min(cam.width - x0), TILE_H.min(cam.height - y0));
    let nb = ctx.nb;
    let mut stats = TileStats::default();

    // 1. Point sources: flux through the PSF, then divided by Omega_pix.
    if list.is_empty() {
        size(&mut buf.out, w * h).as_flattened_mut().fill(0.0);
    } else {
        points_tile(ctx, vis, list, x0, y0, w, h, buf);
    }
    // 2. Diffuse light behind the star.
    if ctx.diffuse.is_some() {
        diffuse_tile(ctx, x0, y0, w, h, buf);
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
        let mut inv = [0f32; TILE_W];
        for y in 0..h {
            cam.inv_omega_row(x0, y0 + y, &mut inv[..w]);
            for x in 0..w {
                let p = &buf.star[(y * w + x) * ns..][..ns];
                let o = &mut buf.out[y * w + x];
                let om = 1.0 / inv[x] as f64;
                for b in 0..NB {
                    o[b] += p[0][b];
                }
                for (s, p) in sum.iter_mut().zip(p) {
                    for b in 0..NB {
                        s[b] += p[b] as f64 * om;
                    }
                }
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
    // x * 0 is NaN for NaN and infinity, else a zero.
    let finite = |v: &[f32]| {
        let mut acc = [0f32; 16];
        let (c, r) = v.as_chunks::<16>();
        for c in c {
            for k in 0..16 {
                acc[k] += c[k] * 0.0;
            }
        }
        acc.iter().chain(r).all(|v| v.is_finite())
    };
    if !finite(i) || (polarised && !finite(&buf.quv)) {
        let k = i.iter().position(|v| !v.is_finite());
        panic!("non-finite radiance in tile ({x0}, {y0}): pixel {:?}, band {:?}; Q, U, V finite: {}", k.map(|k| (x0 + k / nb % w, y0 + k / nb / w)), k.map(|k| k % nb), finite(&buf.quv));
    }
    sink(&Tile { x0, y0, w, h, nb, i, quv: polarised.then_some(&buf.quv[..]) });
    stats
}

#[allow(clippy::too_many_arguments)]
fn points_tile<const NB: usize>(ctx: &Ctx<NB>, vis: &[Vis], list: &[u32], x0: usize, y0: usize, w: usize, h: usize, buf: &mut Buf<NB>) {
    let (cat, shift, tables) = ctx.stars.as_ref().unwrap();
    let sx = StarXform::new(cat, &ctx.lens, tables, &ctx.view, ctx.cam);
    let stride = w + 2 * PAD;
    let pts = size(&mut buf.pts, stride * (h + 2 * PAD));
    pts.as_flattened_mut().fill(0.0);
    let (ox, oy) = (x0 as f32, y0 as f32);
    let (xm, ym) = (w as f32 + 3.0, h as f32 + 3.0);
    for &vi in list {
        let v = &vis[vi as usize];
        match &v.kind {
            Kind::Whole(px, py, wt) => {
                let s = ctx.chunk_shift[v.chunk as usize].map(|s| s * wt);
                deposit(pts, stride, &ctx.psf, px - ox, py - oy, &s);
            }
            Kind::Stars(path) => {
                let ch = &cat.chunks[v.chunk as usize];
                sx.transform(ch, v.which, path, &mut buf.batch);
                for i in 0..ch.len as usize {
                    let (x, y) = (buf.batch.px[i] - ox, buf.batch.py[i] - oy);
                    if x > -3.0 && y > -3.0 && x < xm && y < ym && buf.batch.ok[i] {
                        let wt = buf.batch.w[i];
                        let s = shift.at(cat.spec[ch.start as usize + i] as usize, buf.batch.d[i]).map(|s| s * wt);
                        deposit(pts, stride, &ctx.psf, x, y, &s);
                    }
                }
            }
        }
    }
    let out = size(&mut buf.out, w * h);
    let mut inv = [0f32; TILE_W];
    for (y, row) in out.chunks_exact_mut(w).enumerate() {
        ctx.cam.inv_omega_row(x0, y0 + y, &mut inv[..w]);
        let src = &pts[(y + PAD) * stride + PAD..][..w];
        for x in 0..w {
            for b in 0..NB {
                row[x][b] = src[x][b] * inv[x];
            }
        }
    }
}

/// Coefficients (a, b) of the asymptotic direction a m + b s_hat of a ray seen
/// at m, against x = 1 - cos(theta), for theta outside the limb.
fn sky_table(lens: &LensTable) -> BitTable<2> {
    let tl = lens.theta_limb;
    BitTable::new(2.0 * (0.5 * tl).sin().powi(2) * (1.0 - 1e-12), |x| {
        let th = 2.0 * (0.5 * x).sqrt().min(1.0).asin();
        (th >= tl * (1.0 - 1e-11)).then(|| sky_coef(lens, th.max(tl)))
    })
}

fn sky_coef(lens: &LensTable, th: f64) -> [f64; 2] {
    let (phi, d) = lens.sky_angle_d(th);
    let a = if std::f64::consts::PI - th < 1e-6 { d } else { phi.sin() / th.sin() };
    [a, phi.cos() - a * th.cos()]
}

/// Diffuse radiance: exact rays at block corners, bilinear inside. Blocks that
/// touch the limb are done pixel by pixel.
fn diffuse_tile<const NB: usize>(ctx: &Ctx<NB>, x0: usize, y0: usize, w: usize, h: usize, buf: &mut Buf<NB>) {
    let (sky, shift, table) = ctx.diffuse.as_ref().unwrap();
    let nc = shift.n_spec;
    let wt = &mut buf.weights;
    wt.resize(nc, 0.0);
    let x_l = 2.0 * (0.5 * ctx.lens.theta_limb).sin().powi(2);
    // None inside the star's limb. `clip` moves the ray to the limb instead,
    // for limb pixels whose centre is covered: a shift below one pixel.
    let mut ray = |x: f64, y: f64, clip: bool| -> Option<[f32; NB]> {
        let (d, m) = ctx.view.to_static(ctx.cam.ray(x, y));
        let s = ctx.view.s_hat;
        let e = [m[0] - s[0], m[1] - s[1], m[2] - s[2]];
        let x = 0.5 * dot(e, e);
        let (m, [a, b]) = if x < x_l {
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
        sky.weights(comb(m, a, s, b), wt);
        // I_cam(nu) = D_tot^3 I_inf(nu/D_tot).
        let dt = (d / ctx.view.lapse) as f32;
        let d3 = dt * dt * dt;
        let mut o = [0f32; NB];
        for (c, w) in wt.iter().enumerate() {
            let v = shift.at(c, d as f32);
            let k = w * d3;
            for b in 0..NB {
                o[b] = v[b].mul_add(k, o[b]);
            }
        }
        Some(o)
    };
    let (bw, bh) = (w.div_ceil(BLOCK), h.div_ceil(BLOCK));
    buf.nodes.clear();
    buf.hidden.clear();
    for j in 0..=bh {
        for i in 0..=bw {
            let v = ray((x0 + i * BLOCK) as f64, (y0 + j * BLOCK) as f64, false);
            buf.hidden.push(v.is_none());
            buf.nodes.push(v.unwrap_or([0.0; NB]));
        }
    }
    let g = &ctx.disc.geom;
    let out = &mut buf.out;
    let touches = ctx.disc_box.is_none_or(|(a, b, c, d)| (x0 as f64) < b && (x0 + w) as f64 > a && (y0 as f64) < d && (y0 + h) as f64 > c);
    for by in 0..bh {
        for bx in 0..bw {
            let k = by * (bw + 1) + bx;
            let hid = [k, k + 1, k + bw + 1, k + bw + 2].map(|k| buf.hidden[k]);
            // The limb is a convex curve: four corners inside it mean the
            // whole block is hidden.
            if hid.iter().all(|v| *v) {
                continue;
            }
            let (px, py) = (bx * BLOCK, by * BLOCK);
            let near = hid.iter().any(|v| *v) || touches && {
                let (x, y, b) = ((x0 + px) as f64, (y0 + py) as f64, BLOCK as f64);
                match (g.plane(ctx.cam.ray(x + 0.5 * b, y + 0.5 * b)), g.plane(ctx.cam.ray(x, y)), g.plane(ctx.cam.ray(x + b, y))) {
                    // Closer to the limb than the block's half diagonal.
                    (Some(m), Some(p), Some(q)) => m.0.hypot(m.1) < 1.0 + 1.5 * (m.0 - p.0).hypot(m.1 - p.1).max((m.0 - q.0).hypot(m.1 - q.1)),
                    _ => false,
                }
            };
            if !near {
                let (a, b, c, d) = (&buf.nodes[k], &buf.nodes[k + 1], &buf.nodes[k + bw + 1], &buf.nodes[k + bw + 2]);
                for y in 0..BLOCK.min(h - py) {
                    let fy = (y as f32 + 0.5) / BLOCK as f32;
                    let mut l = [0f32; NB];
                    let mut s = [0f32; NB];
                    for k in 0..NB {
                        l[k] = fy.mul_add(c[k] - a[k], a[k]);
                        s[k] = fy.mul_add(d[k] - b[k], b[k]) - l[k];
                    }
                    let row = &mut out[(py + y) * w + px..][..BLOCK.min(w - px)];
                    for (x, o) in row.iter_mut().enumerate() {
                        let fx = (x as f32 + 0.5) / BLOCK as f32;
                        for k in 0..NB {
                            o[k] += fx.mul_add(s[k], l[k]);
                        }
                    }
                }
                continue;
            }
            for y in 0..BLOCK.min(h - py) {
                for x in 0..BLOCK.min(w - px) {
                    let (xx, yy) = ((x0 + px + x) as f64, (y0 + py + y) as f64);
                    let corner = |i: f64, j: f64| g.plane(ctx.cam.ray(xx + i, yy + j));
                    let poly = [corner(0.0, 0.0), corner(1.0, 0.0), corner(1.0, 1.0), corner(0.0, 1.0)];
                    let open = match poly {
                        [Some(a), Some(b), Some(c), Some(d)] => {
                            let p = [a, b, c, d];
                            1.0 - crate::limb::moments(&p).area / crate::limb::polygon_area(&p)
                        }
                        _ => 1.0,
                    };
                    if open > 1e-12 {
                        let v = ray(xx + 0.5, yy + 0.5, true).expect("clipped rays always leave");
                        let o = &mut out[(py + y) * w + px + x];
                        for k in 0..NB {
                            o[k] += v[k] * open as f32;
                        }
                    }
                }
            }
        }
    }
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

fn cloud_tile<const NB: usize>(ctx: &Ctx<NB>, (pos, flux): &(Vec<(f32, f32)>, Vec<f64>), x0: usize, y0: usize, w: usize, h: usize, star: &mut Vec<[f32; NB]>) -> bool {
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
        let ((ix, fx), (iy, fy)) = (Psf::locate(*px), Psf::locate(*py));
        let (ix, iy) = (ix - x0 as i32, iy - y0 as i32);
        if ix <= -(TAPS as i32) || iy <= -(TAPS as i32) || ix >= w as i32 || iy >= h as i32 {
            continue;
        }
        if acc.is_empty() {
            acc.resize(w * h * ns, [0.0; NB]);
        }
        let (wx, wy) = (&ctx.psf.table[fx], &ctx.psf.table[fy]);
        for r in 0..TAPS as i32 {
            for c in 0..TAPS as i32 {
                let (x, y) = (ix + c, iy + r);
                if x >= 0 && y >= 0 && x < w as i32 && y < h as i32 {
                    let k = wx[c as usize] as f64 * wy[r as usize] as f64;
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

/// Rasterise the resolved disc on the tile plus an apron, then convolve.
fn raster_tile<const NB: usize, const NS: usize>(ctx: &Ctx<NB>, x0: usize, y0: usize, w: usize, h: usize, buf: &mut Buf<NB>) -> bool {
    let k = RA as f64;
    if let Some((a, b, c, d)) = ctx.disc_box {
        if x0 as f64 > b + k || ((x0 + w) as f64) < a - k || y0 as f64 > d + k || ((y0 + h) as f64) < c - k {
            return false;
        }
    }
    let (rw, rh) = (w + 2 * RA, h + 2 * RA);
    let g = &ctx.disc.geom;
    let at = |x: f64, y: f64| ctx.cam.ray(x0 as f64 - k + x, y0 as f64 - k + y);
    // Largest plane step of one pixel in this tile.
    let mut step = 0f64;
    for (x, y) in [(0.0, 0.0), (rw as f64, 0.0), (0.0, rh as f64), (rw as f64, rh as f64), (0.5 * rw as f64, 0.5 * rh as f64)] {
        let (Some(a), Some(b), Some(c)) = (g.plane(at(x, y)), g.plane(at(x + 1.0, y)), g.plane(at(x, y + 1.0))) else { continue };
        step = step.max((a.0 - b.0).hypot(a.1 - b.1)).max((a.0 - c.0).hypot(a.1 - c.1));
    }
    let band = LIMB_BAND_PX * step;
    let (r_in, r_out) = (((1.0 - band).max(0.0) as f32).powi(2), ((1.0 + band) as f32).powi(2));
    let raster = size(&mut buf.raster, rw * rh * NS);
    raster.as_flattened_mut().fill(0.0);
    buf.interior.clear();
    buf.interior.resize(rw * rh, false);
    let rg = &mut *buf.geom;
    let mut scratch = [[[0f32; NB]; NS]; 2];
    let mut any = false;
    for y in 0..rh {
        g.row(ctx.cam, &ctx.forms, x0 as f64 - k + 0.5, y0 as f64 - k + y as f64 + 0.5, rw, rg);
        for x in 0..rw {
            if rg.r2[x] > r_out {
                continue;
            }
            let o = &mut raster[(y * rw + x) * NS..][..NS];
            any = true;
            if rg.r2[x] < r_in {
                o.copy_from_slice(&ctx.disc.eval_blocks::<NB, NS>(rg.q[x], rg.az[x]));
                buf.interior[y * rw + x] = true;
                continue;
            }
            let o = o.as_flattened_mut();
            let c = |i: f64, j: f64| g.plane(at(x as f64 + i, y as f64 + j));
            let [Some(p0), Some(p1), Some(p2), Some(p3)] = [c(0.0, 0.0), c(1.0, 0.0), c(1.0, 1.0), c(0.0, 1.0)] else { continue };
            let [part, tmp] = &mut scratch;
            let (part, tmp) = (part.as_flattened_mut(), tmp.as_flattened_mut());
            if g.radius_px >= SPLIT_RADIUS_PX {
                ctx.disc.limb_pixel(&ctx.view, &[p0, p1, p2, p3], tmp, o);
                continue;
            }
            let m = |a: (f64, f64), b: (f64, f64)| (0.5 * (a.0 + b.0), 0.5 * (a.1 + b.1));
            let (e, f, h, l, c) = (m(p0, p1), m(p1, p2), m(p2, p3), m(p3, p0), m(m(p0, p1), m(p2, p3)));
            for q in [[p0, e, c, l], [e, p1, f, c], [c, f, p2, h], [l, c, h, p3]] {
                ctx.disc.limb_pixel(&ctx.view, &q, tmp, part);
                for (o, v) in o.iter_mut().zip(part.iter()) {
                    *o += 0.25 * v;
                }
            }
        }
    }
    if !any {
        return false;
    }
    let raster = raster.as_flattened();
    let nc = NB * NS;
    // Interior values are samples at pixel centres; the pixel mean is
    // f + (1/24) Laplacian f to fourth order. Limb pixels already hold means.
    let cw = w + 2 * KH;
    let ch = h + 2 * KH;
    let rows = size(&mut buf.rows, cw * ch * NS).as_flattened_mut();
    for y in 0..ch {
        for x in 0..cw {
            let k = (y + 1) * rw + x + 1;
            for s in 0..NS {
                let p = |k: usize| -> &[f32; NB] { raster[k * nc + s * NB..][..NB].try_into().unwrap() };
                let out: &mut [f32; NB] = (&mut rows[(y * cw + x) * nc + s * NB..][..NB]).try_into().unwrap();
                if !buf.interior[k] {
                    *out = *p(k);
                    continue;
                }
                let (c, e, w, n, s) = (p(k), p(k + 1), p(k - 1), p(k - rw), p(k + rw));
                for i in 0..NB {
                    out[i] = c[i] + ((e[i] - c[i]) + (w[i] - c[i]) + (n[i] - c[i]) + (s[i] - c[i])) * (1.0 / 24.0);
                }
            }
        }
    }
    // Separable convolution, written as c + sum k_i (p_i - c), which is exact
    // on constants.
    let star = size(&mut buf.star, w * h * NS).as_flattened_mut();
    let line = size(&mut buf.line, cw * NS).as_flattened_mut();
    let k = ctx.psf.kernel;
    let conv = |r: [&[f32]; 7], out: &mut [f32]| {
        let n = out.len();
        let [a, b, c, m, d, e, f] = r.map(|r| &r[..n]);
        for i in 0..n {
            let s = k[0] * ((a[i] - m[i]) + (f[i] - m[i])) + k[1] * ((b[i] - m[i]) + (e[i] - m[i])) + k[2] * ((c[i] - m[i]) + (d[i] - m[i]));
            out[i] = m[i] + s;
        }
    };
    for y in 0..h {
        conv(std::array::from_fn(|j| &rows[(y + j) * cw * nc..][..cw * nc]), line);
        conv(std::array::from_fn(|j| &line[j * nc..][..w * nc]), &mut star[y * w * nc..][..w * nc]);
    }
    true
}
