//! The star's own image, from an unresolved point to a resolved disc
//! (`pipeline.star-scale-adaptive`).
//!
//! The surface model is evaluated on a polar grid (t, az), az the azimuth about
//! the line to the star's centre and t = tan(a/2) with cos^2(a) = mu. In t the
//! image is smooth at the centre, and at the limb mu = (1 - t)^2: a uniform
//! grid has its nodes there where grazing emission changes, at mu of 1e-3 to
//! 1e-1. Each node holds camera-frame Stokes radiance at the frame's
//! frequencies, so every shift is exact at the nodes. Pixels interpolate with
//! 4 x 4 cubics. A sharp temperature map is left out of the grid and put back
//! per pixel (`heat`).
//!
//! Below `CLOUD_RADIUS_PX` the disc is deposited as quadrature nodes through
//! the PSF; above, it is rasterised with the limb integrated in closed form
//! under the same PSF. Both reproduce one reference flux.

use crate::camera::{Camera, View};
use crate::lens::LensTable;
use crate::heat::Heat;
use crate::limb;
use crate::math::*;
use crate::optics::{CameraEvent, Optics, RadialLens};
use crate::simd::{axpy, blend};
use crate::surface::SurfaceRadiance;
use rayon::prelude::*;
use std::f64::consts::PI;

/// Pixels this close to the kink of a temperature map, by the largest turn of
/// its cosine over a pixel, take the PSF from half-pixel cells.
pub const SHARP_PX: f64 = 10.0;
/// Largest cell, in limb radii, for the kink of a temperature map.
const SHARP_CELL: f64 = 0.004;
/// Switch between point-cloud and raster, limb radius in pixels.
pub const CLOUD_RADIUS_PX: f64 = 20.0;
/// The same with a sharp temperature map, whose features need pixels.
pub const CLOUD_RADIUS_HEAT_PX: f64 = 64.0;
/// Orientation of the star: rows are the star axes (x, y, z) of `ns-surf` on
/// ICRS axes, and the rotation phase.
#[derive(Clone, Copy, Debug)]
pub struct StarPose {
    pub axes: [V3; 3],
    pub phi_rot: f64,
}

#[derive(Clone, Copy, Debug)]
pub struct DiscGrid {
    pub n_q: usize,
    pub n_az: usize,
    /// Radial nodes (and a quarter of the azimuths) of the quadrature that gives
    /// `FrameReport::star_flux` of a disc with a temperature map. It checks the
    /// image and takes no part in it. 192 is good to 4e-6, 768 to 1e-7.
    pub flux_nodes: usize,
}

impl Default for DiscGrid {
    fn default() -> Self {
        DiscGrid { n_q: 33, n_az: 64, flux_nodes: 192 }
    }
}

/// Geometry of the disc in one frame.
#[derive(Clone, Copy, Debug)]
pub struct DiscGeom {
    pub sin_l: f64,
    pub cos_l: f64,
    /// Static-frame azimuth basis about s_hat.
    pub b1: V3,
    pub b2: V3,
    /// Axis of the limb cone and its basis, camera axes (right, up, forward).
    pub axis: V3,
    pub e1: V3,
    pub e2: V3,
    /// tan of the limb cone's half angle in the camera frame.
    pub tan_c: f64,
    /// Limb radius in pixels, on the local pixel scale at the cone's axis.
    pub radius_px: f64,
    pub center_px: Option<(f64, f64)>,
}

impl DiscGeom {
    pub fn new(cam: &Camera, view: &View, lens: &LensTable) -> DiscGeom {
        let (sin_l, cos_l) = lens.theta_limb.sin_cos();
        let (b1, b2) = perp_basis(view.s_hat);
        // N . s_hat - cos_l = <K, W> with K = (1, N), W = (cos_l, s_hat) and
        // signature (-, +, +, +): a Lorentz scalar, so the limb is again a
        // circular cone after the boost, about the spatial part of W'.
        let (w0, w) = view.boost.forward(cos_l, view.s_hat);
        let wn = norm(w);
        let cos_c = w0 / wn;
        assert!(cos_c > 0.17, "the star's limb cone has half angle {:.3} rad in the camera frame; the gnomonic limb map needs < 1.4 rad", cos_c.acos());
        let t = &view.triad;
        let axis = scale([dot(w, t[0]), dot(w, t[1]), dot(w, t[2])], 1.0 / wn);
        let (e1, e2) = perp_basis(axis);
        let tan_c = (1.0 - cos_c * cos_c).sqrt() / cos_c;
        let center_px = cam.project(axis);
        let radius_px = tan_c.atan() / center_px.map_or(1.0 / cam.f_px, |(x, y)| cam.omega_pix(x, y).sqrt());
        DiscGeom { sin_l, cos_l, b1, b2, axis, e1, e2, tan_c, radius_px, center_px }
    }
    /// Normalised gnomonic coordinates; the limb is the unit circle.
    #[inline(always)]
    pub fn plane(&self, n: V3) -> Option<(f64, f64)> {
        let z = dot(n, self.axis);
        if z < 0.05 {
            return None;
        }
        let k = 1.0 / (z * self.tan_c);
        Some((dot(n, self.e1) * k, dot(n, self.e2) * k))
    }
    /// The surface point behind a camera direction inside the limb.
    #[inline(always)]
    pub fn spot(&self, view: &View, n: V3) -> Spot {
        let (d, m) = view.to_static(n);
        let (x, y, c) = (dot(m, self.b1), dot(m, self.b2), dot(m, view.s_hat));
        // mu^2 = 1 - sin^2(theta)/sin^2(theta_l), without cancellation at the limb.
        Spot { mu: ((c - self.cos_l) * (c + self.cos_l)).max(0.0).sqrt() / self.sin_l, x, y, e: 1.0 / d }
    }
}

/// Emission cosine, static-frame components across the line to the centre, and
/// nu_static/nu_cam.
#[derive(Clone, Copy, Debug)]
pub struct Spot {
    pub mu: f64,
    pub x: f64,
    pub y: f64,
    pub e: f64,
}

/// Grid coordinate of an emission cosine.
#[inline(always)]
pub fn t_of(mu: f64) -> f64 {
    (1.0 - mu).max(0.0).sqrt() / (1.0 + mu.sqrt())
}
/// q = sqrt(1 - mu) at grid coordinate `t`.
pub fn q_of(t: f64) -> f64 {
    2.0 * t / (1.0 + t * t)
}

/// Camera-frame Stokes radiance on the (t, az) grid, divided by the photon
/// occupation of the local temperature where `heat` is present.
pub struct DiscImage<const NB: usize> {
    pub geom: DiscGeom,
    pub heat: Option<Heat<NB>>,
    pub polarised: bool,
    nq: usize,
    naz: usize,
    /// Components per node: nb (I) or 4 nb (I, Q, U, V blocks).
    pub nc: usize,
    /// [(iq + 1) * (naz + 3) + (iaz + 1)] * nc, with a mirrored row at t < 0
    /// and periodic columns, so that the stencil never branches.
    v: Vec<f32>,
    /// Integral of I dOmega over the disc per component, erg s^-1 cm^-2 Hz^-1,
    /// from the interpolated grid: the reference both regimes must reproduce.
    pub flux: Vec<f64>,
    /// Flux of 12 x n_az/2 quadrature nodes, interpolated against the surface
    /// model itself: relative difference in I (largest over the bands).
    pub grid_residual: f64,
}

/// Gauss-Legendre nodes and weights on [0, 1], Newton on P_n.
pub fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    (0..n)
        .map(|i| {
            let mut x = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
            let mut dp = 0.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    (p0, p1) = (p1, ((2 * k - 1) as f64 * x * p1 - (k - 1) as f64 * p0) / k as f64);
                }
                dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
                let s = p1 / dp;
                x -= s;
                if s.abs() < 1e-16 {
                    break;
                }
            }
            (0.5 * (1.0 - x), 1.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

/// One evaluated point of the disc.
pub struct DiscSample {
    pub n_cam: V3,
    pub d_b: f64,
    pub cos_theta: f64,
}

/// Evaluate the surface seen at (q, az), swept angle `psi`: camera-frame Stokes in the frame's
/// basis (Q > 0 along image up, angle counter-clockwise on screen, V > 0 turning
/// counter-clockwise on screen).
#[allow(clippy::too_many_arguments)]
pub fn sample(
    geom: &DiscGeom, view: &View, ev: &CameraEvent, optics: &dyn Optics, psi: f64, surf: &dyn SurfaceRadiance,
    pose: &StarPose, q: f64, az: f64, nu: &[f64], nu_em: &mut [f64], st: &mut [[f64; 4]], out: &mut [[f64; 4]],
) -> DiscSample {
    let mu = 1.0 - q * q;
    let rho = q * (2.0 - q * q).sqrt();
    let sin_t = rho * geom.sin_l;
    let cos_t = (1.0 - sin_t * sin_t).sqrt();
    let (sa, ca) = az.sin_cos();
    let p = comb(geom.b1, ca, geom.b2, sa);
    let m = comb(view.s_hat, cos_t, p, sin_t);
    let (d_b, n_cam) = view.to_camera(m);
    // Surface point and local photon direction (gr.emission-angle-*).
    let (sp, cp) = psi.sin_cos();
    let n_hat = comb(ev.r_hat, cp, p, sp);
    let t_hat = comb(ev.r_hat, sp, p, -cp);
    let k_hat = comb(n_hat, mu, t_hat, rho);
    // Shift from the static surface to the camera (gr.frequency-ratio-general).
    let lapse_star = (1.0 - optics.r_g_cm() / optics.star_radius_cm()).sqrt();
    let g = d_b * lapse_star / view.lapse;
    for (e, n) in nu_em.iter_mut().zip(nu) {
        *e = n / g;
    }
    let to_star = |v: V3| [dot(v, pose.axes[0]), dot(v, pose.axes[1]), dot(v, pose.axes[2])];
    surf.radiance(to_star(n_hat), to_star(k_hat), pose.phi_rot, nu_em, st);
    // Polarisation: s = p x r_hat is normal to the ray's plane, hence carried
    // unchanged to the camera's static frame. Boost it, remove the gauge part
    // along the photon momentum, and measure its angle on screen.
    let s = cross(p, ev.r_hat);
    let (f0, fv) = view.boost.forward(0.0, s);
    let t = &view.triad;
    let f = [dot(fv, t[0]), dot(fv, t[1]), dot(fv, t[2])];
    // With K = (1, N) the photon momentum is (1, -N): `forward` carries the
    // time component with the opposite sign, f'0 = -f0.
    let f = comb(f, 1.0, n_cam, -f0);
    let up = unit(comb([0.0, 1.0, 0.0], 1.0, n_cam, -n_cam[1]));
    // (right, up, forward) is a left-handed set, so the cross product of
    // components has the opposite sign of n x up.
    let right = cross(up, n_cam);
    let (c, l) = (dot(f, up), -dot(f, right));
    let (c2, s2) = ((c * c - l * l) / (c * c + l * l), 2.0 * c * l / (c * c + l * l));
    let g3 = g * g * g;
    for (o, i) in out.iter_mut().zip(st.iter()) {
        assert!(i.iter().all(|v| v.is_finite()) && i[0] >= 0.0, "surface radiance {i:?} at n = {n_hat:?}, mu = {mu}, nu_em = {:e}", nu_em[0]);
        // p lies clockwise of s on screen, the frame's angle runs the other way:
        // U changes sign with it, and so does the sense of V (pipeline.stokes-iau,
        // pipeline.polarisation-transport).
        *o = [g3 * i[0], g3 * (i[1] * c2 + i[2] * s2), g3 * (i[1] * s2 - i[2] * c2), -g3 * i[3]];
    }
    DiscSample { n_cam, d_b, cos_theta: cos_t }
}

/// The disc as quadrature points: camera directions, and `nc` fluxes each.
pub struct Cloud {
    pub dirs: Vec<V3>,
    pub flux: Vec<f64>,
}

#[allow(clippy::too_many_arguments)]
impl<const NB: usize> DiscImage<NB> {
    pub fn new(
        cam: &Camera, view: &View, ev: &CameraEvent, optics: &dyn Optics, lens: &dyn RadialLens, table: &LensTable,
        surf: &dyn SurfaceRadiance, pose: &StarPose, nu: &[f64; NB], grid: DiscGrid,
    ) -> (Self, Option<Cloud>) {
        assert!(grid.n_q >= 5 && grid.n_az >= 8 && grid.n_az % 2 == 0, "disc grid too small: {grid:?}");
        let geom = DiscGeom::new(cam, view, table);
        let nb = NB;
        let (nq, naz) = (grid.n_q, grid.n_az);
        let swept = |q: f64| {
            let sin_t = q * (2.0 - q * q).sqrt() * geom.sin_l;
            lens.swept_angle(if q >= 1.0 { lens.theta_limb() } else { sin_t.asin().min(lens.theta_limb()) })
        };
        let eval = |q: f64, psi: f64, az: f64| {
            // At the very centre the ray is the normal and Q, U on the basis of
            // the ray's plane exist only as a limit.
            let q = q.max(1e-6);
            let (mut e, mut st, mut o) = (vec![0.0; nb], vec![[0.0; 4]; nb], vec![[0.0; 4]; nb]);
            let s = sample(&geom, view, ev, optics, psi, surf, pose, q, az, nu, &mut e, &mut st, &mut o);
            (s, o)
        };
        // Solid angle of a quadrature node: dOmega_cam = dOmega_static/D_b^2 and
        // sin(t) dt = sin^2(t_l) mu 2q dq/cos(t).
        let weight = |q: f64, w: f64, daz: f64, cos_t: f64, d_b: f64| {
            w * daz * geom.sin_l * geom.sin_l * (1.0 - q * q) * 2.0 * q / (cos_t * d_b * d_b)
        };
        let daz = 2.0 * PI / naz as f64;
        let q_at = |i: usize| q_of(i as f64 / (nq - 1) as f64);
        let heat = surf.heat(pose.phi_rot).map(|m| {
            let axis = comb(pose.axes[0], m.axis[0], pose.axes[1], m.axis[1]);
            let axis = comb(axis, 1.0, pose.axes[2], m.axis[2]);
            let lapse_star = (1.0 - optics.r_g_cm() / optics.star_radius_cm()).sqrt();
            Heat::new(&m, axis, [ev.r_hat, geom.b1, geom.b2], nu, view.lapse / lapse_star, |t| {
                // sin(psi)/sin(theta) tends to a constant at the centre.
                let q = q_of(t.max(1e-6));
                let psi = swept(q);
                [psi.cos(), psi.sin() / (q * (2.0 - q * q).sqrt() * geom.sin_l)]
            })
        });
        let spot_cosine = |h: &Heat<NB>, q: f64, az: f64| {
            let sin_t = q * (2.0 - q * q).sqrt() * geom.sin_l;
            h.cosine(t_of(1.0 - q * q) as f32, (sin_t * az.cos()) as f32, (sin_t * az.sin()) as f32)
        };
        let psi: Vec<f64> = (0..nq).into_par_iter().map(|i| swept(q_at(i))).collect();
        let nodes: Vec<Vec<[f64; 4]>> =
            (0..nq * naz)
                .into_par_iter()
                .map(|k| {
                    let (q, az) = (q_at(k / naz), (k % naz) as f64 * daz);
                    let (s, mut o) = eval(q, psi[k / naz], az);
                    if let Some(h) = &heat {
                        let p = h.at(spot_cosine(h, q, az), (1.0 / s.d_b) as f32);
                        o.iter_mut().zip(p).for_each(|(o, p)| *o = o.map(|v| v / p as f64));
                        assert!(o.iter().all(|o| o[0].is_finite()), "the heat map has no thermal light where the surface has some: {o:?}, P = {p:?}");
                    }
                    o
                })
                .collect();
        let polarised = nodes.iter().any(|o| o.iter().any(|s| s[1] != 0.0 || s[2] != 0.0 || s[3] != 0.0));
        let nc = if polarised { 4 * nb } else { nb };
        let pick = |o: &[[f64; 4]], c: usize| o[c % nb][c / nb];
        let cols = naz + 3;
        let mut v = vec![0f32; (nq + 1) * cols * nc];
        for i in 0..=nq {
            for j in 0..cols {
                // Row 0 is t = -h: the same point as (h, az + pi).
                let (iq, sh) = if i == 0 { (1, naz / 2) } else { (i - 1, 0) };
                let o = &nodes[iq * naz + (j + naz - 1 + sh) % naz];
                for c in 0..nc {
                    v[(i * cols + j) * nc + c] = pick(o, c) as f32;
                }
            }
        }
        let mut img = DiscImage { geom, heat, polarised, nq, naz, nc, v, flux: vec![], grid_residual: 0.0 };
        // Reference flux and, for a small disc, the cloud: nodes at most 0.35
        // pixel apart, so that the PSF smooths them out.
        let r = geom.radius_px;
        let cloud = r < if img.heat.is_some() { CLOUD_RADIUS_HEAT_PX } else { CLOUD_RADIUS_PX };
        let fit = ((6.4 * r) as usize + 16, naz.max((18.0 * r) as usize));
        // The kink of a temperature map needs more nodes than the PSF does.
        let (n_gl, n_az) = match (cloud, img.heat.is_some()) {
            (true, false) => fit,
            (true, true) => (fit.0.max(64), fit.1.max(256)),
            (false, false) => (40, 2 * naz),
            (false, true) => (grid.flux_nodes, (4 * grid.flux_nodes).max(2 * naz)),
        };
        let gl = gauss_legendre(n_gl);
        let da = 2.0 * PI / n_az as f64;
        let rings: Vec<(Vec<V3>, Vec<f64>)> = gl
            .par_iter()
            .map(|&(q, w)| {
                let (mut dirs, mut f) = (Vec::with_capacity(n_az), Vec::with_capacity(n_az * nc));
                let mut o = vec![0f32; nc];
                let sin_t = q * (2.0 - q * q).sqrt() * geom.sin_l;
                let cos_t = (1.0 - sin_t * sin_t).sqrt();
                for k in 0..n_az {
                    let az = k as f64 * da;
                    let (sa, ca) = az.sin_cos();
                    let (d_b, n) = view.to_camera(comb(view.s_hat, cos_t, comb(geom.b1, ca, geom.b2, sa), sin_t));
                    img.eval(q, az, &mut o);
                    if let Some(h) = &img.heat {
                        let p = h.at(spot_cosine(h, q, az), (1.0 / d_b) as f32);
                        o.chunks_exact_mut(NB).for_each(|o| o.iter_mut().zip(p).for_each(|(o, p)| *o *= p));
                    }
                    let om = weight(q, w, da, cos_t, d_b);
                    dirs.push(n);
                    f.extend(o.iter().map(|v| *v as f64 * om));
                }
                (dirs, f)
            })
            .collect();
        let mut flux = vec![0.0; nc];
        for (_, f) in &rings {
            for p in f.chunks_exact(nc) {
                for (a, b) in flux.iter_mut().zip(p) {
                    *a += b;
                }
            }
        }
        // Independent check of the interpolation: the model itself at 12 x naz/2 nodes.
        let pairs: Vec<Vec<[f64; 2]>> = gauss_legendre(12)
            .par_iter()
            .map(|&(q, w)| {
                let mut f = vec![[0.0; 2]; nb];
                let psi = swept(q);
                let mut i = vec![0f32; nc];
                for k in 0..naz / 2 {
                    let az = 2.0 * k as f64 * daz;
                    let (s, o) = eval(q, psi, az);
                    img.eval(q, az, &mut i);
                    let p = img.heat.as_ref().map_or([1.0; NB], |h| h.at(spot_cosine(h, q, az), (1.0 / s.d_b) as f32));
                    let om = weight(q, w, 2.0 * daz, s.cos_theta, s.d_b);
                    for (b, f) in f.iter_mut().enumerate() {
                        *f = [f[0] + o[b][0] * om, f[1] + (i[b] * p[b]) as f64 * om];
                    }
                }
                f
            })
            .collect();
        for b in 0..nb {
            let sum = |k: usize| pairs.iter().map(|f| f[b][k]).sum::<f64>();
            let (model, grid) = (sum(0), sum(1));
            let e = if model == 0.0 { grid.abs() } else { (grid / model - 1.0).abs() };
            img.grid_residual = img.grid_residual.max(e);
        }
        img.flux = flux;
        let cloud = cloud.then(|| {
            let (d, f): (Vec<_>, Vec<_>) = rings.into_iter().unzip();
            Cloud { dirs: d.concat(), flux: f.concat() }
        });
        (img, cloud)
    }

    /// Interpolate all components at (q, az), az in [-pi, 2 pi].
    #[inline(always)]
    pub fn eval(&self, q: f64, az: f64, out: &mut [f32]) {
        let (i, j, wq, wa) = self.stencil(t_of(1.0 - q * q) as f32, if az < 0.0 { az + 2.0 * PI } else { az } as f32);
        let nc = self.nc;
        out[..nc].fill(0.0);
        for (r, wr) in wq.iter().enumerate() {
            for (k, wk) in wa.iter().enumerate() {
                let base = ((i + r) * (self.naz + 3) + j + k) * nc;
                let w = wr * wk;
                for (o, v) in out[..nc].iter_mut().zip(&self.v[base..base + nc]) {
                    *o = v.mul_add(w, *o);
                }
            }
        }
    }

    #[inline(always)]
    fn stencil(&self, t: f32, az: f32) -> (usize, usize, [f32; 4], [f32; 4]) {
        let uq = t * (self.nq - 1) as f32;
        // First row of the stencil in the padded array.
        let i = (uq as usize).min(self.nq - 3);
        let ua = az * (self.naz as f32 / (2.0 * std::f32::consts::PI));
        let j = (ua as usize).min(self.naz - 1);
        (i, j, lagrange(uq - i as f32), lagrange(ua - j as f32))
    }

    /// The same for `NS` blocks of `NB` components, `nc = NS * NB`.
    #[inline(always)]
    pub fn eval_blocks<const NS: usize>(&self, t: f32, az: f32) -> [[f32; NB]; NS] {
        assert_eq!(self.nc, NS * NB);
        let (i, j, wq, wa) = self.stencil(t, az);
        let stride = (self.naz + 3) * self.nc;
        let w: [[f32; 4]; 4] = wq.map(|r| wa.map(|k| k * r));
        let mut o = [[0f32; NB]; NS];
        for (s, o) in o.iter_mut().enumerate() {
            for (r, w) in w.iter().enumerate() {
                let row = &self.v[(i + r) * stride + j * self.nc..][..4 * NS * NB];
                let v = |k: usize| -> &[f32; NB] { row[(k * NS + s) * NB..][..NB].try_into().unwrap() };
                let t = blend([v(0), v(1), v(2), v(3)], *w);
                axpy(o, &t, 1.0);
            }
        }
        o
    }

    /// Mean over a cell (polygon in normalised gnomonic coordinates) of the
    /// disc's image, zero outside the limb. `step`: plane size of a pixel.
    pub fn limb_cell<const NS: usize>(&self, view: &View, poly: &[(f64, f64); 4], step: f64) -> [[f32; NB]; NS] {
        let mut out = [[0f32; NB]; NS];
        let Some(m) = limb::cell_moments(poly, step) else { return out };
        let area = limb::polygon_area(poly);
        if m.area <= 1e-14 * area {
            return out;
        }
        // Evaluate at the centroid of the covered part, which lies in the disc.
        let (cx, cy) = (m.mx / m.area, m.my / m.area);
        let h_c = (1.0 - cx * cx - cy * cy).max(0.0).sqrt();
        let g = &self.geom;
        let spot = |x: f64, y: f64| g.spot(view, unit(add(g.axis, scale(comb(g.e1, x, g.e2, y), g.tan_c))));
        let p = spot(cx, cy);
        let mu_c = p.mu;
        let az = azimuth(p.y as f32, p.x as f32);
        let mut take = |t: f64, w: f64, k: Option<[f32; NB]>| {
            for (o, v) in out.iter_mut().zip(self.eval_blocks::<NS>(t as f32, az)) {
                axpy(o, &k.map_or(v, |k| std::array::from_fn(|b| v[b] * k[b])), w as f32);
            }
        };
        let a0 = m.area / area;
        let e = p.e as f32;
        // Cosine to the axis of the temperature map at emission cosine mu, the
        // centroid's azimuth turned by the small angle d.
        let cosine = |h: &Heat<NB>, mu: f64, d: f64| {
            let k = ((1.0 - mu) * (1.0 + mu)).max(0.0).sqrt() * g.sin_l / p.x.hypot(p.y).max(1e-30);
            h.cosine(t_of(mu) as f32, ((p.x - d * p.y) * k) as f32, ((p.y + d * p.x) * k) as f32)
        };
        if !(h_c > 1e-5) {
            // A sliver of vanishing width: grazing emission. Tested first, so
            // that no 0/0 arises.
            take(1.0, a0, self.heat.as_ref().map(|h| h.at(cosine(h, 0.0, 0.0), e)));
            return out;
        }
        let (side, rho) = (area.sqrt(), cx.hypot(cy));
        if let Some(h) = &self.heat
            && side > SHARP_CELL
            && Heat::<NB>::bends(cosine(h, mu_c, 0.0), 1.3 * (side / mu_c.max(side.sqrt())) as f32)
        {
            // The kink crosses a cell that is large on a small star: quarter it.
            let m = |a: (f64, f64), b: (f64, f64)| (0.5 * (a.0 + b.0), 0.5 * (a.1 + b.1));
            let c = m(m(poly[0], poly[2]), m(poly[1], poly[3]));
            for k in 0..4 {
                let (p, q, r) = (poly[(k + 3) % 4], poly[k], poly[(k + 1) % 4]);
                for (o, v) in out.iter_mut().zip(self.limb_cell::<NS>(view, &[m(p, q), q, m(q, r), c], step)) {
                    axpy(o, &v, 0.25);
                }
            }
            return out;
        }
        // The turn of the cosine along the sides of the cell. A kink parallel to
        // a side then stays outside the cells beside it.
        let across = |h: &Heat<NB>| {
            let at = |p: Spot| h.cosine(t_of(p.mu) as f32, p.x as f32, p.y as f32);
            let mid = |i: usize, j: usize| at(spot(0.5 * (poly[i].0 + poly[j].0), 0.5 * (poly[i].1 + poly[j].1)));
            h.mean(at(p), mid(1, 2) - mid(3, 0), mid(2, 3) - mid(0, 1), e)
        };
        if let Some(h) = &self.heat
            && rho < 2.0 * side
        {
            // No azimuth to speak of.
            take(t_of(mu_c), a0, Some(across(h)));
            return out;
        }
        // mu = S h with S constant over the cell: mean and variance of mu in
        // closed form. Two nodes with the same mean and variance integrate
        // every quadratic in mu exactly.
        let s = mu_c / h_c;
        let mean = m.h1 / m.area * s;
        let sd = (m.h2 / m.area * s * s - mean * mean).max(0.0).sqrt();
        let mu = [(mean - sd).clamp(0.0, 1.0), (mean + sd).clamp(0.0, 1.0)];
        // Each node stands for half of the cell in radius (a uniform spread of
        // variance sd^2 is sqrt(12) sd wide) and for all of it in azimuth.
        let heat = self.heat.as_ref().map(|h| {
            let c = mu.map(|mu| cosine(h, mu, 0.0));
            let d = 0.5 * side / rho;
            let b = mu.map(|mu| cosine(h, mu, d) - cosine(h, mu, -d));
            let mid = 0.5 * (c[0] + c[1]);
            if !Heat::<NB>::bends(mid, 2.0 * (c[1] - c[0]).abs() + b[0].abs().max(b[1].abs())) {
                // Two nodes with the mean and variance of c over the cell.
                let half = 0.5 * (c[1] - c[0]);
                let r = half.mul_add(half, b[0] * b[1] / 12.0).max(0.0).sqrt().copysign(half);
                return [mid - r, mid + r].map(|c| h.at(c, e));
            }
            // Halves of the cell meet in its middle, a quarter of its width
            // from their centres, where the nodes stand 1/sqrt(12) of it away.
            let f = 0.75f32.sqrt();
            let mut p = [0, 1].map(|k| h.mean(f.mul_add(c[k] - mid, mid), f * (c[1] - c[0]), b[k], e));
            if side < 0.03 * h_c * h_c && a0 > 1.0 - 1e-9 {
                // Clear of the limb the cosine is linear over the cell: its
                // sides give the mean, the halves only their difference.
                let all = across(h);
                for k in 0..NB {
                    let d = all[k] - 0.5 * (p[0][k] + p[1][k]);
                    p[0][k] += d;
                    p[1][k] += d;
                }
            }
            p
        });
        for k in 0..2 {
            take(t_of(mu[k]), 0.5 * a0, heat.map(|h| h[k]));
        }
        out
    }
}

/// Weights of the 4-point Lagrange cubic at t in [0, 1) between nodes 0 and 1
/// of (-1, 0, 1, 2), with unit sum after rounding. At the limb t may reach 2.
#[inline(always)]
fn lagrange(t: f32) -> [f32; 4] {
    let (a, b, c) = (t + 1.0, t - 1.0, t - 2.0);
    let (w0, w2, w3) = (-t * b * c / 6.0, -a * t * c * 0.5, a * t * b / 6.0);
    [w0, 1.0 - (w0 + w2 + w3), w2, w3]
}

/// atan2(y, x) in [0, 2 pi), f32, branch-free; error below 3e-7 rad.
#[inline(always)]
pub fn azimuth(y: f32, x: f32) -> f32 {
    use std::f32::consts::PI;
    let (ax, ay) = (x.abs(), y.abs());
    let (lo, hi) = (ax.min(ay), ax.max(ay));
    let a = lo / hi.max(1e-30);
    // atan a = 2 atan(a/(1 + sqrt(1 + a^2))), argument below tan(pi/8).
    let h = a / (1.0 + a.mul_add(a, 1.0).sqrt());
    let q = h * h;
    let p = q.mul_add(q.mul_add(q.mul_add(q.mul_add(q.mul_add(-1.0 / 11.0, 1.0 / 9.0), -1.0 / 7.0), 1.0 / 5.0), -1.0 / 3.0), 1.0);
    let t = 2.0 * h * p;
    let t = if ay > ax { 0.5 * PI - t } else { t };
    let t = if x < 0.0 { PI - t } else { t };
    if y < 0.0 { 2.0 * PI - t } else { t }
}

/// Linear forms of (1, N') that give the static-frame components of a camera
/// direction along (b1, b2, s_hat), and nu_static/nu_cam.
#[derive(Clone, Copy, Debug)]
pub struct RowForms {
    /// [coefficient of 1, right, up, forward] for e, x, y, c.
    f: [[f64; 4]; 4],
}

impl RowForms {
    pub fn new(geom: &DiscGeom, view: &View) -> Self {
        let col = |k0: f64, n: V3| {
            let v = add(comb(view.triad[0], n[0], view.triad[1], n[1]), scale(view.triad[2], n[2]));
            let (e, w) = view.boost.inverse(k0, v);
            [e, dot(w, geom.b1), dot(w, geom.b2), dot(w, view.s_hat)]
        };
        let c = [col(1.0, [0.0; 3]), col(0.0, [1.0, 0.0, 0.0]), col(0.0, [0.0, 1.0, 0.0]), col(0.0, [0.0, 0.0, 1.0])];
        RowForms { f: std::array::from_fn(|r| std::array::from_fn(|k| c[k][r])) }
    }
}

/// Longest raster row.
pub const ROW: usize = 160;

/// Per-row scratch: plane radius squared and grid coordinates of each pixel centre.
pub struct RowGeom {
    pub r2: [f32; ROW],
    pub t: [f32; ROW],
    pub az: [f32; ROW],
    /// As in [`Spot`].
    pub x: [f32; ROW],
    pub y: [f32; ROW],
    pub e: [f32; ROW],
}

impl DiscGeom {
    /// Fill the row for the `n` pixel centres starting at (x, y).
    #[inline(always)]
    pub fn row(&self, cam: &Camera, rf: &RowForms, x: f64, y: f64, n: usize, out: &mut RowGeom) {
        let (mut nx, mut ny, mut nz) = ([0f64; ROW], [0f64; ROW], [0f64; ROW]);
        match cam.projection {
            crate::camera::Projection::Pinhole => {
                let (dx0, dy, f) = (x - 0.5 * cam.width as f64, 0.5 * cam.height as f64 - y, cam.f_px);
                for i in 0..n {
                    let dx = dx0 + i as f64;
                    let k = 1.0 / (dx * dx + dy * dy + f * f).sqrt();
                    (nx[i], ny[i], nz[i]) = (dx * k, dy * k, f * k);
                }
            }
            crate::camera::Projection::Equidistant => {
                for i in 0..n {
                    [nx[i], ny[i], nz[i]] = cam.ray(x + i as f64, y);
                }
            }
        }
        let (a, b, c) = (self.e1, self.e2, self.axis);
        let lin = |k: usize, i: usize| rf.f[k][0] + rf.f[k][1] * nx[i] + rf.f[k][2] * ny[i] + rf.f[k][3] * nz[i];
        let isl = 1.0 / self.sin_l;
        for i in 0..n {
            let z = (nx[i] * c[0] + ny[i] * c[1] + nz[i] * c[2]) * self.tan_c;
            let u = nx[i] * a[0] + ny[i] * a[1] + nz[i] * a[2];
            let v = nx[i] * b[0] + ny[i] * b[1] + nz[i] * b[2];
            // Behind the gnomonic plane: far outside the limb.
            out.r2[i] = if z > 0.05 * self.tan_c { ((u * u + v * v) / (z * z)) as f32 } else { f32::MAX };
            let d = 1.0 / lin(0, i);
            let cs = lin(3, i) * d;
            let mu = ((cs - self.cos_l) * (cs + self.cos_l)).max(0.0).sqrt() * isl;
            out.t[i] = ((1.0 - mu).max(0.0).sqrt() / (1.0 + mu.sqrt())) as f32;
            (out.x[i], out.y[i], out.e[i]) = ((lin(1, i) * d) as f32, (lin(2, i) * d) as f32, lin(0, i) as f32);
            out.az[i] = azimuth(out.y[i], out.x[i]);
        }
    }
}
