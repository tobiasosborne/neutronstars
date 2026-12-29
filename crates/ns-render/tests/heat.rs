//! Temperature maps evaluated per pixel, against the same star without the map.
mod common;
use common::*;
use ns_render::disc::*;
use ns_render::math::*;
use ns_core::spectral::planck_nu;
use ns_render::surface::HeatMap;
use ns_render::*;

/// A star whose temperature depends on n.axis and whose emissivity depends on
/// direction, with all four Stokes components. MOCK.
struct Mapped {
    axis: V3,
    t: fn(f64) -> f64,
    split: bool,
}
impl SurfaceRadiance for Mapped {
    fn source(&self) -> Provenance {
        Provenance::new("MOCK mapped star", &[])
    }
    fn radiance(&self, n: V3, k: V3, _phi: f64, nu: &[f64], out: &mut [[f64; 4]]) {
        let (mu, t) = (dot(n, k).clamp(0.0, 1.0), (self.t)(dot(n, self.axis)));
        let p = (1.0 - mu * mu) * (0.3 + 0.1 * n[0]);
        for (nu, o) in nu.iter().zip(out) {
            let i = (0.6 + 0.4 * mu) * planck_nu(*nu, t);
            *o = [i, i * p, -0.5 * i * p, 0.2 * i * mu];
        }
    }
    fn heat(&self, _phi: f64) -> Option<HeatMap<'_>> {
        self.split.then(|| HeatMap { axis: self.axis, t: Box::new(self.t) })
    }
}

fn smooth(c: f64) -> f64 {
    5e4 * (1.0 + 0.5 * c + 0.3 * c * c)
}
fn cusp(c: f64) -> f64 {
    5e4 * (0.02 + c.abs().sqrt()).sqrt()
}
/// The power with which conduction along a dipole's field lines lets T fall
/// towards the magnetic equator (T^4 ~ c^2), on a small floor.
fn dipole(c: f64) -> f64 {
    7e4 * (0.03 + c.abs().sqrt())
}
fn optics(r: f64) -> ToyOptics {
    ToyOptics { flat: flat(r, 0.35), rg_over_r: 0.04, r_g: 4e5 }
}
/// Limb radius of 150 px at 1e7 cm.
fn camera() -> Camera {
    cam(480, 360, 25.0)
}

#[test]
fn a_smooth_map_changes_nothing() {
    let (o, c) = (optics(1e7), camera());
    let axis = unit([0.4, 0.7, -0.6]);
    let frame = |split, grid| {
        let s = Mapped { axis, t: smooth, split };
        let mut sc = scene(&o, &s, None, None);
        sc.disc_grid = DiscGrid { n_q: grid, n_az: 2 * grid - 2, ..Default::default() };
        render_frame(&sc, &c, 0.0, &NU8)
    };
    let (a, b) = (frame(false, 257), frame(true, 257));
    assert_eq!(a.report.star_mode, "raster");
    let top = a.i.iter().copied().fold(0f32, f32::max);
    let worst = |x: &[f32], y: &[f32]| x.iter().zip(y).map(|(x, y)| (x - y).abs() / top).fold(0f32, f32::max);
    let (pa, pb) = (a.quv.as_ref().unwrap(), b.quv.as_ref().unwrap());
    let (ei, ep) = (worst(&a.i, &b.i), worst(&pa.v, &pb.v));
    println!("limb radius {:.0} px: map per pixel against map in the grid, largest difference over I_max: I {ei:.1e}, QUV {ep:.1e} (tol 2e-5)", a.report.star_radius_px);
    assert!(ei < 2e-5 && ep < 2e-5);
}

/// Midpoint samples of the radiance itself, PSF included, across the cusp.
fn cusp_error(tilt: [f64; 3], pixels: impl Fn((f64, f64)) -> Vec<(usize, usize)>) -> (usize, f64) {
    let (o, c) = (optics(1e7), camera());
    let ev = o.event(0.0);
    let axis = unit(add(comb(ev.r_hat, tilt[0], ev.orbit_normal, tilt[1]), scale(cross(ev.r_hat, ev.orbit_normal), tilt[2])));
    let s = Mapped { axis, t: cusp, split: true };
    let sc = scene(&o, &s, None, None);
    let f = render_frame(&sc, &c, 0.0, &NU8);
    // The same star, its temperature drawn from the geometry of `spot`.
    let view = camera::View::new(&c, &ev);
    let lens = o.lens(ev.r_cm);
    let geom = DiscGeom::new(&c, &view, &lens::LensTable::new(&*lens));
    let top = f.i.iter().copied().fold(0f32, f32::max) as f64;
    let (mut worst, mut across) = (0f64, 0);
    for (x, y) in pixels(geom.center_px.unwrap()) {
        const N: usize = 64;
        let (mut sum, mut lo, mut hi) = (0.0, f64::MAX, f64::MIN);
        for j in 0..4 * N {
            for i in 0..4 * N {
                let (u, v) = ((i as f64 + 0.5) / N as f64 - 2.0, (j as f64 + 0.5) / N as f64 - 2.0);
                let w = bspline(u) * bspline(v) / (N * N) as f64;
                let k = c.ray(x as f64 + 0.5 + u, y as f64 + 0.5 + v);
                let (d, m) = view.to_static(k);
                // Straight up from the sight line to the surface.
                let theta = (-dot(m, ev.r_hat)).acos();
                let mu = (1.0 - (theta.sin() / geom.sin_l).powi(2)).max(0.0).sqrt();
                let psi = lens.swept_angle(theta);
                let side = unit(comb(m, 1.0, ev.r_hat, theta.cos()));
                let n = comb(ev.r_hat, psi.cos(), side, psi.sin());
                let ct = dot(n, axis);
                (lo, hi) = (lo.min(ct), hi.max(ct));
                // d = nu_cam/nu_static
                let g = (1.0 - o.r_g_cm() / o.star_radius_cm()).sqrt() / ev.lapse * d;
                let nu_em = NU8[2] / g;
                sum += w * (0.6 + 0.4 * mu) * planck_nu(nu_em, cusp(ct)) * g.powi(3);
            }
        }
        let got = f.i[(y * c.width + x) * 8 + 2] as f64;
        across += (lo < 0.0 && hi > 0.0) as usize;
        worst = worst.max((got - sum).abs() / top);
    }
    (across, worst)
}

#[test]
fn a_cusp_is_averaged_over_its_pixels() {
    // A slanted column of pixels, and the middle of the disc, where cells have
    // no azimuth, with the cusp running through it in three directions.
    let column = |(cx, cy): (f64, f64)| ((cy - 100.0) as usize..(cy + 100.0) as usize).step_by(3).map(|y| (cx as usize + 13 + y / 9, y)).collect::<Vec<_>>();
    let middle = |(cx, cy): (f64, f64)| (0..25).map(|k| (cx as usize + k % 5 - 2, cy as usize + k / 5 - 2)).collect::<Vec<_>>();
    // Pixels half way to the limb, the cusp along their rows: the worst case,
    // because the weight of the PSF is constant over each half-pixel cell. The
    // error then swings with the place of the cusp in its cell, to 3e-4 for
    // this cusp, which is steeper than heat conduction makes it.
    let rows = |(cx, cy): (f64, f64)| (0..8).flat_map(|k| (0..60).step_by(3).map(move |j| (cx as usize + 40 + k, cy as usize - 30 + j))).collect::<Vec<_>>();
    let mut cases = vec![("column", cusp_error([0.25, 0.7, 0.7], column), 1e-4), ("rows", cusp_error([0.2, 1.0, 0.0], rows), 4e-4), ("rows", cusp_error([-0.2, 1.0, 0.0], rows), 4e-4)];
    for tilt in [[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [0.003, 0.8, -0.6]] {
        cases.push(("middle", cusp_error(tilt, middle), 1e-4));
    }
    for (name, (across, worst), tol) in cases {
        println!("{name}: {across} pixels across the cusp, largest error {worst:.1e} of the peak (tol {tol:.0e})");
        assert!(across > 0 && worst < tol);
    }
}

fn bspline(x: f64) -> f64 {
    let a = x.abs();
    if a < 1.0 { 2.0 / 3.0 - a * a + 0.5 * a * a * a } else if a < 2.0 { (2.0 - a).powi(3) / 6.0 } else { 0.0 }
}

#[test]
fn flux_is_the_same_on_both_sides_of_the_switch() {
    // A narrow field: the PSF smooths radiance, so flux is exact to 1/f^2.
    let c = cam(480, 360, 4.0);
    let axis = unit([0.4, 0.7, -0.6]);
    // `cusp` falls as |c|^(1/4), steeper than heat conduction gives.
    for (law, t, tol) in [("T ~ |c|^(1/2)", dipole as fn(f64) -> f64, 1e-6), ("T ~ |c|^(1/4)", cusp, 2e-6)] {
        let s = Mapped { axis, t, split: true };
        let at = |r: f64| {
            let o = optics(r);
            let mut sc = scene(&o, &s, None, None);
            sc.disc_grid.flux_nodes = 768;
            render_frame(&sc, &c, 0.0, &NU8).report
        };
        let (mut near, mut far) = (1e7, 1e9);
        for _ in 0..60 {
            let m = 0.5 * (near + far);
            if at_radius(&c, m) >= CLOUD_RADIUS_HEAT_PX { near = m } else { far = m }
        }
        let (a, b) = (at(near), at(far));
        assert_eq!((&*a.star_mode, &*b.star_mode), ("raster", "cloud"));
        for (name, x, y) in [("disc over its quadrature", a.star_flux_image[2], a.star_flux[2]), ("points over their quadrature", b.star_flux_image[2], b.star_flux[2]), ("disc over points", a.star_flux_image[2], b.star_flux_image[2])] {
            println!("{law}, {:.3} px, {name} - 1 = {:.1e} (tol {tol:.0e})", a.star_radius_px, x / y - 1.0);
            assert!((x / y - 1.0).abs() < tol);
        }
    }
}

fn at_radius(c: &Camera, r: f64) -> f64 {
    let o = optics(r);
    let ev = o.event(0.0);
    DiscGeom::new(c, &camera::View::new(c, &ev), &lens::LensTable::new(&*o.lens(ev.r_cm))).radius_px
}
