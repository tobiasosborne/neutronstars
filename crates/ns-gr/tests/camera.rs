//! The camera by itself: projections, their area element, turning, and the
//! phase of the star at late times.
use ns_gr::{camera::*, exact, frame::*, orbit::CameraEvent, real::Dd, reference, star::Star, vec3::*};

mod common;
use common::*;

const X: V3 = [1.0, 0.0, 0.0];
const Y: V3 = [0.0, 1.0, 0.0];
const Z: V3 = [0.0, 0.0, 1.0];

fn sub(a: V3, b: V3) -> V3 {
    add(a, scale(b, -1.0))
}
/// At rest above the north pole, looking down: axes X, Y, -Z.
fn camera(projection: Projection, w: u32, h: u32) -> Camera {
    let s = Star::new(GM_SUN * 1.4, 1.2e6);
    Camera::from_event(&s, CameraEvent::static_at(&s, 1e8, Z), X, Y, projection, w, h)
}

/// `dOmega/dA = |dn/dx x dn/dy|` by central differences of `sight`, and the
/// closed form `sin t/(t f^2)` where differences have no digits left.
#[test]
fn area_element_of_a_pixel() {
    let mut rng = Rng(5);
    let mut worst = [0f64; 2];
    for (k, p) in [Projection::Pinhole { f_px: 700.0 }, Projection::Equidistant { f_px: 700.0 }].into_iter().enumerate() {
        let cam = camera(p, 1920, 1080);
        for _ in 0..2000 {
            let (x, y, h) = (rng.range(0.0, 1920.0), rng.range(0.0, 1080.0), 0.05);
            let d = |a: V3, b: V3| scale(sub(a, b), 0.5 / h);
            let (dx, dy) = (d(cam.sight(x + h, y), cam.sight(x - h, y)), d(cam.sight(x, y + h), cam.sight(x, y - h)));
            worst[k] = worst[k].max((cam.pixel_solid_angle(x, y) / norm(cross(dx, dy)) - 1.0).abs());
        }
    }
    println!("area element against differences: pinhole {:.1e}, equidistant {:.1e} (tolerance 1e-8)", worst[0], worst[1]);
    assert!(worst.iter().all(|w| *w < 1e-8));
    let cam = camera(Projection::Equidistant { f_px: 1.0 }, 1, 1);
    let mut near = 0f64;
    for t in [1e-9, 1e-6, 0.5e-4, 0.999e-4, 1.001e-4, 0.3, 0.7] {
        near = near.max((cam.pixel_solid_angle(0.5 + t, 0.5) - (t.sin() / t)).abs());
    }
    println!("equidistant near the axis: |sin t/t - ours| <= {near:.1e} (tolerance 2e-16)");
    assert!(near <= 2e-16 && cam.pixel_solid_angle(0.5, 0.5) == 1.0);
}

#[test]
fn projections_return() {
    let mut rng = Rng(6);
    let mut worst = 0f64;
    for p in [Projection::Pinhole { f_px: 700.0 }, Projection::Equidistant { f_px: 400.0 }] {
        let cam = camera(p, 1920, 1080);
        assert_eq!((cam.size(), cam.projection()), ((1920, 1080), p));
        assert_eq!(cam.sight(960.0, 540.0), Z);
        assert_eq!(cam.project(Z), Some((960.0, 540.0)));
        assert_eq!(cam.project([0.0, 0.0, -1.0]), None);
        // y grows down, up is positive
        assert!(cam.sight(961.0, 540.0)[0] > 0.0 && cam.sight(960.0, 539.0)[1] > 0.0);
        for _ in 0..2000 {
            let (x, y) = (rng.range(0.0, 1920.0), rng.range(0.0, 1080.0));
            let n = cam.sight(x, y);
            let (u, v) = cam.project(n).unwrap();
            worst = worst.max((u - x).abs()).max((v - y).abs()).max((norm(n) - 1.0).abs());
            if let Projection::Equidistant { f_px } = p {
                worst = worst.max((angle(n, Z) - (x - 960.0).hypot(y - 540.0) / f_px).abs());
            }
        }
    }
    println!("pixel -> sight -> pixel: {worst:.1e} px (tolerance 5e-12)");
    assert!(worst < 5e-12);
    // behind the camera: only the equidistant image has a place for it
    let back = unit([0.3, 0.1, -1.0], "n");
    assert_eq!(camera(Projection::Pinhole { f_px: 700.0 }, 9, 9).project(back), None);
    assert!(camera(Projection::Equidistant { f_px: 400.0 }, 9, 9).project(back).is_some());
}

/// `turned`: the axis is `n`, of any length; the new up is the old one without
/// its part along `n`, or the old forward when that would leave nothing.
#[test]
fn turned_cameras() {
    let cam = camera(Projection::Pinhole { f_px: 700.0 }, 9, 9);
    let mut worst = 0f64;
    for (n, hint) in [
        ([0.1, 0.2, 1.0], Y),
        ([-1.0, 0.0, 0.0], Y),
        ([0.0, 0.0, -1.0], Y),
        ([0.0, 0.85, (1.0f64 - 0.85 * 0.85).sqrt()], Y),
        ([1.6, 1.2, 0.0], Y),   // length 2, 0.6 of it up
        ([0.03, 0.04, 0.0], Y), // length 0.05, 0.8 of it up
        ([0.0, 0.95, (1.0f64 - 0.95 * 0.95).sqrt()], Z),
        ([0.0, 1.0, 0.0], Z),
        ([0.0, -3.0, 0.1], Z),
    ] {
        let t = cam.turned(n);
        let w = |a: V3| [a[0], a[1], -a[2]];
        let (f, hint) = (unit(w(n), "n"), w(hint));
        let up = unit(sub(hint, scale(f, dot(hint, f))), "up");
                let mid = t.static_sight(4.5, 4.5);
        let above = t.static_sight(4.5, 4.5 - 700.0); // (up + forward)/sqrt 2
        let right = t.static_sight(4.5 + 700.0, 4.5);
        let s = std::f64::consts::FRAC_1_SQRT_2;
        for (got, want) in [
            (mid, f),
            (above, scale(add(up, f), s)),
            (right, scale(add(cross(f, up), f), s)),
        ] {
            worst = worst.max(norm(sub(got, want)));
        }
    }
    println!("axes of turned cameras: {worst:.1e} (tolerance 1e-15)");
    assert!(worst < 1e-15);
}

/// Angles below 1e-17 of the whole circle take a linear formula.
#[test]
fn almost_radial_rays() {
    let (rg, r) = (4.0e5, 1.2e6);
    let u: f64 = rg / r;
    let mut worst = 0f64;
    for out in [2.0e6, 1e12, f64::INFINITY] {
        let slope = (1.0 - r / out) / (1.0 - u).sqrt(); // b (1/r - 1/out)
        for alpha in [1e-9, 1e-15, 3e-17, 1e-18, 1e-30] {
            worst = worst.max((exact::deflection(rg, r, alpha, out) / (alpha * slope) - 1.0).abs());
        }
    }
    // xi = pi - e: psi = e/sqrt(1 - u), straight up and out
    for e in [1e-9, 1e-15, 1e-18, 1e-30] {
        let want = e / (1.0 - u).sqrt();
        let got = exact::sweep(Dd::new(rg) / Dd::new(r), Dd::new(e), Dd::new(-1.0) + Dd::new(0.5 * e * e)).hi;
        worst = worst.max((got / want - 1.0).abs());
    }
    assert_eq!(exact::sweep(Dd::new(0.3), Dd::new(0.0), Dd::new(-1.0)).hi, 0.0, "straight up");
    println!("rays within 1e-9 of the radial one: relative error of the sweep {worst:.1e} (tolerance 1e-15)");
    assert!(worst < 1e-15);
}

/// A year after periastron the star has turned by 2.8e7 rad: the phase must
/// be reduced before it is rounded.
#[test]
fn phase_at_late_times() {
    let star = Star::new(GM_SUN * 1.33, 1.2e6).with_spin([0.3, 0.2, 1.0], X, 0.8905747);
    let mut worst = [0f64; 2];
    let mut run = Run::new();
    let mut run32 = Run32::new();
    for t in [-3.15e7, -10.0, 3.6, 1e5, 3.15e7, 3.15e10] {
        let mut ev = CameraEvent::static_at(&star, 1e7, Z);
        ev.t = t;
        let cam = Camera::from_event(&star, ev, X, Y, Projection::Pinhole { f_px: 3000.0 }, 640, 480);
        let f = Frame::new(&star, &cam);
        let (c, c32) = (f.certificate(), f.certificate32());
        f.trace_run(260, 200, RUN, &mut run);
        f.trace_run32(260, 200, RUN, &mut run32);
        assert_eq!((run.hits, run32.hits), (RUN, RUN));
        for i in (0..RUN).step_by(9) {
            let want = reference::trace(&star, &cam, 260.5 + i as f64, 200.5);
            let off = |lon: f64| ((lon - want.lon + 9.0 * std::f64::consts::PI).rem_euclid(std::f64::consts::TAU) - std::f64::consts::PI).abs() * want.colat.sin();
            worst[0] = worst[0].max(off(run.lon[i]) / c.angles);
            worst[1] = worst[1].max(off(run32.lon[i] as f64) / c32.angles);
            assert!(run.lon[i].abs() <= std::f64::consts::PI);
        }
    }
    println!("longitude up to 1000 years from periastron: {:.2} and {:.2} of the certificate", worst[0], worst[1]);
    assert!(worst.iter().all(|w| *w < 0.5));
}
