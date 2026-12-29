//! Places where a certificate once failed: an independent review found every
//! one of these by measurement (worklog 2026-12-28-gr, 04:11).
mod common;
use common::Rng;
use ns_gr::{camera::*, exact::Ends, frame::*, orbit::CameraEvent, real::{Dd, Real}, reference, star::Star, vec3::*};
use std::f64::consts::{PI, TAU};

const R: f64 = 1.2e6;
fn star(comp: f64) -> Star {
    Star::new(0.5 * ns_gr::exact::C_CGS.powi(2) * R / comp, R)
}
fn event(s: &Star, r: f64, pos: V3, vel: V3) -> CameraEvent {
    let mut ev = CameraEvent::static_at(s, r, pos);
    ev.velocity = vel;
    ev.gamma = 1.0 / (1.0 - dot(vel, vel)).sqrt();
    ev
}
const X: V3 = [1.0, 0.0, 0.0];
const Y: V3 = [0.0, 1.0, 0.0];
const Z: V3 = [0.0, 0.0, 1.0];
/// Static camera on the x axis looking at the star, `up` = z.
fn facing(s: &Star, r: f64, projection: Projection, w: u32, h: u32) -> Camera {
    Camera::from_event(s, event(s, r, X, [0.0; 3]), Y, Z, projection, w, h)
}
fn pinhole(f_px: f64) -> Projection {
    Projection::Pinhole { f_px }
}
fn gap(a: V3, b: V3) -> f64 {
    norm(add(a, scale(b, -1.0)))
}

/// `kappa = sin(angular radius)` of the star for a static camera.
fn kappa(s: &Star, r: f64) -> f64 {
    s.b_max() / (r / (1.0 - s.r_g() / r).sqrt())
}
/// Exact angle between a static sight line and the limb, rad, positive on the
/// sky side; `n` in camera axes, `[right, up]` static directions.
fn beyond_limb(s: &Star, ev: &CameraEvent, [right, up]: [V3; 2], n: [Dd; 3]) -> f64 {
    let dd = |a: V3| a.map(Dd::new);
    let right = unit(dd(right), "right");
    let up = unit_orthogonal(dd(up), right, "up");
    let k = unit(combine(n[0], right, n[1], up, n[2], cross(up, right)), "sight");
    let pos = unit(dd(ev.position), "position");
    let c = -dot(k, pos);
    let sx = norm(add(k, scale(pos, c)));
    let e = Ends::new(s.r_g(), s.radius(), ev.r);
    let kap = Ends::rtq(e.vc) / Ends::rtq(e.vr);
    let cl = e.one_minus_kappa2().sqrt();
    (sx * cl - c * kap).hi.atan2((c * cl + sx * kap).hi)
}

#[test]
fn polarisation_at_the_centre_of_the_disc() {
    let mut worst = 0f64;
    for omega in [0.0, 0.9] {
        let s = star(3.0).with_spin([0.3, 0.2, 1.0], X, omega);
        let cam = facing(&s, 5.0 * R, pinhole(3000.0), 1921, 1081);
        let f = Frame::new(&s, &cam);
        let (c, kap) = (f.certificate(), kappa(&s, 5.0 * R));
        let mut run = Run::new();
        for q in [1e-13, 1e-12, 1e-11, 1e-10, 5e-10, 7e-10, 2e-9, 1e-6] {
            for a in [0.7, 2.0, 4.4] {
                let n = [q * kap * f64::cos(a), q * kap * f64::sin(a), 1.0];
                f.trace_sights(&[unit(n, "n")], &mut run);
                let w = reference::trace_sight(&s, &cam, n);
                // sin of the emission angle from the vector: 1 - cos^2 has lost it
                let sin_em = norm(cross(w.k_body, w.dir));
                // the azimuth of the displaced sight line and the lean of the light in it
                let turn = c.shift_star / (q * kap) * (1.0 + (q / sin_em).max(1.0));
                let e = (run.pol[0][0] - w.pol[0]).hypot(run.pol[1][0] - w.pol[1]);
                worst = worst.max(e / (c.pol / sin_em + 2.0 * turn));
            }
        }
    }
    println!("polarisation down to 1e-13 limb radii from the centre: largest error {worst:.2e} of the certificate, tol 1");
    assert!(worst <= 1.0);
}

/// The camera on the spin axis moves along it: the disc centre is the pole, and
/// one pixel of the row falls on it exactly.
#[test]
fn a_pixel_on_the_spin_pole() {
    let (mut nan, mut n, mut worst) = (0, 0, 0f64);
    let mut rng = Rng(1);
    let mut run = Run32::new();
    let given = (4.19644743343066, 8.862973361765297, 768.0, 0.680020590167719);
    for t in 0..3000 {
        let (comp, x, f_px, b) = if t == 0 {
            given
        } else {
            (rng.range(1.6, 6.0), 5.0 * 10f64.powf(rng.u()), [700.0, 768.0, 800.0, 1000.0, 1024.0][t % 5], rng.range(0.3, 0.95))
        };
        let s = star(comp);
        let cam = Camera::from_event(&s, event(&s, x * R, Z, [0.0, 0.0, b]), X, Y, pinhole(f_px), 641, 481);
        let f = Frame::new(&s, &cam);
        for i0 in [289, 257, 225] {
            f.trace_run32(i0, 240, 128, &mut run);
            n += 128;
            nan += (0..128).filter(|&i| !(run.colat[i] + run.lon[i] + run.pol[0][i] + run.pol[1][i]).is_finite()).count();
        }
        if t % 100 == 0 {
            let i = (321 - 225) as usize;
            worst = worst.max((run.colat[i] as f64 - reference::trace(&s, &cam, 321.5, 240.5).colat).abs());
        }
    }
    println!("{nan} of {n} pixels are not numbers; colatitude next to the pole within {worst:.1e} rad, tol 2e-5");
    assert!(nan == 0 && worst < 2e-5);
}

/// Points and sights far outside the image, close to the limb.
#[test]
fn sight_lines_outside_the_image() {
    let mut rng = Rng(5);
    let mut worst = [0f64; 2];
    let mut flips = 0;
    let mut out = Run::new();
    let f_px = 1000.0;
    for t in 0..200 {
        let (comp, r, pos) = if t == 0 {
            (4.621872629064882, 39450882.47763885, [-0.7404658298349315, 0.6720440030886075, 0.008198338826015394])
        } else {
            (rng.range(1.6, 6.0), R * (1.0 + 10f64.powf(rng.range(-1.0, 2.0))), rng.direction())
        };
        let s = star(comp);
        let (right, up) = if t == 0 {
            ([-0.37974257343664025, -0.4771447010460248, 0.7925455899715911], [-0.415906139105071, -0.6771985646758779, -0.6069795609867307])
        } else {
            (rng.direction(), rng.direction())
        };
        let ev = event(&s, r, pos, [0.0; 3]);
        let cam = Camera::from_event(&s, ev, right, up, Projection::Equidistant { f_px }, 10, 10);
        let f = Frame::new(&s, &cam);
        let c = f.certificate();
        let limb = kappa(&s, r).asin();
        // points within a few rounding errors of the limb
        let frame_of = |v: V3| {
            let rt = unit(right, "r");
            let u = unit_orthogonal(up, rt, "u");
            [dot(v, rt), dot(v, u), dot(v, cross(u, rt))]
        };
        let axis = unit(pos, "p");
        let e = unit_orthogonal(if axis[0].abs() < 0.7 { X } else { Y }, axis, "e");
        let g = cross(axis, e);
        let (mut xs, mut ys) = ([0.0; RUN], [0.0; RUN]);
        for i in 0..RUN {
            let (a, xi) = (rng.range(0.0, TAU), limb + rng.range(-1.0, 1.0) * 3e-15);
            let n = frame_of(combine(-xi.cos(), axis, xi.sin() * a.cos(), e, xi.sin() * a.sin(), g));
            let (rho, th) = (n[0].hypot(n[1]), n[0].hypot(n[1]).atan2(n[2]));
            (xs[i], ys[i]) = (5.0 + f_px * th * n[0] / rho, 5.0 - f_px * th * n[1] / rho);
        }
        if t == 0 {
            (xs[0], ys[0]) = (525.8894266799256, -2968.8355463651887);
        }
        f.trace_points(&xs, &ys, &mut out);
        for i in 0..RUN {
            let (dx, dy) = (Dd::diff(xs[i], 5.0), Dd::diff(5.0, ys[i]));
            let rho = (dx * dx + dy * dy).sqrt();
            let (sn, cs) = (rho / Dd::new(f_px)).sin_cos();
            let x = beyond_limb(&s, &ev, [right, up], [dx * sn / rho, dy * sn / rho, cs]);
            let hit = out.hit[i] != 0;
            if hit != (x <= 0.0) {
                flips += 1;
                let k = !hit as usize;
                worst[k] = worst[k].max(x.abs() / [c.shift_star, c.shift_sky][k]);
            }
        }
    }
    println!("{flips} of 25600 points on the wrong side of the limb, at most {worst:.3?} of the certified shift (false star, false sky), tol 1");
    assert!(worst[0] <= 1.0 && worst[1] <= 1.0);
}

/// `trace_sights` accepts vectors whose length is off by 1e-12.
#[test]
fn sights_of_almost_unit_length() {
    let mut worst = 0f64;
    let mut run = Run::new();
    for (comp, x) in [(3.0, 5.0), (1.6, 1.5), (2.0, 1.01)] {
        let s = star(comp).with_spin([0.3, 0.2, 1.0], X, 0.9);
        let cam = facing(&s, x * R, pinhole(800.0), 1920, 1080);
        let f = Frame::new(&s, &cam);
        let c = f.certificate();
        for q in [0.3, 0.9, 0.999, 1.01, 1.3] {
            let sx = (q * kappa(&s, x * R)).min(0.99999);
            let n = [sx * 0.6, sx * 0.8, (1.0 - sx * sx).sqrt()];
            f.trace_sights(&[n], &mut run);
            let one = (run.cos_em[0], [run.dir[0][0], run.dir[1][0], run.dir[2][0]]);
            for k in [1.0 + 9.9e-13, 1.0 - 9.9e-13] {
                f.trace_sights(&[scale(n, k)], &mut run);
                // n k rounds differently: 1e-16 rad, amplified by 1/cos(alpha) = 22 and by the arc
                let own = c.shift_star.max(c.shift_sky) + 2e-16;
                let e = (run.cos_em[0] - one.0).abs() / (2.0 * c.cos_em + 60.0 * own / kappa(&s, x * R));
                let d = gap([run.dir[0][0], run.dir[1][0], run.dir[2][0]], one.1) / (2.0 * c.direction + 200.0 * own / kappa(&s, x * R));
                worst = worst.max(e).max(d);
            }
        }
    }
    println!("sight vectors 1e-12 too long or short: largest change {worst:.2e} of the certificate, tol 1");
    assert!(worst <= 1.0);
}

/// Single precision has a small range: what does not fit is traced in double.
#[test]
fn single_precision_never_overflows() {
    let s = star(3.0).with_spin([0.3, 0.2, 1.0], X, 0.9);
    let mut run = Run32::new();
    let mut worst = 0f64;
    // field angles to 89.7 degrees
    let cam = facing(&s, 1e7, pinhole(700.0), 28000, 200000);
    let f = Frame::new(&s, &cam);
    let c = f.certificate32();
    for (i0, j) in [(3300, 157447), (3300, 199999), (13900, 100000), (0, 0)] {
        f.trace_run32(i0, j, 128, &mut run);
        for i in 0..128 {
            let n = cam.sight(i0 as f64 + i as f64 + 0.5, j as f64 + 0.5);
            let w = reference::trace_sight(&s, &cam, n);
            assert_eq!(run.hit[i] != 0, w.star);
            let d = [run.dir[0][i] as f64, run.dir[1][i] as f64, run.dir[2][i] as f64];
            worst = worst.max(gap(d, w.dir) / (c.direction + 20.0 * c.shift_sky.max(c.shift_star)));
            if w.star {
                let e = (run.pol[0][i] as f64 - w.pol[0]).hypot(run.pol[1][i] as f64 - w.pol[1]);
                worst = worst.max(e / (c.pol / (1.0 - w.cos_em.powi(2)).sqrt() / (1.0 - n[0] * n[0]).sqrt() + 40.0 * c.shift_star));
            }
        }
    }
    // far away, with the star resolved and with a wide view
    for r in [1e20, 3e24, 1e27] {
        for f_px in [200.0 * r / R, 3000.0] {
            let cam = facing(&s, r, pinhole(f_px), 1920, 1080);
            let f = Frame::new(&s, &cam);
            let c = f.certificate32();
            for j in [400, 540, 700] {
                f.trace_run32(900, j, 128, &mut run);
                for i in 0..128 {
                    let w = reference::trace(&s, &cam, 900.5 + i as f64, j as f64 + 0.5);
                    let d = [run.dir[0][i] as f64, run.dir[1][i] as f64, run.dir[2][i] as f64];
                    assert_eq!(run.hit[i] != 0, w.star, "r {r:e}");
                    let slope = if w.star { r / R / (w.cos_em + 1e-2) } else { r / R };
                    worst = worst.max(gap(d, w.dir) / (c.direction + 10.0 * slope * c.shift_star.max(c.shift_sky)));
                }
            }
        }
    }
    println!("f32 rows at the ends of its range: largest error {worst:.2e} of the certificate, tol 1");
    assert!(worst <= 1.0);
}

/// Every accepted frame has a certificate, and a useful one.
#[test]
fn certificates_at_the_extremes() {
    let s = star(3.0).with_spin([0.3, 0.2, 1.0], X, 0.9);
    let mut bad = vec![];
    let mut show = |what: String, c: Certificate, limit: f64| {
        println!("{what}: direction {:.1e} rad (tol {limit:.0e}), angles {:.1e}, shift {:.1e} / {:.1e} rad", c.direction, c.angles, c.shift_star, c.shift_sky);
        if !(c.direction <= limit && c.angles <= limit && c.shift_star <= limit && c.shift_sky <= limit) {
            bad.push(what);
        }
    };
    for r in [1e17, 1.5e18, 3.8e20, 1e24, 1e26] {
        let f = Frame::new(&s, &facing(&s, r, pinhole(3000.0), 1920, 1080));
        show(format!("r = {r:.1e} cm, f64"), f.certificate(), 1e-12);
        show(format!("r = {r:.1e} cm, f32"), f.certificate32(), 1e-4);
    }
    for d in [1e-3, 1e-9, 1e-15] {
        let f = Frame::new(&s, &facing(&s, R * (1.0 + d), pinhole(700.0), 1920, 1080));
        show(format!("r/R - 1 = {d:.0e}, f64"), f.certificate(), 1e-6);
    }
    let f = Frame::new(&s, &facing(&s, 1e7, pinhole(700.0), 100_000, 100_000));
    show("100000 x 100000 pixels, f32".into(), f.certificate32(), 1e-4);
    for gamma in [10.0, 1e2, 1e3] {
        let v = (1.0f64 - 1.0 / (gamma * gamma)).sqrt();
        let cam = Camera::from_event(&s, event(&s, 3e6, X, [v, 0.0, 0.0]), Y, Z, pinhole(1500.0), 1920, 1080);
        let f = Frame::new(&s, &cam);
        // the energy of a photon seen backward is a small difference (2 gamma^2
        // roundings), and the bound allows for the largest aberration on top
        show(format!("gamma = {gamma:.0e}, f64"), f.certificate(), 2e-13 * gamma.powi(3));
        show(format!("gamma = {gamma:.0e}, f32"), f.certificate32(), 2e-13 * gamma.powi(3) + 1e-6);
    }
    assert!(bad.is_empty(), "{bad:?}");
}

#[test]
fn outputs_keep_their_ranges() {
    let mut rng = Rng(9);
    let (mut run, mut run32) = (Run::new(), Run32::new());
    let (mut c64, mut c32, mut l64, mut l32) = (0f64, 0f32, 0f64, 0f32);
    for t in 0..2000 {
        let s = star(rng.range(1.6, 6.0));
        let r = 5.0 * R * 10f64.powf(rng.u());
        let axis = if t % 2 == 0 { Z } else { rng.direction() };
        let s = s.with_spin(axis, unit_orthogonal(X, axis, "m"), 0.5);
        let cam = Camera::from_event(&s, event(&s, r, Z, [0.0, 0.0, rng.range(0.0, 0.9)]), X, Y, pinhole(800.0), 641, 481);
        let f = Frame::new(&s, &cam);
        f.trace_run(257, 240, 128, &mut run);
        f.trace_run32(257, 240, 128, &mut run32);
        for i in 0..128 {
            (c64, c32) = (c64.max(run.cos_em[i]), c32.max(run32.cos_em[i]));
            (l64, l32) = (l64.max(run.lon[i].abs()), l32.max(run32.lon[i].abs()));
        }
    }
    println!("largest cos_em - 1: {:.1e} (f64), {:.1e} (f32), expected 0; |lon| up to {l64} and {l32}", c64 - 1.0, c32 - 1.0);
    assert!(c64 <= 1.0 && c32 <= 1.0, "sqrt(1 - cos_em^2) must exist");
    assert!(l64 <= PI && l32 <= PI as f32, "|lon| <= pi rounded to the format");
}

/// The series of `sqrt(1 - beta^2)` at the ends of their ranges (equatorial speeds
/// 1.1e-4 and 5e-3 in f64): the audit runs the kernel's own formulas, so a wrong
/// coefficient has to be seen here. The last term kept is 2e-15 of g.
#[test]
fn time_dilation_series_at_the_ends_of_their_ranges() {
    let mut worst = 0f64;
    let mut run = Run::new();
    for speed in [1.0e-4, 1.05e-4, 4.99e-3, 5.01e-3, 0.3] {
        let s = star(3.0);
        let s = s.with_spin(Z, X, speed * ns_gr::exact::C_CGS / R / s.one_plus_z());
        let cam = facing(&s, 1e8, pinhole(1000.0 / kappa(&s, 1e8)), 2560, 1);
        let f = Frame::new(&s, &cam);
        for i0 in (300..2200).step_by(127) {
            f.trace_run(i0, 0, 128, &mut run);
            for i in (0..128).step_by(5) {
                let want = reference::trace(&s, &cam, (i0 + i as u32) as f64 + 0.5, 0.5);
                worst = worst.max((run.g[i] / want.g - 1.0).abs());
            }
        }
    }
    println!("g on the equator, speeds 1e-4 to 0.3 c: rel err {worst:.1e}, tol 1.2e-15");
    assert!(worst < 1.2e-15);
}
