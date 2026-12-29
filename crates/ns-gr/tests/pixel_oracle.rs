//! Whole pixels against `oracle/pixel_oracle.py`: Kerr-Schild coordinates,
//! 3-D null geodesics and parallel transport by numerical integration at 36
//! digits, frames by Gram-Schmidt. The oracle shares no formula with this crate.
use ns_gr::{camera::*, exact, frame::*, orbit::CameraEvent, reference, star::Star, vec3::*};

struct Case {
    star: Star,
    cam: Camera,
    sight: V3,
    hit: bool,
    /// dir, g, colat, lon, cos_em, k_body, delay, pol
    want: reference::Pixel,
    /// static cosines: sight line to the inward radial, ray to the surface normal
    cos_xi: f64,
    cos_alpha: f64,
}

fn cases() -> Vec<Case> {
    let text = include_str!("fixtures/pixels.txt");
    let parse = |s: &str| -> Vec<f64> { s.split_whitespace().map(|x| x.parse().unwrap()).collect() };
    text.lines()
        .filter(|l| !l.starts_with('#'))
        .map(|line| {
            let (a, b) = line.split_once('|').unwrap();
            let (i, o) = (parse(a), parse(b));
            assert!(i.len() == 26 && o.len() == 16, "{} inputs, {} outputs", i.len(), o.len());
            let v = |a: &[f64], k: usize| [a[k], a[k + 1], a[k + 2]];
            let star = Star::new(i[0], i[1]).with_spin(v(&i, 2), v(&i, 5), i[8]);
            let mut ev = CameraEvent::static_at(&star, i[9], v(&i, 10));
            ev.velocity = v(&i, 13);
            ev.gamma = 1.0 / (1.0 - dot(ev.velocity, ev.velocity)).sqrt();
            ev.t = i[16];
            let cam = Camera::from_event(&star, ev, v(&i, 17), v(&i, 20), Projection::Pinhole { f_px: 1000.0 }, 100, 100);
            let want = reference::Pixel {
                star: o[0] == 1.0,
                dir: v(&o, 1),
                g: o[4],
                colat: o[5],
                lon: o[6],
                cos_em: o[7],
                k_body: v(&o, 8),
                delay: o[11],
                pol: [o[12], o[13]],
            };
            Case { star, cam, sight: v(&i, 23), hit: o[0] == 1.0, want, cos_xi: o[14], cos_alpha: o[15] }
        })
        .collect()
}

const NAMES: [&str; 8] = ["dir", "g", "colat", "lon sin", "cos_em", "k_body", "delay", "pol"];

/// Errors, and what a displacement of the sight line by one radian does.
fn errors(c: &Case, got: &reference::Pixel) -> ([f64; 8], [f64; 8]) {
    let d = |a: V3, b: V3| norm(add(a, scale(b, -1.0)));
    let (w, rg, r) = (&c.want, c.star.r_g(), c.cam.event().r);
    let sx = ((1.0 - c.cos_xi) * (1.0 + c.cos_xi)).sqrt();
    let v = c.cam.event().velocity;
    // the camera moves: angles there are stretched by up to gamma (1 + v)
    let boost = c.cam.event().gamma * (1.0 + norm(v));
    let slope = if c.hit {
        let kappa = c.star.b_max() / (r / (1.0 - rg / r).sqrt());
        exact::deflection_jacobian(rg, c.star.radius(), c.cos_alpha.min(1.0).acos(), r) * c.cos_xi / (kappa * c.cos_alpha)
    } else {
        let xi = c.cos_xi.acos();
        let h = 1e-6 * xi.min(std::f64::consts::PI - xi);
        ((exact::sweep_to_infinity(rg, r, xi + h) - exact::sweep_to_infinity(rg, r, xi - h)) / (2.0 * h)).abs().max(1.0)
    } * boost;
    let mut e = [d(got.dir, w.dir), (got.g / w.g - 1.0).abs(), 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
    let mut s = [slope, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
    // the phase omega t itself is rounded
    let phase = (c.star.omega() * c.cam.event().t).abs() / slope;
    s[0] += phase;
    if c.hit {
        let dl = (got.lon - w.lon).abs();
        e[2] = (got.colat - w.colat).abs();
        e[3] = dl.min(std::f64::consts::TAU - dl) * w.colat.sin();
        e[4] = (got.cos_em - w.cos_em).abs();
        e[5] = d(got.k_body, w.k_body);
        e[6] = (got.delay - w.delay).abs() / (w.delay + rg / exact::C_CGS);
        e[7] = (got.pol[0] - w.pol[0]).hypot(got.pol[1] - w.pol[1]);
        // chi is an azimuth about the centre of the star and about image right
        let about = 2.0 * boost / sx + 2.0 / ((1.0 - c.sight[0]) * (1.0 + c.sight[0])).sqrt();
        s[2..7].fill(slope + phase * slope);
        s[1] = c.star.omega() * c.star.radius() / exact::C_CGS * slope;
        s[7] = slope + about;
    }
    (e, s)
}

/// Largest error and largest use of `forward + backward * sensitivity`.
fn compare(what: &str, all: &[Case], forward: f64, backward: f64, f: impl Fn(&Case) -> reference::Pixel) {
    let (mut raw, mut used) = ([0f64; 8], [0f64; 8]);
    let mut hits = 0;
    for (i, c) in all.iter().enumerate() {
        let p = f(c);
        assert_eq!(p.star, c.hit, "{what}, case {i}: star or sky, cos alpha {}", c.cos_alpha);
        hits += c.hit as usize;
        let (e, s) = errors(c, &p);
        for k in 0..8 {
            assert!(e[k].is_finite(), "{what}, case {i}: {} is not a number", NAMES[k]);
            raw[k] = raw[k].max(e[k]);
            used[k] = used[k].max(e[k] / (forward + backward * s[k]));
        }
    }
    println!("{what} against the ODE oracle: {} pixels, {hits} on the star", all.len());
    for k in 0..8 {
        println!("    {:8} max error {:.1e}, of the allowance {forward:.0e} + {backward:.0e} x sensitivity: {:.2}", NAMES[k], raw[k], used[k]);
    }
    assert!(used.iter().all(|u| *u <= 1.0), "{what}: error beyond the allowance");
}

#[test]
fn reference_pixel_matches_the_oracle() {
    // the camera axes of the test cases are rounded to f64
    compare("reference", &cases(), 5e-16, 5e-16, |c| reference::trace_sight(&c.star, &c.cam, c.sight));
}

#[test]
fn fast_kernel_matches_the_oracle() {
    let all: Vec<Case> = cases().into_iter().filter(|c| c.star.radius() >= 1.6 * c.star.r_g()).collect();
    compare("fast f64 kernel", &all, 1e-14, 2e-15, |c| {
        let mut run = Run::new();
        Frame::new(&c.star, &c.cam).trace_sights(&[c.sight], &mut run);
        let v = |a: &[[f64; RUN]; 3]| [a[0][0], a[1][0], a[2][0]];
        reference::Pixel {
            star: run.hits == 1,
            dir: v(&run.dir),
            g: run.g[0],
            colat: run.colat[0],
            lon: run.lon[0],
            cos_em: run.cos_em[0],
            k_body: v(&run.k_body),
            delay: run.delay[0],
            pol: [run.pol[0][0], run.pol[1][0]],
        }
    });
}
