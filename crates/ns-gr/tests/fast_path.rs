//! The certified fast kernel against the plain per-pixel reference.
use ns_gr::{camera::*, exact, frame::*, pixel::RunOf, reference, simd::Scalar, star::Star, vec3::*};

mod common;
use common::*;

/// Sensitivity of the outputs to a displacement of the sight line, in camera
/// radians: `(direction, azimuth about the centre)`.
fn sensitivity(star: &Star, cam: &Camera, k: V3, want: &reference::Pixel) -> (f64, f64) {
    let (rg, r) = (star.r_g(), cam.event().r);
    let k_in = -dot(k, cam.event().position);
    let sx = norm(add(k, scale(cam.event().position, k_in)));
    if want.star {
        let kappa = star.b_max() / (r / (1.0 - rg / r).sqrt());
        let alpha = (sx / kappa).min(1.0).asin();
        let slope = exact::deflection_jacobian(rg, star.radius(), alpha, r);
        // the emission angle is known to be >= 0, so the slope is at most ~ 1/sqrt(rounding)
        (slope * k_in / (kappa * alpha.cos().max(1e-8)), 1.0 / sx)
    } else {
        let xi = sx.atan2(k_in);
        let h = 1e-6 * xi.min(std::f64::consts::PI - xi);
        let p = |x| exact::sweep_to_infinity(rg, r, x);
        (((p(xi + h) - p(xi)) / h).abs().max(1.0), 1.0 / sx)
    }
}

/// One traced pixel, either precision.
struct Got {
    dir: V3,
    g: f64,
    colat: f64,
    lon: f64,
    cos_em: f64,
    k_body: V3,
    delay: f64,
    pol: [f64; 2],
}
fn got<S: Scalar>(r: &RunOf<S>, i: usize) -> Got {
    let v = |a: &[[S; RUN]; 3]| [a[0][i].val(), a[1][i].val(), a[2][i].val()];
    Got {
        dir: v(&r.dir),
        g: r.g[i].val(),
        colat: r.colat[i].val(),
        lon: r.lon[i].val(),
        cos_em: r.cos_em[i].val(),
        k_body: v(&r.k_body),
        delay: r.delay[i].val(),
        pol: [r.pol[0][i].val(), r.pol[1][i].val()],
    }
}
const NAMES: &str = "[dir g colat lon cos_em k delay pol]";

/// `(error, allowance)` of dir, g (rel), colat, lon*sin, cos_em, k_body, delay,
/// pol; allowance = forward + sensitivity * backward (rad on the camera sky).
fn errors(star: &Star, cam: &Camera, xy: (f64, f64), got: &Got, want: &reference::Pixel, forward: f64, backward: f64) -> [(f64, f64); 8] {
    let d = |a: V3, w: V3| norm(add(a, scale(w, -1.0)));
    let (sd, sa) = sensitivity(star, cam, cam.static_sight(xy.0, xy.1), want);
    // chi is counted from image-right, which has no direction at n = right
    let sa = sa + 1.0 / (1.0 - cam.sight(xy.0, xy.1)[0].powi(2)).sqrt();
    let tol = forward + backward * sd;
    let mut e = [(0.0, tol); 8];
    e[0].0 = d(got.dir, want.dir);
    // g ~ 1/(1 + s q sin Theta), q the sight line in radii of the star's disc
    let spin = star.omega().abs() * star.radius() / exact::C_CGS * star.one_plus_z();
    let kappa = star.b_max() / (cam.event().r / (1.0 - star.r_g() / cam.event().r).sqrt());
    e[1] = ((got.g / want.g - 1.0).abs(), forward + if want.star { backward * spin / ((1.0 - spin) * kappa) } else { 0.0 });
    if want.star {
        let dl = (got.lon - want.lon).abs();
        let dl = dl.min(std::f64::consts::TAU - dl).abs();
        // near the pole of the body axes longitude is an azimuth too
        e[2].0 = (got.colat - want.colat).abs();
        e[3].0 = dl * want.colat.sin();
        e[4].0 = (got.cos_em - want.cos_em).abs();
        e[5].0 = d(got.k_body, want.k_body);
        // the delay is a phase: absolute error in units of r_g/c, or relative
        e[6].0 = (got.delay - want.delay).abs() / (want.delay + star.r_g() / exact::C_CGS);
        e[7] = ((got.pol[0] - want.pol[0]).hypot(got.pol[1] - want.pol[1]), tol + 2.0 * backward * sa);
    } else {
        let zero = [got.colat, got.lon, got.cos_em, got.delay, got.pol[0], got.pol[1], norm(got.k_body)];
        assert!(zero == [0.0; 7], "star fields on a sky pixel {zero:?}");
    }
    e
}
#[derive(Default)]
struct Worst {
    raw: [f64; 8],
    used: [f64; 8],
}
impl Worst {
    fn add(&mut self, e: &[(f64, f64); 8]) {
        for k in 0..8 {
            // NaN counts as worst
            if !(e[k].0 <= self.raw[k]) {
                self.raw[k] = e[k].0;
            }
            if !(e[k].0 / e[k].1 <= self.used[k]) {
                self.used[k] = e[k].0 / e[k].1;
            }
        }
    }
    fn ok(&self) -> bool {
        self.used.iter().all(|e| *e <= 1.0)
    }
    fn show(&self) -> String {
        let f = |x: &[f64; 8]| x.map(|v| format!("{v:.1e}")).join(" ");
        format!("    raw error {}\n    of allowance {}", f(&self.raw), f(&self.used))
    }
}

/// Allowed forward error (truncation of the maps plus rounding of a unit
/// vector) and backward error (rounding of the sight line, rad).
const FORWARD: f64 = 1e-14;
const BACKWARD: f64 = 1e-15;

#[test]
fn fast_kernel_matches_the_reference_pixel_by_pixel() {
    let mut rng = Rng(7);
    let mut fail = vec![];
    for (name, star, cam) in scenes() {
        let fr = Frame::new(&star, &cam);
        let mut run = Run::new();
        let mut worst = Worst::default();
        let (mut hits, mut n) = (0, 0);
        for round in 0..60 {
            // scattered points, then rows of pixels
            let (xs, ys): (Vec<f64>, Vec<f64>) = if round < 25 {
                let p = (0..RUN).map(|_| (1920.0 * rng.u(), 1080.0 * rng.u())).unzip();
                let p: (Vec<f64>, Vec<f64>) = p;
                fr.trace_points(&p.0, &p.1, &mut run);
                p
            } else {
                let (i, j) = ((rng.u() * (1920 - RUN) as f64) as u32, (rng.u() * 1080.0) as u32);
                fr.trace_run(i, j, RUN, &mut run);
                ((0..RUN).map(|k| i as f64 + k as f64 + 0.5).collect(), vec![j as f64 + 0.5; RUN])
            };
            hits += run.hits;
            assert_eq!(run.hit.iter().filter(|h| **h != 0).count(), run.hits);
            for i in 0..RUN {
                let want = reference::trace(&star, &cam, xs[i], ys[i]);
                n += 1;
                assert_eq!(run.hit[i] != 0, want.star, "{name}: hit test at ({}, {})", xs[i], ys[i]);
                worst.add(&errors(&star, &cam, (xs[i], ys[i]), &got(&run, i), &want, FORWARD, BACKWARD));
            }
        }
        println!("{name}: {hits}/{n} star, pieces {:?}; {NAMES}\n{}", fr.pieces()[0], worst.show());
        if !worst.ok() {
            fail.push(name);
        }
    }
    assert!(fail.is_empty(), "above {FORWARD:e} + {BACKWARD:e} rad * sensitivity: {fail:?}");
}

/// Single precision: forward error, and displacement of the sight line in
/// units of the star's angular radius.
const FORWARD_32: f64 = 1e-6;
const BACKWARD_32: f64 = 5e-7;

#[test]
fn single_precision_rows_match_the_reference() {
    let mut rng = Rng(8);
    let mut fail = vec![];
    for (name, star, cam) in scenes() {
        let fr = Frame::new(&star, &cam);
        let mut run = Run32::new();
        let mut worst = Worst::default();
        let radius = fr.limb().radius;
        let (mut hits, mut n, mut flips) = (0, 0, 0);
        for _ in 0..60 {
            let (i, j) = ((rng.u() * (1920 - RUN) as f64) as u32, (rng.u() * 1080.0) as u32);
            fr.trace_run32(i, j, RUN, &mut run);
            hits += run.hits;
            for k in 0..RUN {
                let xy = (i as f64 + k as f64 + 0.5, j as f64 + 0.5);
                let want = reference::trace(&star, &cam, xy.0, xy.1);
                n += 1;
                if (run.hit[k] != 0) != want.star {
                    // allowed only within the backward error of the limb
                    let depth = fr.limb().depth(cam.sight(xy.0, xy.1));
                    assert!(depth.abs() < BACKWARD_32 * radius, "{name}: hit test at {xy:?}, {depth:e} rad from the limb");
                    flips += 1;
                    continue;
                }
                worst.add(&errors(&star, &cam, xy, &got(&run, k), &want, FORWARD_32, BACKWARD_32 * radius));
            }
        }
        println!("{name}: {hits}/{n} star, {flips} limb flips, pieces {:?}; {NAMES}\n{}", fr.pieces()[1], worst.show());
        if !worst.ok() {
            fail.push(name);
        }
    }
    assert!(fail.is_empty(), "above {FORWARD_32:e} + {BACKWARD_32:e} radii * sensitivity: {fail:?}");
}

#[test]
fn portable_and_avx_kernels_agree_to_the_bit() {
    let mut rng = Rng(11);
    for (name, star, cam) in scenes() {
        let (a, b) = (Frame::new(&star, &cam), Frame::new(&star, &cam).portable());
        let (mut ra, mut rb) = (Run::new(), Run::new());
        let (mut sa, mut sb) = (Run32::new(), Run32::new());
        for _ in 0..40 {
            let xs: Vec<f64> = (0..RUN).map(|_| 1920.0 * rng.u()).collect();
            let ys: Vec<f64> = (0..RUN).map(|_| 1080.0 * rng.u()).collect();
            if rng.u() < 0.4 {
                a.trace_points(&xs, &ys, &mut ra);
                b.trace_points(&xs, &ys, &mut rb);
            } else {
                a.trace_run(xs[0] as u32 / 2, ys[0] as u32, RUN, &mut ra);
                b.trace_run(xs[0] as u32 / 2, ys[0] as u32, RUN, &mut rb);
            }
            assert!(same(&ra, &rb), "{name}: double");
            let (i, j) = (xs[1] as u32 / 2, ys[1] as u32);
            a.trace_run32(i, j, RUN, &mut sa);
            b.trace_run32(i, j, RUN, &mut sb);
            assert!(same(&sa, &sb), "{name}: single");
        }
    }
}
/// Every lane of every array identical to the bit.
fn same<S: Scalar>(a: &RunOf<S>, b: &RunOf<S>) -> bool {
    let bits = |r: &RunOf<S>| -> Vec<u64> {
        r.dir.iter().chain(&r.k_body).chain(&r.pol).chain([&r.g, &r.colat, &r.lon, &r.cos_em, &r.delay])
            .flat_map(|a| a.iter().map(|x| x.val().to_bits()))
            .collect()
    };
    a.hit == b.hit && a.hits == b.hits && bits(a) == bits(b)
}
