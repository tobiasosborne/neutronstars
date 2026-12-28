//! The certified fast kernel against the plain per-pixel reference.
use ns_gr::{camera::*, exact, frame::*, reference, star::Star, vec3::*};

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
        // dir, g (rel), colat, lon*sin, cos_em, k_body, delay, pol: error in
        // units of the allowance FORWARD + sensitivity * BACKWARD, and raw
        let mut worst = [0f64; 8];
        let mut raw = [0f64; 8];
        let (mut hits, mut n) = (0, 0);
        for _ in 0..60 {
            let xs: Vec<f64> = (0..RUN).map(|_| 1920.0 * rng.u()).collect();
            let ys: Vec<f64> = (0..RUN).map(|_| 1080.0 * rng.u()).collect();
            fr.trace_points(&xs, &ys, &mut run);
            hits += run.hits;
            for i in 0..RUN {
                let want = reference::trace(&star, &cam, xs[i], ys[i]);
                n += 1;
                assert_eq!(run.hit[i] != 0, want.star, "{name}: hit test at ({}, {})", xs[i], ys[i]);
                let d = |a: &[[f64; RUN]; 3], w: V3| (0..3).map(|k| (a[k][i] - w[k]).powi(2)).sum::<f64>().sqrt();
                let (sd, sa) = sensitivity(&star, &cam, cam.static_sight(xs[i], ys[i]), &want);
                // chi is counted from image-right, which has no direction at n = right
                let sa = sa + 1.0 / (1.0 - cam.sight(xs[i], ys[i])[0].powi(2)).sqrt();
                let tol = FORWARD + BACKWARD * sd;
                let mut e = [(0.0, tol); 8];
                e[0].0 = d(&run.dir, want.dir);
                e[1] = ((run.g[i] / want.g - 1.0).abs(), FORWARD);
                if want.star {
                    let dl = (run.lon[i] - want.lon).abs();
                    let dl = dl.min(std::f64::consts::TAU - dl);
                    // near the pole of the body axes longitude is an azimuth too
                    e[2].0 = (run.colat[i] - want.colat).abs();
                    e[3].0 = dl * want.colat.sin();
                    e[4].0 = (run.cos_em[i] - want.cos_em).abs();
                    e[5].0 = d(&run.k_body, want.k_body);
                    // the delay is a phase: absolute error in units of r_g/c, or relative
                    e[6].0 = (run.delay[i] - want.delay).abs() / (want.delay + star.r_g() / exact::C_CGS);
                    e[7] = ((run.pol[0][i] - want.pol[0]).hypot(run.pol[1][i] - want.pol[1]), tol + 2.0 * BACKWARD * sa);
                }
                for k in 0..8 {
                    let r = e[k].0 / e[k].1;
                    if !(r <= worst[k]) {
                        worst[k] = r;
                    }
                    if !(e[k].0 <= raw[k]) {
                        raw[k] = e[k].0;
                    }
                }
            }
        }
        let (a, b) = fr.pieces();
        let show = |x: &[f64; 8]| x.map(|v| format!("{v:.1e}")).join(" ");
        println!("{name}: {hits}/{n} star, pieces {a}+{b}; [dir g colat lon cos_em k delay pol]");
        println!("    raw error {}\n    of allowance {}", show(&raw), show(&worst));
        if worst.iter().any(|e| !(*e <= 1.0)) {
            fail.push(name);
        }
    }
    assert!(fail.is_empty(), "above {FORWARD:e} + {BACKWARD:e} rad * sensitivity: {fail:?}");
}

#[test]
fn portable_and_avx_kernels_agree_to_the_bit() {
    let mut rng = Rng(11);
    for (name, star, cam) in scenes() {
        let (a, b) = (Frame::new(&star, &cam), Frame::new(&star, &cam).portable());
        let (mut ra, mut rb) = (Run::new(), Run::new());
        for _ in 0..40 {
            let xs: Vec<f64> = (0..RUN).map(|_| 1920.0 * rng.u()).collect();
            let ys: Vec<f64> = (0..RUN).map(|_| 1080.0 * rng.u()).collect();
            a.trace_points(&xs, &ys, &mut ra);
            b.trace_points(&xs, &ys, &mut rb);
            assert_eq!(ra.hit, rb.hit, "{name}");
            let bits = |r: &Run| -> Vec<u64> {
                let mut v = vec![];
                for a in r.dir.iter().chain(&r.k_body).chain(&r.pol).chain([&r.g, &r.colat, &r.lon, &r.cos_em, &r.delay]) {
                    v.extend(a.iter().map(|x| x.to_bits()));
                }
                v
            };
            assert_eq!(bits(&ra), bits(&rb), "{name}");
        }
    }
}
