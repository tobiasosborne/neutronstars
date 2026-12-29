//! The size of the certificate. That nothing measured exceeds it is tested in
//! `fast_path.rs`.
use ns_gr::frame::*;

mod common;
use common::*;

/// The certificates of the scenes, `[f64, f32]` for each: shift of the sight line on the
/// star (star radii, at least 0.01 rad) and on the sky (rad), direction, angles, cos_em,
/// g (relative), delay (of the light time), pol. Printed by this test on 2026-12-29. They
/// are pinned to 3% because nothing else would notice a bound that has become too small
/// but still lies above every error that was measured, or one that has lost a digit.
/// Equidistant scenes have no f32 rows: f64 plus one rounding.
#[rustfmt::skip]
const PINNED: [[[f64; 8]; 2]; 8] = [
    // hero 100 km
    [
        [2.76e-14, 2.51e-14, 7.34e-14, 1.04e-13, 1.57e-15, 7.42e-15, 3.72e-15, 4.13e-15],
        [1.33e-6, 4.80e-6, 5.74e-6, 9.30e-6, 7.99e-7, 1.78e-6, 2.81e-7, 6.83e-7],
    ],
    // inertial
    [
        [2.49e-14, 2.82e-14, 7.71e-14, 1.03e-13, 1.57e-15, 8.63e-15, 3.71e-15, 4.13e-15],
        [1.58e-6, 5.23e-6, 6.21e-6, 9.70e-6, 8.40e-7, 1.95e-6, 2.97e-7, 6.83e-7],
    ],
    // far 1e4 km
    [
        [2.21e-13, 1.64e-14, 6.26e-14, 1.03e-13, 1.57e-15, 2.28e-15, 2.59e-16, 4.13e-15],
        [1.13e-7, 3.37e-6, 6.93e-6, 1.04e-5, 7.96e-7, 8.04e-7, 8.16e-8, 6.83e-7],
    ],
    // close, 0.4 c
    [
        [3.93e-13, 9.30e-13, 7.25e-13, 1.00e-13, 1.57e-15, 6.30e-13, 1.34e-14, 4.13e-15],
        [3.93e-13, 9.30e-13, 5.96e-8, 1.87e-7, 5.96e-8, 5.96e-8, 7.62e-8, 5.96e-8],
    ],
    // millisecond pulsar
    [
        [1.92e-14, 5.65e-14, 9.06e-14, 1.07e-13, 4.46e-15, 2.84e-14, 1.11e-14, 4.13e-15],
        [3.02e-6, 9.96e-6, 9.69e-6, 9.29e-6, 9.25e-7, 5.28e-6, 6.16e-7, 6.83e-7],
    ],
    // millisecond pulsar, 1e5 km
    [
        [2.15e-13, 1.60e-14, 6.30e-14, 1.12e-13, 4.97e-15, 5.54e-15, 2.26e-16, 4.13e-15],
        [9.81e-9, 3.26e-6, 9.45e-6, 1.11e-5, 9.46e-7, 9.88e-7, 7.03e-8, 6.83e-7],
    ],
    // R = 1.6 r_g
    [
        [2.98e-14, 2.66e-14, 2.89e-13, 1.44e-13, 1.55e-15, 8.61e-15, 5.02e-15, 4.13e-15],
        [1.45e-6, 5.05e-6, 7.05e-6, 1.41e-5, 7.50e-7, 2.01e-6, 3.53e-7, 6.83e-7],
    ],
    // 1.2 cm above the surface
    [
        [3.20e-14, 1.14e-13, 4.24e-13, 9.17e-14, 1.35e-13, 1.44e-15, 2.48e-14, 4.13e-15],
        [3.20e-14, 1.14e-13, 5.96e-8, 1.87e-7, 5.96e-8, 5.96e-8, 1.44e-10, 5.96e-8],
    ],
];

#[test]
fn certificates_of_the_scenes() {
    println!("{:30}   shift star (radii), sky, direction, angles (rad), cos_em, g, delay (r/c), pol", "");
    for ((name, star, cam), want) in scenes().into_iter().zip(PINNED) {
        let f = Frame::new(&star, &cam);
        for (tier, c, want) in [("f64", f.certificate(), want[0]), ("f32", f.certificate32(), want[1])] {
            let unit = cam.event().r / ns_gr::exact::C_CGS;
            let x = [c.shift_star / f.limb().radius.max(1e-2), c.shift_sky, c.direction, c.angles, c.cos_em, c.g_rel, c.delay / unit, c.pol];
            println!("{tier} {name:26} [{}],", x.map(|v| format!("{v:.2e}")).join(", "));
            assert!(x.iter().zip(want).all(|(x, w)| (x / w - 1.0).abs() < 0.03), "pinned: {}", want.map(|v| format!("{v:.2e}")).join(", "));
        }
    }
}

/// Random frames over the whole domain: `1.6 <= R/r_g <= 40`, camera from
/// `1e-6 R` above the surface to `1e6 R`, speed to 0.6 c, equator to 0.3 c.
fn sweep(seed: u64) {
    use ns_gr::{camera::*, orbit::CameraEvent, star::Star, vec3::scale};
    let mut rng = Rng(seed);
    let mut worst = [[0f64; 8]; 2];
    let mut at = [[0usize; 8]; 2];
    const N: usize = 40;
    // Any sight line, inside the image or not, is given to f64 rounding: 1e-16 rad
    // is 1e-16 r/R star radii, however exact the kernel. 1.5e-14 rad is allowed
    // (some ten roundings, times gamma^2 (1 + beta)^2 = 4 at 0.6 c).
    let limits = |t: usize, distance: f64| match t {
        0 => [5e-13 + 1.5e-14 * distance, 3e-13, 1e-12, 4e-13, 1.5e-13, 2e-13, 2e-13, 1e-14],
        _ => [4e-5, 4e-5, 6e-5, 6e-5, 2e-5, 3e-5, 2e-5, 1e-6],
    };
    for i in 0..N {
        let comp = if i % 4 == 0 { 1.6 } else { 1.6 * 25f64.powf(rng.u().powi(2)) };
        let radius = 1.2e6;
        let gm = 0.5 * ns_gr::exact::C_CGS.powi(2) * radius / comp;
        let s = 0.3 * rng.u().powi(3);
        let star = Star::new(gm, radius);
        let star = star.with_spin(rng.direction(), rng.direction(), s * ns_gr::exact::C_CGS / radius / star.one_plus_z());
        let r = radius * (1.0 + 10f64.powf(rng.range(-6.0, 6.0)));
        let mut ev = CameraEvent::static_at(&star, r, rng.direction());
        ev.velocity = scale(rng.direction(), 0.6 * rng.u());
        ev.gamma = 1.0 / (1.0 - ns_gr::vec3::dot(ev.velocity, ev.velocity)).sqrt();
        // look at the star; its radius takes 30 to 3000 pixels, or the field is wide
        let k = (radius / r).min(1.0);
        let f_px = (30.0 * 100f64.powf(rng.u()) / k).max(720.0);
        let mut cam = Camera::from_event(&star, ev, rng.direction(), rng.direction(), Projection::Pinhole { f_px }, 1920, 1080);
        let (n, _) = cam.sight_of_static(scale(ev.position, -1.0));
        cam = cam.turned(n);
        let f = Frame::new(&star, &cam);
        let radii = f.limb().radius;
        for (t, c) in [f.certificate(), f.certificate32()].into_iter().enumerate() {
            let unit = r / ns_gr::exact::C_CGS;
            let x = [c.shift_star / radii, c.shift_sky, c.direction, c.angles, c.cos_em, c.g_rel, c.delay / unit, c.pol];
            if std::env::var("SHOW").is_ok() {
                println!("{i} {t} R/rg {comp:.2} r/R-1 {:.1e} v {:.2} s {s:.2} f {f_px:.1e} radius {:.0} px: {}", r / radius - 1.0, ns_gr::vec3::norm(ev.velocity), radii * f_px, x.map(|v| format!("{v:.1e}")).join(" "));
            }
            let limit = limits(t, r / radius);
            assert!(x.iter().zip(limit).all(|(x, l)| *x > 0.0 && *x <= l), "frame {i} tier {t}: {} limits {limit:?} R/rg {comp} r/R {}", x.map(|v| format!("{v:.1e}")).join(" "), r / radius);
            for k in 0..8 {
                if x[k] > worst[t][k] {
                    (worst[t][k], at[t][k]) = (x[k], i);
                }
            }
        }
    }
    let show = |x: [f64; 8]| x.map(|v| format!("{v:.1e}")).join(" ");
    println!("{N} random frames, seed {seed}:\n  f64 {}\n  f32 {}\n  worst frames {at:?}", show(worst[0]), show(worst[1]));
}
#[test]
fn random_frames_a() {
    sweep(1);
}
#[test]
fn random_frames_b() {
    sweep(2);
}
#[test]
fn random_frames_c() {
    sweep(3);
}
