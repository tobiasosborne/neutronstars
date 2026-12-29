//! The size of the certificate. That nothing measured exceeds it is tested in
//! `fast_path.rs`.
use ns_gr::frame::*;

mod common;
use common::*;

/// Upper limits: shift of the sight line on the star (star radii, at least 0.01 rad) and on the
/// sky (rad), direction, angles, cos_em, g (relative), delay (of the light time), pol.
/// These are sizes to notice a regression by, a little above what the printed table shows.
/// The largest come from the camera at 0.4 c (all shifts), from the pulsar with f32
/// (long f32 products in g) and from the camera 1.2 cm above the surface (cos_em).
const F64: [f64; 8] = [5e-13, 1.2e-12, 1e-12, 2e-13, 1.5e-13, 8e-13, 1e-13, 1e-14];
const F32: [f64; 8] = [4e-6, 1.2e-5, 1.2e-5, 2e-5, 1e-6, 7e-6, 1e-5, 1e-6];

#[test]
fn certificates_are_small_for_all_scenes() {
    println!("{:30}   shift star (radii), sky, direction, angles (rad), cos_em, g, delay (r/c), pol", "");
    for (name, star, cam) in scenes() {
        let f = Frame::new(&star, &cam);
        for (tier, c, limit) in [("f64", f.certificate(), F64), ("f32", f.certificate32(), F32)] {
            let unit = cam.event().r / ns_gr::exact::C_CGS;
            let x = [c.shift_star / f.limb().radius.max(1e-2), c.shift_sky, c.direction, c.angles, c.cos_em, c.g_rel, c.delay / unit, c.pol];
            println!("{tier} {name:26} {}", x.map(|v| format!("{v:.1e}")).join(" "));
            assert!(x.iter().zip(limit).all(|(x, l)| *x > 0.0 && *x <= l), "limits {limit:?}");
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
