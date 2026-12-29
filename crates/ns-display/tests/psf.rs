//! The pixel-integrated point-spread function against its closed forms and an oracle.

use ns_display::Camera;
use ns_display::bessel::{j01, j1_first_zero};
use ns_display::psf::{PixelPsf, SMOOTH_FROM};

fn oracle(tag: &str) -> Vec<Vec<f64>> {
    include_str!("oracle.txt")
        .lines()
        .filter_map(|l| l.strip_prefix(tag)?.strip_prefix(' '))
        .map(|l| l.split_whitespace().map(|s| s.parse().unwrap()).collect())
        .collect()
}

#[test]
fn bessel_against_mpmath() {
    let rows = oracle("bessel");
    assert_eq!(rows.len(), 8);
    for v in rows {
        let (a, b) = j01(v[0]);
        println!("x = {}: J0 {a:.15} error {:+.1e}, J1 {b:.15} error {:+.1e}", v[0], a - v[1], b - v[2]);
        assert!((a - v[1]).abs() < 2e-13 && (b - v[2]).abs() < 2e-13);
    }
}

#[test]
fn first_dark_ring() {
    let k = j1_first_zero() / std::f64::consts::PI;
    println!("x_1/pi = {k:.12}, expected 1.2196698912665 (rt.airy-first-zero), printed 1.22 by the source");
    assert!((k - 1.219_669_891_266_504_5).abs() < 1e-14 && (k - 1.22).abs() < 5e-3);
}

/// Pixel integrals computed from the transfer function by scipy.
#[test]
fn pixel_integrals_against_the_transfer_function() {
    let psf = PixelPsf::new(&Camera::standard(3840), 550e-7);
    let rows = oracle("psf");
    assert_eq!(rows.len(), 9);
    for v in rows {
        let (dx, dy) = (v[0] as i64, v[1] as i64);
        let airy = psf.airy_exact(dx, dy);
        let sc = psf.pixel(dx, dy) - if v[0].hypot(v[1]) < SMOOTH_FROM { airy } else { psf.airy_smooth(dx, dy) };
        println!(
            "pixel ({dx},{dy}): direct {airy:.8e} oracle {:.8e} ({:+.1e}); scattered {sc:.8e} oracle {:.8e} ({:+.1e})",
            v[2], airy / v[2] - 1.0, v[3], sc / v[3] - 1.0
        );
        assert!((airy / v[2] - 1.0).abs() < 1e-8);
        assert!((sc / v[3] - 1.0).abs() < 2e-6);
    }
}

/// All the light goes somewhere: a square of pixels holds what lies between its inscribed and
/// circumscribed circles, and the sum tends to 1.
#[test]
fn energy_is_conserved() {
    let psf = PixelPsf::new(&Camera::standard(3840), 550e-7);
    for n in [0i64, 3, 40, 300] {
        let sum: f64 = (-n..=n).flat_map(|y| (-n..=n).map(move |x| (x, y))).map(|(x, y)| psf.pixel(x, y)).sum();
        let (a, b) = (psf.encircled(n as f64 + 0.5), psf.encircled((n as f64 + 0.5) * 2f64.sqrt()));
        println!("square of half-width {n}: {sum:.8}, circles {a:.8} .. {b:.8}");
        assert!(sum > a - 1e-9 && sum < b + 1e-9);
    }
    println!("1 - encircled(1e6 px) = {:.2e}", 1.0 - psf.encircled(1e6));
    assert!((1.0 - psf.encircled(1e6)).abs() < 1e-6);
}

/// Where the fringes are dropped, the sum over the luminous response has averaged them away.
#[test]
fn dropping_the_fringes_costs_little() {
    let cam = Camera::standard(3840);
    let obs = ns_display::Observer::load(std::path::Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/../../refs"))).unwrap();
    let psf: Vec<_> = obs.table().iter().enumerate().map(|(i, c)| (c, PixelPsf::new(&cam, (360 + i) as f64 * 1e-7))).collect();
    let mut worst = 0.0f64;
    for (dx, dy) in [(14, 0), (14, 1), (12, 8), (10, 10), (17, 0), (20, 0), (25, 3), (18, 18)] {
        let mut e = [0.0; 3];
        let mut s = [0.0; 3];
        for (w, psf) in &psf {
            let (d, k) = (psf.airy_exact(dx, dy) - psf.airy_smooth(dx, dy), psf.pixel(dx, dy));
            for c in 0..3 {
                e[c] += w[c] * d;
                s[c] += w[c] * k;
            }
        }
        let r: Vec<f64> = (0..3).map(|c| e[c] / s[c]).collect();
        println!("({dx},{dy}): relative change of X, Y, Z: {:+.1e} {:+.1e} {:+.1e}", r[0], r[1], r[2]);
        worst = r.iter().fold(worst, |a, b| a.max(b.abs()));
    }
    assert!(worst < 1e-6, "{worst:e}");
}

#[test]
fn exposure_and_electrons() {
    let cam = Camera::standard(3840);
    // f/2.8, 1/50 s, 1000 cd/m^2: H = pi/4 * 1000 * 0.02/7.84 lux s.
    let want = std::f64::consts::PI / 4.0 * 1000.0 * 0.02 / 7.84;
    println!("H = {} lux s, expected {want}", cam.lux_seconds(1000.0));
    assert!((cam.lux_seconds(1000.0) / want - 1.0).abs() < 1e-14);
    // 1 lux s = 1/683 J/m^2 = 4.0919e15 photons of 540 THz per m^2 (h nu = 3.57807e-19 J).
    let photons = want / 683.0 / (6.62607015e-34 * 540e12);
    let e = photons * (3.6e-2f64 / 3840.0).powi(2) * 0.6;
    println!("electrons {:.1}, expected {e:.1}", cam.electrons(1000.0));
    assert!((cam.electrons(1000.0) / e - 1.0).abs() < 1e-12);
    assert!(PixelPsf::new(&cam, 5.5e-5).encircled(0.5) > 0.9);
}

#[test]
fn impossible_cameras_are_refused() {
    let ok = Camera::standard(3840);
    ok.check().unwrap();
    // A perfect surface is a camera; the correlation length may reach a twentieth of the aperture.
    Camera { roughness_cm: 0.0, ..ok.clone() }.check().unwrap();
    Camera { correlation_cm: 0.05 * 1.25, ..ok.clone() }.check().unwrap();
    let too_long = Camera { correlation_cm: 0.0626, ..ok.clone() }.check().unwrap_err().to_string();
    println!("{too_long}");
    assert!(too_long.contains("0.0626") && too_long.contains("1.25"));
    type Field = fn(&mut Camera) -> &mut f64;
    let fields: [(&str, Field); 8] = [
        ("aperture_cm", |c| &mut c.aperture_cm),
        ("focal_cm", |c| &mut c.focal_cm),
        ("pixel_cm", |c| &mut c.pixel_cm),
        ("exposure_s", |c| &mut c.exposure_s),
        ("correlation_cm", |c| &mut c.correlation_cm),
        ("quantum_efficiency", |c| &mut c.quantum_efficiency),
        ("full_well", |c| &mut c.full_well),
        ("roughness_cm", |c| &mut c.roughness_cm),
    ];
    for (name, field) in fields {
        for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            if name == "roughness_cm" && bad == 0.0 {
                continue;
            }
            let mut c = ok.clone();
            *field(&mut c) = bad;
            let e = c.check().unwrap_err().to_string();
            assert!(e.contains(name), "{name} = {bad}: {e}");
        }
    }
}

/// A pixel holds the light of the nine pixels a finer sensor has in its place. On the coarse sensor the
/// halo is narrower than two pixels, so the near and the far formula are both put to work.
#[test]
fn pixels_add_up_across_sensors() {
    for (coarse, fine) in [(240, 720), (720, 2160), (3840, 11520)] {
        let make = |w| PixelPsf::new(&Camera::standard(w), 550e-7);
        let (c, f) = (make(coarse), make(fine));
        let (mut worst, mut at) = (0.0f64, (0, 0));
        for (dx, dy) in [(0i64, 0i64), (1, 0), (1, 1), (3, 2), (7, 0), (7, 7), (8, 0), (9, 4)] {
            let sum = |g: &dyn Fn(i64, i64) -> f64| -> f64 {
                (-1..=1).flat_map(|i| (-1..=1).map(move |j| (i, j))).map(|(i, j)| g(3 * dx + i, 3 * dy + j)).sum()
            };
            let halo = |p: &PixelPsf, x: i64, y: i64| {
                let direct = if (x as f64).hypot(y as f64) < SMOOTH_FROM { p.airy_exact(x, y) } else { p.airy_smooth(x, y) };
                p.pixel(x, y) - direct
            };
            let direct = (sum(&|x, y| f.airy_exact(x, y)) / c.airy_exact(dx, dy) - 1.0).abs();
            let scattered = (sum(&|x, y| halo(&f, x, y)) / halo(&c, dx, dy) - 1.0).abs();
            assert!(direct < 1e-9, "direct light at ({dx}, {dy}), {coarse}: {direct:e}");
            if scattered > worst {
                (worst, at) = (scattered, (dx, dy));
            }
        }
        println!("{coarse} against {fine} pixels: scattered light differs by {worst:.1e} at {at:?} (limit 1e-10)");
        assert!(worst < 1e-10);
    }
}
