//! Test picture through the whole chain: a synthetic flyby frame with a hot star, faint stars
//! of many temperatures, glare, tone curve, clock and polarisation panels. The scene is a MOCK.
//! Arguments: output directory, width, height.
use std::path::Path;
use std::time::Instant;

use ns_core::spectral::planck_nu;
use ns_display::design::Rng;
use ns_display::files::{write_exr, write_png_with_sidecar};
use ns_display::polar::*;
use ns_display::tone::{DisplayTransform, ExposurePolicy, Meter};
use ns_display::video::FrameInfo;
use ns_display::*;
use serde_json::{Map, json};

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let out = Path::new(&a[1]);
    let (w, h): (usize, usize) = (a[2].parse().unwrap(), a[3].parse().unwrap());
    let proj = Projector::standard(Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/../../refs"))).unwrap();
    let cam = Camera::standard(w);
    let nu = proj.nodes_hz().to_vec();
    let new = || SpectralFrame::new(w, h, &nu).unwrap();
    let mut f = new();
    let mut pol = StokesFrame { q: new(), u: new(), v: new() };
    // MOCK star: a sphere with a hot spot, seen from outside, tangentially polarised.
    let (cx, cy, r) = (0.42 * w as f64, 0.5 * h as f64, 0.27 * h as f64);
    for y in 0..h {
        for x in 0..w {
            let (dx, dy) = ((x as f64 + 0.5 - cx) / r, (cy - y as f64 - 0.5) / r);
            let s2 = dx * dx + dy * dy;
            if s2 < 1.0 {
                let mu = (1.0 - s2).sqrt();
                let spot = (0.55 * dx + 0.3 * dy + 0.78 * mu).max(0.0).powi(6);
                let t = 4.5e5 + 5e5 * spot;
                let chi = (-dx).atan2(dy) + std::f64::consts::FRAC_PI_2;
                let (p, c) = (0.35 * (1.0 - mu), 0.15 * dx);
                for (k, nu) in nu.iter().enumerate() {
                    let i = planck_nu(*nu, t) * (0.4 + 0.6 * mu);
                    let at = y * w + x;
                    f.plane_mut(k)[at] = i as f32;
                    pol.q.plane_mut(k)[at] = (i * p * (2.0 * chi).cos()) as f32;
                    pol.u.plane_mut(k)[at] = (i * p * (2.0 * chi).sin()) as f32;
                    pol.v.plane_mut(k)[at] = (i * c) as f32;
                }
            }
        }
    }
    // MOCK sky: V magnitudes 0 to 20, blackbodies, V = 0 at 3.6e-20 erg/s/cm^2/Hz.
    let mut rng = Rng(5);
    let omega = cam.pixel_rad().powi(2);
    for _ in 0..w * h / 1500 {
        let v = 20.0 + 2.2 * rng.unit().ln() / std::f64::consts::LN_10 * 2.0;
        let t = 2600.0 * 10f64.powf(rng.unit() * 1.1);
        let f0 = 3.6e-20 * 10f64.powf(-0.4 * v) / planck_nu(5.45e14, t);
        let flux: Vec<f64> = nu.iter().map(|n| f0 * planck_nu(*n, t)).collect();
        let (x, y) = (rng.unit() * w as f64, rng.unit() * h as f64);
        if (x - cx).hypot(y - cy) > r + 1.0 {
            f.deposit_point(x, y, &flux, omega).unwrap();
        }
    }
    let t = Instant::now();
    let glare = Glare::build(&cam, &proj, w, h).unwrap();
    println!("glare built in {:.1} s", t.elapsed().as_secs_f64());
    let t = Instant::now();
    let xyz = glare.apply(&f).unwrap();
    println!("glare applied in {:.0} ms", t.elapsed().as_secs_f64() * 1e3);
    let mut m = Meter::default();
    m.add(&xyz, &ns_display::gamut::SRGB);
    m.add(&xyz, &ns_display::gamut::BT2020);
    println!("brightest channel {:.3e} cd/m^2, {:.2e} electrons per pixel", m.brightest, cam.electrons(m.brightest));
    let e = ExposurePolicy::metered(&m, 15.0).unwrap();
    let ideal = proj.image(&f).unwrap();
    for (n, x, d) in [("glare6", &xyz, 6.0), ("ideal19", &ideal, 19.0)] {
        let t = DisplayTransform::srgb(ExposurePolicy::metered(&m, d).unwrap());
        write_png_with_sidecar(&out.join(format!("proof_{n}.png")), &t.encode(x).unwrap(), &Map::new()).unwrap();
    }
    write_exr(&out.join("proof.exr"), &xyz, Some(&f), Some(&pol), &[("scene", "MOCK".into())]).unwrap();
    let info = FrameInfo { tau_s: -1.234e-4, r_cm: 2.1e6, beta: 0.4567, slowdown: 41200.0 };
    let mut meta = Map::new();
    meta.insert("scene".into(), json!("MOCK"));
    for (n, t) in [("sdr", DisplayTransform::srgb(e)), ("hdr10", DisplayTransform::hdr10(e, 1000.0).unwrap())] {
        let clock = Instant::now();
        let img = t.encode(&xyz).unwrap();
        println!("{n} encoded in {:.0} ms", clock.elapsed().as_secs_f64() * 1e3);
        write_png_with_sidecar(&out.join(format!("proof_{n}.png")), &info.drawn(&img).unwrap(), &meta).unwrap();
        if n == "sdr" {
            let s = StokesImage::luminous(&proj, &f, &pol).unwrap();
            let floor = 1e-6 * m.brightest;
            let mut pic = img.clone();
            ticks(&mut pic, &s, h / 27, 0.35, floor).unwrap();
            write_png_with_sidecar(&out.join("proof_ticks.png"), &pic, &meta).unwrap();
            let scale = (h / 360).max(1);
            let mut lin = linear_panel(&s, 0.35, floor).unwrap().into_image();
            linear_legend(&mut lin, w * 5 / 6, h / 4, h / 8, scale, 0.35);
            write_png_with_sidecar(&out.join("proof_linear.png"), &lin, &meta).unwrap();
            let mut cir = circular_panel(&s, 0.15, floor).unwrap().into_image();
            circular_legend(&mut cir, w * 7 / 10, h / 4, w / 4, scale, 0.15);
            write_png_with_sidecar(&out.join("proof_circular.png"), &cir, &meta).unwrap();
        }
    }
}
