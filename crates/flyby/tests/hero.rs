//! The 4k still at periastron against brute force. The renderer and 256
//! samples per pixel of the exact chain (drawn from the PSF, 16 x 16 strata
//! with jitter) are both compared with 128 x 128 strata per pixel.
mod common;
use common::*;
use flyby::shot::*;
use flyby::*;
use ns_render::math::*;
use ns_render::*;
use rayon::prelude::*;

/// Inverse distribution function of the cubic B-spline.
fn m4_quantile(p: f64) -> f64 {
    let cdf = |x: f64| {
        let t = x + 2.0;
        [1.0, -4.0, 6.0, -4.0].iter().enumerate().map(|(k, c)| c * (t - k as f64).max(0.0).powi(4) / 24.0).sum::<f64>()
    };
    let (mut lo, mut hi) = (-2.0, 2.0);
    for _ in 0..50 {
        let m = 0.5 * (lo + hi);
        if cdf(m) < p { lo = m } else { hi = m }
    }
    0.5 * (lo + hi)
}

#[derive(Clone, Copy, PartialEq)]
enum Place {
    Limb,
    Inside,
    /// Astride the magnetic equator.
    Equator,
}

fn against_brute_force(s: &Session, places: &[(&str, Place)]) {
    let f = s.render(0.0);
    let quv = f.quv.as_ref();
    let nb = f.nu.len();
    let ev = s.optics.event(0.0);
    let v = camera::View::new(&s.camera, &ev);
    let radial = s.optics.lens(ev.r_cm);
    let g = disc::DiscGeom::new(&s.camera, &v, &lens::LensTable::new(&*radial));
    let (cx, cy) = g.center_px.unwrap();
    let phase = s.pose(0.0).phi_rot;
    let axis = s.surface.heat(phase).map(|h| add(comb(s.star_axes[0], h.axis[0], s.star_axes[1], h.axis[1]), scale(s.star_axes[2], h.axis[2])));
    // Cosine to the magnetic axis behind a point of the image.
    let cosine = |x: f64, y: f64| {
        let p = g.spot(&v, s.camera.ray(x, y));
        let sin_t = p.x.hypot(p.y);
        let psi = radial.swept_angle(sin_t.asin());
        dot(axis.unwrap(), comb(ev.r_hat, psi.cos(), comb(g.b1, p.x / sin_t, g.b2, p.y / sin_t), psi.sin()))
    };
    let pixels: Vec<(usize, usize, Place)> = places
        .iter()
        .flat_map(|(_, place)| (0..24).map(move |k| (*place, k as u64)))
        .map(|(place, k)| {
            let u = mock::uniform(8, k);
            let mut a = 0.13 + k as f64 * 2.399963;
            let r = match place {
                Place::Limb => g.radius_px + 3.0 * u - 1.5,
                Place::Inside => g.radius_px * (1.0 - 0.9 * u * u) - 3.0,
                Place::Equator => loop {
                    // The first radius at which the cosine changes sign, if any.
                    let c = |r: f64| cosine(cx + r * a.cos(), cy + r * a.sin());
                    let n = (g.radius_px * 0.98) as usize;
                    if let Some(r) = (2..n).find(|r| c(*r as f64) * c(*r as f64 - 1.0) < 0.0) {
                        break r as f64 + 3.0 * u - 1.5;
                    }
                    a += 0.1;
                },
            };
            ((cx + r * a.cos()) as usize, (cy + r * a.sin()) as usize, place)
        })
        .collect();
    let table: Vec<f64> = (0..=1024).map(|i| m4_quantile(i as f64 / 1024.0)).collect();
    let sample = |x: usize, y: usize, n: usize, jitter: bool| -> [f64; 4] {
        let pose = s.pose(0.0);
        let quantile = |p: f64| {
            let u = p * 1024.0;
            let i = (u as usize).min(1023);
            // Exact at the ends, where the density vanishes, and linear between.
            if i < 8 || i > 1015 || !jitter { m4_quantile(p) } else { table[i] + (u - i as f64) * (table[i + 1] - table[i]) }
        };
        let line: Vec<f64> = (0..n).map(|i| m4_quantile((i as f64 + 0.5) / n as f64)).collect();
        let mut o = [0.0; 4];
        for i in 0..n * n {
            let (dx, dy) = if jitter {
                let u = |k: u64| mock::uniform(x as u64 * 7919 + y as u64, 2 * i as u64 + k);
                (quantile(((i % n) as f64 + u(0)) / n as f64), quantile(((i / n) as f64 + u(1)) / n as f64))
            } else {
                (line[i % n], line[i / n])
            };
            let t = s.sight(&ev, pose, x as f64 + 0.5 + dx, y as f64 + 0.5 + dy);
            if t.hit {
                (0..4).for_each(|c| o[c] += t.stokes[0][c] / (n * n) as f64);
            }
        }
        o
    };
    let i_max = f.i.iter().copied().fold(0.0, f32::max) as f64;
    let rows: Vec<([f64; 4], [f64; 4], Place)> = pixels
        .par_iter()
        .with_max_len(1)
        .map(|&(x, y, place)| {
            let (reference, brute) = (sample(x, y, 128, false), sample(x, y, 16, true));
            let q = quv.map_or([0.0; 3], |q| {
                let k = ((y - q.y0) * q.w + x - q.x0) * 3 * nb;
                [q.v[k], q.v[k + nb], q.v[k + 2 * nb]]
            });
            let got = [f.i[(y * f.width + x) * nb], q[0], q[1], q[2]];
            (std::array::from_fn(|c| (got[c] as f64 - reference[c]) / i_max), std::array::from_fn(|c| (brute[c] - reference[c]) / i_max), place)
        })
        .collect();
    let mut won = true;
    for (name, want) in places {
        let rms = |e: &dyn Fn(&([f64; 4], [f64; 4], Place)) -> [f64; 4]| -> [f64; 4] {
            let v: Vec<[f64; 4]> = rows.iter().filter(|r| r.2 == *want).map(e).collect();
            std::array::from_fn(|c| (v.iter().map(|e| e[c] * e[c]).sum::<f64>() / v.len() as f64).sqrt())
        };
        let (ours, brute) = (rms(&|r| r.0), rms(&|r| r.1));
        let show = |v: [f64; 4]| v.map(|v| format!("{v:.1e}")).join(" ");
        println!("{name}: rms error of I, Q, U, V over I_max: frame {} | 256 samples {}", show(ours), show(brute));
        won &= (0..4).all(|c| ours[c] <= brute[c]);
    }
    println!("limb radius {:.1} px", f.report.star_radius_px);
    assert!(won, "256 samples per pixel are better somewhere");
}

fn still(grid: [usize; 2]) -> Shot {
    let mut sh = shot(3840, 2160);
    sh.spectrum.lambda_nm = vec![450.0];
    sh.star.inclination_deg = 50.0;
    sh.disc_grid = grid;
    sh
}

#[test]
fn hero_still_is_better_than_256_samples_per_pixel() {
    let mut s = Session::open(still([65, 128])).unwrap();
    s.surface = Box::new(Patterned);
    against_brute_force(&s, &[("limb", Place::Limb), ("inside", Place::Inside)]);
}

fn magnetised(matter: MatterSpec, grid: [usize; 2]) {
    let mut sh = still(grid);
    sh.star.surface = SurfaceSpec::Magnetised { b_pole_g: 2e13, t_pole_k: 7e5, obliquity_deg: 60.0, map: MapSpec::FluxTube { depth: 0.004, chi: 1e-3 }, matter };
    against_brute_force(&Session::open(sh).unwrap(), &[("limb", Place::Limb), ("inside", Place::Inside), ("magnetic equator", Place::Equator)]);
}
#[test]
fn cold_line_is_better_than_256_samples_per_pixel() {
    magnetised(MatterSpec::BlackBody, [33, 64]);
}
#[test]
fn magnetised_iron_is_better_than_256_samples_per_pixel() {
    magnetised(MatterSpec::CondensedIron { ions: IonSpec::Free, eta_rho: 1.0 }, [513, 1024]);
}
