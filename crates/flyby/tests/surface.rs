//! The star of `ns-surf` in the frame.
mod common;
use common::*;
use flyby::shot::*;
use flyby::surface::*;
use flyby::*;
use ns_render::math::*;
use ns_render::*;

fn star(map: MapSpec, matter: MatterSpec) -> Shot {
    let mut s = shot(480, 270);
    s.star.inclination_deg = 50.0;
    s.star.surface = SurfaceSpec::Magnetised { b_pole_g: 2e13, t_pole_k: 7e5, obliquity_deg: 25.0, map, matter };
    s
}
const TUBE: MapSpec = MapSpec::FluxTube { depth: 0.004, chi: 1e-3 };
const IRON: MatterSpec = MatterSpec::CondensedIron { ions: IonSpec::Free, eta_rho: 1.0 };

fn models() -> Vec<(&'static str, Shot)> {
    vec![
        ("tube, black body", star(TUBE, MatterSpec::BlackBody)),
        ("caps, black body", star(MapSpec::Caps { edge: 0.8, cold: 0.5 }, MatterSpec::BlackBody)),
        ("tube, iron, free ions", star(TUBE, IRON)),
        ("tube, iron, fixed ions", star(TUBE, MatterSpec::CondensedIron { ions: IonSpec::Fixed, eta_rho: 1.0 })),
        ("tube, thin H on iron", star(TUBE, MatterSpec::ThinHydrogen { ions: IonSpec::Free, eta_rho: 1.0, y_g_cm2: 1.2 })),
    ]
}

const NU: [f64; 3] = [4.8e14, 6.1e14, 1.3e15];
fn magnetised(s: &Shot) -> Magnetised {
    Magnetised::new(&s.star, (4.75e14, 1.4e15), Nodes::default()).unwrap()
}

/// The radiance at mu = 0 is a limit; the stand-in must sit on it.
#[test]
fn grazing_limit_is_reached() {
    for (name, s) in models() {
        let small = Nodes { hemisphere: 6, t: 6, phi: 6, per_e_fold: 1 };
        let m = Magnetised::new(&s.star, (4.75e14, 1.4e15), small).unwrap();
        let n = unit([0.4, -0.3, 0.7]);
        let t = unit(cross(n, [0.1, 0.9, 0.2]));
        let at = |mu: f64| {
            let mut o = [[0.0; 4]; 2];
            m.direct(n, comb(n, mu, t, (1.0 - mu * mu).sqrt()), 0.3, &[5e14, 9e14], &mut o);
            o
        };
        println!("{name}: I(mu)/I(1) at 0, 1e-3, 1e-2, 0.03, 0.1, 0.3: {:?}", [0.0, 1e-3, 1e-2, 0.03, 0.1, 0.3].map(|m| (at(m)[0][0] / at(1.0)[0][0] * 1e4).round() / 1e4));
        for (a, b) in at(0.0).iter().zip(at(1e-7)) {
            (0..4).for_each(|c| assert!((a[c] - b[c]).abs() < 1e-3 * at(1.0)[0][0], "{name}: {a:?} against {b:?}"));
        }
    }
}

/// The emissivity table against `ns-surf` itself at random points, emission
/// cosines down to 1e-4, random phases.
#[test]
fn emissivity_table_matches_ns_surf() {
    table_against_ns_surf(0..4);
}
/// Slow: `ns-surf` works out the metal anew for each of 65,000 rays.
#[test]
#[ignore]
fn emissivity_table_matches_ns_surf_thin_hydrogen() {
    table_against_ns_surf(4..5);
}
/// Needs FLYBY_LAYERS, a directory of solved hydrogen layers.
#[test]
#[ignore]
fn emissivity_table_matches_ns_surf_hydrogen_layers() {
    let layers = std::env::var("FLYBY_LAYERS").unwrap().into();
    let mut s = star(MapSpec::FluxTube { depth: 0.004, chi: 0.05 }, MatterSpec::HydrogenLayer { ions: IonSpec::Free, y_g_cm2: 4.0, layers });
    s.star.period_s = 7.0;
    one_table_against_ns_surf("tube, hydrogen layer on iron (thin H)", s);
}
fn table_against_ns_surf(which: std::ops::Range<usize>) {
    for (name, s) in models().drain(which) {
        one_table_against_ns_surf(name, s);
    }
}
fn one_table_against_ns_surf(name: &str, s: Shot) {
    {
        let t0 = std::time::Instant::now();
        let m = magnetised(&s);
        let built = t0.elapsed().as_secs_f64();
        let (mut worst, mut sq, mut sq_i) = ((0.0, 0.0, 0.0), 0.0, 0.0);
        const N: u64 = 1500;
        for i in 0..N {
            let u = |k: u64| mock::uniform(11 + k, i);
            let z = 2.0 * u(0) - 1.0;
            let (r, a) = ((1.0 - z * z).sqrt(), 6.2831853 * u(1));
            let n = unit([r * a.cos(), r * a.sin(), z]);
            let (e1, e2) = perp_basis(n);
            let mu = if i % 2 == 0 { u(2) } else { 10f64.powf(-4.0 * u(2)) };
            let b = 6.2831853 * u(3);
            let k = unit(comb(n, mu, comb(e1, b.cos(), e2, b.sin()), (1.0 - mu * mu).sqrt()));
            let (mut x, mut y, phase) = ([[0.0; 4]; 3], [[0.0; 4]; 3], 6.2831853 * u(4));
            m.radiance(n, k, phase, &NU, &mut x);
            m.direct(n, k, phase, &NU, &mut y);
            for j in 0..3 {
                let t = m.star.patch(n, phase).t_s;
                for q in 0..4 {
                    let e = (x[j][q] - y[j][q]).abs() / ns_core::spectral::planck_nu(NU[j], t);
                    sq += e * e;
                    sq_i += if q == 0 { e * e } else { 0.0 };
                    if e > worst.0 {
                        worst = (e, mu, dot(m.star.magnetic_axis(phase), n));
                    }
                }
            }
        }
        let rms = (sq / (12 * N) as f64).sqrt();
        println!("{name}: Stokes over B_nu(T), table against ns-surf: rms {rms:.1e} (tol 1e-3), of I alone {:.1e}, largest {:.1e} at mu {:.1e}, cos(theta_B) {:.4} (tol 2e-2); table built in {built:.1} s", (sq_i / (3 * N) as f64).sqrt(), worst.0, worst.1, worst.2);
        if name.contains("thin H") {
            // The normal modes of `ThinLayer` are linear up to the ray along B:
            // Q and U wind around that point, and no table follows them there.
            assert!((sq_i / (3 * N) as f64).sqrt() < 1e-2);
        } else {
            assert!(rms < 1e-3 && worst.0 < 2e-2);
        }
    }
}

/// The image has no seam at the centre of the disc: Q and U turn with the
/// azimuth there, but are the same from every side.
#[test]
fn polarisation_is_continuous_at_the_centre() {
    let mut s = star(TUBE, IRON);
    s.spectrum.lambda_nm = vec![450.0];
    let s = Session::open(s).unwrap();
    let f = s.render(0.0);
    let p = f.quv.as_ref().unwrap();
    let ev = s.optics.event(0.0);
    let v = camera::View::new(&s.camera, &ev);
    let g = disc::DiscGeom::new(&s.camera, &v, &lens::LensTable::new(&*s.optics.lens(ev.r_cm)));
    let (cx, cy) = g.center_px.unwrap();
    let i_max = f.i.iter().copied().fold(0.0, f32::max) as f64;
    for (dx, dy) in [(0, 0), (1, 0), (0, 1), (3, 2), (-4, 1)] {
        let (x, y) = ((cx as i64 + dx) as usize, (cy as i64 + dy) as usize);
        let k = ((y - p.y0) * p.w + x - p.x0) * 3;
        let want = s.trace(0.0, x as f64 + 0.5, y as f64 + 0.5).stokes[0];
        let got = [f.i[y * f.width + x], p.v[k], p.v[k + 1], p.v[k + 2]];
        let e: [f64; 4] = std::array::from_fn(|c| (got[c] as f64 - want[c]) / i_max);
        println!("pixel ({dx:+}, {dy:+}) from the centre: I, Q, U, V over I_max {:?}, error {} (tol 1e-3)", want.map(|v| (v / i_max * 1e4).round() / 1e4), e.map(|e| format!("{e:.1e}")).join(" "));
        assert!(e.iter().all(|e| e.abs() < 1e-3));
    }
}

/// How many nodes the real surface needs, against a much finer grid.
#[test]
fn disc_grid_converges() {
    for (name, s) in models().into_iter().take(4) {
        let at = |g: [usize; 2]| {
            let mut s = s.clone();
            s.disc_grid = g;
            s.spectrum.lambda_nm = vec![450.0];
            let s = Session::open(s).unwrap();
            let t = std::time::Instant::now();
            (s.render(0.0), t.elapsed().as_secs_f64())
        };
        let (best, _) = at([513, 1024]);
        let i_max = best.i.iter().copied().fold(0.0, f32::max) as f64;
        for (g, tol) in [([33, 64], 2.5e-2), ([65, 128], 1e-2), ([129, 256], 5e-3)] {
            let (f, t) = at(g);
            let e = |a: &[f32], b: &[f32]| {
                let d = a.iter().zip(b).map(|(a, b)| (*a as f64 - *b as f64).abs() / i_max);
                (d.clone().fold(0.0, f64::max), (d.map(|x| x * x).sum::<f64>() / a.len() as f64).sqrt())
            };
            let (i, q) = (e(&f.i, &best.i), f.quv.as_ref().map_or((0.0, 0.0), |q| e(&q.v, &best.quv.as_ref().unwrap().v)));
            println!("{name}: grid {g:?}: largest and rms error over I_max: I {:.1e} {:.1e}, QUV {:.1e} {:.1e}; residual {:.1e}; {t:.2} s (tol {tol:.0e} for the largest)", i.0, i.1, q.0, q.1, f.report.disc_grid_residual);
            assert!(i.0.max(q.0) < tol);
        }
    }
}

/// The unresolved star far out against `ns-surf`'s own integral of the lensed
/// disc for an observer at infinity, a different route to the same flux.
#[test]
fn far_flux_is_that_of_ns_surf() {
    for (name, mut s) in models().into_iter().take(4) {
        s.disc_grid = [65, 128];
        s.clock.end_radius_px = 0.25;
        let mut s = Session::open(s).unwrap();
        let tau = s.clock.tau_end_s;
        let ev = s.optics.event(tau);
        // Put the spin axis at its inclination to this camera, not to the Sun.
        let i = s.shot.star.inclination_deg.to_radians();
        let (e1, _) = perp_basis(ev.r_hat);
        let z = comb(ev.r_hat, i.cos(), e1, i.sin());
        let x = unit(comb(ev.r_hat, 1.0, z, -i.cos()));
        s.star_axes = [x, cross(z, x), z];
        let f = s.render(tau);
        let v = camera::View::new(&s.camera, &ev);
        let d = v.to_static([0.0, 0.0, 1.0]).0;
        let mut p = params(&s.shot.star).unwrap();
        p.distance_cm = ev.r_cm;
        let model = ns_surf::ensemble::Star::new(&p);
        // To the static camera at r: nu_infinity = nu lapse/D, and F = D F_static.
        let nu: Vec<f64> = s.nu.iter().take(2).map(|n| n / d * ev.lapse).collect();
        let mut want = vec![0.0; nu.len()];
        model.earth_spectrum(s.pose(tau).phi_rot, &nu, &mut want, 24);
        for b in 0..nu.len() {
            let (want, got) = (want[b] * d, f.report.star_flux_image[b]);
            println!("{name}: F at {:.0} nm, r = {:.3e} cm, D = {d:.6}: ns-surf {want:.6e}, frame {got:.6e}, relative {:.1e} (tol 2e-3)", 3e17 / s.nu[b], ev.r_cm, got / want - 1.0);
            assert!((got / want - 1.0).abs() < 2e-3);
        }
    }
}

/// Point-like and resolved forms of a star with a temperature map carry the
/// same flux: the image against the quadrature, on both sides of the switch.
#[test]
fn mapped_star_flux_through_the_transition() {
    let slab = MapSpec::Slab { chi: 0.01 };
    for (name, map) in [("caps", MapSpec::Caps { edge: 0.8, cold: 0.5 }), ("slab", slab), ("tube", TUBE)] {
        let mut s = star(map, MatterSpec::BlackBody);
        // The PSF works on radiance, so flux is exact to 1/f^2: a 4k focal length.
        (s.camera.width, s.camera.height) = (3840, 2160);
        s.spectrum.lambda_nm = vec![450.0];
        let s = Session::open(s).unwrap();
        let r_px = |tau: f64| {
            let ev = s.optics.event(tau);
            disc::DiscGeom::new(&s.camera, &camera::View::new(&s.camera, &ev), &lens::LensTable::new(&*s.optics.lens(ev.r_cm))).radius_px
        };
        let mut sides = vec![];
        for want in [2.0, disc::CLOUD_RADIUS_HEAT_PX, 90.0, 200.0] {
            let (mut lo, mut hi) = (0.0, s.clock.tau_end_s);
            for _ in 0..60 {
                let m = 0.5 * (lo + hi);
                if r_px(m) > want { lo = m } else { hi = m }
            }
            for tau in [lo, hi] {
                let mut scene = s.scene(tau);
                scene.disc_grid.flux_nodes = 768;
                let r = render_tiles(&scene, &s.camera, tau, &s.nu, &|_| ());
                let e = r.star_flux_image[0] / r.star_flux[0] - 1.0;
                println!("{name}: limb radius {:.2} px, {}: image over converged quadrature - 1 = {e:.1e} (tol 1e-6)", r.star_radius_px, r.star_mode);
                assert!(e.abs() < 1e-6);
                if want == disc::CLOUD_RADIUS_HEAT_PX {
                    sides.push((r.star_mode, r.star_flux_image[0]));
                }
            }
        }
        // Two proper times a rounding error apart, on both sides of the switch.
        assert_eq!((&*sides[0].0, &*sides[1].0), ("raster", "cloud"));
        let jump = sides[0].1 / sides[1].1 - 1.0;
        println!("{name}: flux of the disc over flux of the point cloud - 1 at the switch: {jump:.1e} (tol 1e-6)");
        assert!(jump.abs() < 1e-6);
    }
}
#[test]
#[ignore]
fn zz_thin_probe() {
    let (_, s) = models().remove(4);
    let t0 = std::time::Instant::now();
    let node = |k: &str, d: usize| std::env::var(k).map_or(d, |v| v.parse().unwrap());
    let nd = Nodes { hemisphere: node("NH", 21), t: node("NT", 49), phi: node("NP", 32), per_e_fold: node("NE", 8) };
    let m = Magnetised::new(&s.star, (4.75e14, 1.4e15), nd).unwrap();
    println!("built {:.1} s", t0.elapsed().as_secs_f64());
    let mut rows = vec![];
    for i in 0..3000u64 {
        let u = |k: u64| mock::uniform(11 + k, i);
        let z = 2.0 * u(0) - 1.0;
        let (r, a) = ((1.0 - z * z).sqrt(), 6.2831853 * u(1));
        let n = unit([r * a.cos(), r * a.sin(), z]);
        let (e1, e2) = perp_basis(n);
        let mu = u(2);
        let b = 6.2831853 * u(3);
        let k = unit(comb(n, mu, comb(e1, b.cos(), e2, b.sin()), (1.0 - mu * mu).sqrt()));
        let q = m.star.patch(n, 0.0);
        let (mut x, mut y) = ([[0.0; 4]; 3], [[0.0; 4]; 3]);
        m.radiance(n, k, 0.0, &NU, &mut x);
        m.direct(n, k, 0.0, &NU, &mut y);
        let kb = dot(k, q.b_hat).abs().clamp(0.0, 1.0).acos();
        for j in 0..3 {
            let p = ns_core::spectral::planck_nu(NU[j], q.t_s);
            let e = |c: usize| (x[j][c] - y[j][c]) / p;
            rows.push((e(0), e(1), e(2), y[j][0] / p, kb, dot(m.star.magnetic_axis(0.0), n), mu, NU[j]));
        }
    }
    let rms = |f: &dyn Fn(&(f64, f64, f64, f64, f64, f64, f64, f64)) -> bool, c: usize| { let v: Vec<f64> = rows.iter().filter(|r| f(r)).map(|r| [r.0, r.1, r.2][c]).collect(); (v.iter().map(|v| v * v).sum::<f64>() / v.len().max(1) as f64).sqrt() };
    for (a, b) in [(0.0, 0.05), (0.05, 0.1), (0.1, 0.2), (0.2, 0.4), (0.4, 0.8), (0.8, 1.6)] {
        println!("angle k,B {a}..{b}: rms I {:.1e} Q {:.1e} U {:.1e}, n {}", rms(&|r| r.4 >= a && r.4 < b, 0), rms(&|r| r.4 >= a && r.4 < b, 1), rms(&|r| r.4 >= a && r.4 < b, 2), rows.iter().filter(|r| r.4 >= a && r.4 < b).count());
    }
    for (a, b) in [(0.0, 0.01), (0.01, 0.05), (0.05, 0.2), (0.2, 0.6), (0.6, 1.0)] {
        println!("|cos theta_B| {a}..{b}: rms I {:.1e}", rms(&|r| r.5.abs() >= a && r.5.abs() < b, 0));
    }
    for (a, b) in [(0.0, 0.05), (0.05, 0.2), (0.2, 0.6), (0.6, 0.9), (0.9, 1.0)] {
        println!("mu {a}..{b}: rms I {:.1e}", rms(&|r| r.6 >= a && r.6 < b, 0));
    }
    for v in NU { println!("nu {v:e}: rms I {:.1e}, mean I {:.3}", rms(&|r| r.7 == v, 0), rows.iter().filter(|r| r.7 == v).map(|r| r.3).sum::<f64>() / (rows.len() / 3) as f64); }
    rows.sort_by(|a, b| b.0.abs().total_cmp(&a.0.abs()));
    for r in &rows[..14] { println!("{:+.2e} I {:.3} angle kB {:.3} cosB {:+.4} mu {:.3} nu {:.1e}", r.0, r.3, r.4, r.5, r.6, r.7); }
}
