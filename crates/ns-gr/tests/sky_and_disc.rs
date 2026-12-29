//! Limb, point-source images, disc quadrature and the surface Jacobian.
use ns_gr::{camera::*, disc::*, exact, frame::*, orbit::CameraEvent, reference, star::Star, vec3::*};
use std::f64::consts::{PI, TAU};
mod common;
use common::*;

#[test]
fn limb_is_the_boosted_circle() {
    let mut rng = Rng(3);
    for (name, star, cam) in scenes() {
        let fr = Frame::new(&star, &cam);
        let l = fr.limb();
        let r = cam.event().position;
        let sx = star.b_max() / (cam.event().r / (1.0 - star.r_g() / cam.event().r).sqrt());
        let cx = (1.0 - star.radius() / cam.event().r).max(0.0); // sign only
        assert!(cx >= 0.0);
        let mut worst = 0f64;
        for _ in 0..200 {
            let t = unit_orthogonal(rng.direction(), r, "t");
            // the static cosine without cancellation is what the frame uses
            let c = ((1.0 - sx) * (1.0 + sx)).max(0.0).sqrt();
            let n = cam.sight_of_static(combine(-c, r, sx, t, 0.0, r)).0;
            worst = worst.max(l.depth(n).abs() / l.radius);
        }
        // the naive cosine above costs 1e-16/cos near the surface
        let tol = if name.contains("surface") { 1e-12 } else { 2e-15 + 1e-15 / l.radius };
        println!("{name}: limb radius {:.6} rad, worst relative distance {worst:.1e}, tol {tol:.1e}", l.radius);
        assert!(worst < tol);
        assert!(l.depth(cam.sight_of_static(scale(r, -1.0)).0) > 0.0, "{name}: centre of the star outside its limb");
    }
    // star over more than half of the camera sky: fast infall just above the surface
    let (_, star, _) = scenes().remove(0);
    for v in [[0.0, 0.0, 0.9], [0.0, 0.0, -0.9], [0.0, 0.8, 0.3]] {
        let mut ev = CameraEvent::static_at(&star, 1.3e6, [0.0, 0.0, 1.0]);
        ev.velocity = v;
        ev.gamma = 1.0 / (1.0 - dot(v, v)).sqrt();
        let cam = Camera::from_event(&star, ev, [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], Projection::Equidistant { f_px: 400.0 }, 1920, 1080);
        let fr = Frame::new(&star, &cam);
        let l = fr.limb();
        let mut n_in = 0;
        for _ in 0..2000 {
            let n = rng.direction();
            let mut run = Run::new();
            fr.trace_sights(&[unit(n, "n")], &mut run);
            assert_eq!(run.hits == 1, l.depth(n) > 0.0, "velocity {v:?}, sight {n:?}, limb {l:?}");
            n_in += run.hits;
        }
        println!("velocity {v:?}: limb radius {:.4} rad, {n_in}/2000 of the sky on the star", l.radius);
    }
}

#[test]
fn coverage_sums_to_the_solid_angle_and_matches_supersampling() {
    let mut rng = Rng(5);
    for (name, star, cam) in scenes() {
        if !["hero 100 km", "millisecond pulsar", "close, 0.4 c", "far 1e4 km"].contains(&name) {
            continue;
        }
        let fr = Frame::new(&star, &cam);
        let l = fr.limb();
        let mut worst = 0f64;
        let mut k = 0;
        while k < 16 {
            // a pixel on the limb
            let t = unit_orthogonal(rng.direction(), l.center, "t");
            let Some((x, y)) = cam.project(combine(l.radius.cos(), l.center, l.radius.sin(), t, 0.0, t)) else { continue };
            if !(x > 1.0 && y > 1.0 && x < 1919.0 && y < 1079.0) {
                k += 1; // the limb may be outside this image
                continue;
            }
            let (i, j) = (x as u32, y as u32);
            // golden-ratio lattice: no alignment with the pixel's edges
            const M: usize = 100_000;
            let n = (0..M)
                .filter(|&a| {
                    let u = (a as f64 + 0.5) / M as f64;
                    l.depth(cam.sight(i as f64 + u, j as f64 + (a as f64 * 0.618_033_988_749_894_9).fract())) > 0.0
                })
                .count();
            worst = worst.max((fr.coverage(i, j) - n as f64 / M as f64).abs());
            k += 1;
        }
        println!("{name}: coverage against 1e5 lattice samples, worst difference {worst:.1e}, tol 1e-4 (sampling)");
        assert!(worst < 1e-4);
    }
    // whole disc in view: sum of coverage x solid angle = solid angle of the cap
    let (_, star, cam0) = scenes().remove(0);
    let ev = *cam0.event();
    for f_px in [600.0, 1000.0] {
        let cam = Camera::from_event(&star, ev, cross(ev.normal, ev.position), ev.normal, Projection::Pinhole { f_px }, 900, 900);
        let fr = Frame::new(&star, &cam);
        let l = fr.limb();
        let mut sum = 0.0;
        for j in 0..900 {
            for i in 0..900 {
                let c = fr.coverage_with(&l, i, j);
                sum += c * cam.pixel_solid_angle(i as f64 + 0.5, j as f64 + 0.5);
            }
        }
        let want = 4.0 * PI * (0.5 * l.radius).sin().powi(2);
        let err = sum / want - 1.0;
        let rho = l.radius * f_px;
        println!("limb radius {rho:.0} px: sum of coverage {sum:.10} sr, cap {want:.10} sr, rel err {err:.1e}, tol 2e-6");
        assert!(err.abs() < 2e-6);
    }
}

#[test]
fn images_return_to_their_source_with_the_right_magnification() {
    let mut rng = Rng(17);
    for (name, star, cam) in scenes() {
        let fr = Frame::new(&star, &cam);
        let (rg, r) = (star.r_g(), cam.event().r);
        let (mut back, mut mag, mut visible) = (0f64, 0f64, 0);
        for _ in 0..60 {
            let s = rng.direction();
            let im = fr.images(s, 4);
            assert_eq!(im.len(), 5);
            for (n, im) in im.iter().enumerate() {
                assert_eq!(im.order as usize, n);
                assert!(im.magnification.signum() == if n % 2 == 0 { 1.0 } else { -1.0 }, "{name}: parity of {im:?}");
                let hit = reference::trace_sight(&star, &cam, im.n_cam);
                assert_eq!(hit.star, im.occulted, "{name}: {im:?}");
                if im.occulted {
                    continue;
                }
                visible += 1;
                // slope of the map: rounding of n_cam is amplified by it
                let amp = 1.0 / im.magnification.abs().sqrt().min(1.0);
                back = back.max(angle(hit.dir, s) / amp / amp);
                assert!((hit.g / im.g - 1.0).abs() < 1e-13);
                // signed area of the image of a small triangle (difference quotient)
                let h = 1e-5 * im.magnification.abs().recip().min(1.0);
                let (a, b) = {
                    let a = unit_orthogonal(rng.direction(), s, "a");
                    (a, cross(s, a))
                };
                let at = |d: V3, k: f64| fr.images(unit(add(s, scale(d, k)), "s"), 4)[n].n_cam;
                let da = add(at(a, h), scale(at(a, -h), -1.0));
                let db = add(at(b, h), scale(at(b, -h), -1.0));
                // camera axes (right, up, forward) are left-handed in this order
                let area = -dot(cross(da, db), im.n_cam) / (4.0 * h * h);
                mag = mag.max((area / im.magnification - 1.0).abs());
            }
            // the batch
            let mut out = vec![];
            fr.images_batch(&[s], &mut out);
            for (a, b) in out[0].iter().zip(&im) {
                assert_eq!((a.order, a.sense, a.occulted), (b.order, b.sense, b.occulted), "{name}: {a:?} {b:?}");
                if !a.occulted {
                    let e = angle(a.n_cam, b.n_cam);
                    let m = (a.magnification / b.magnification - 1.0).abs();
                    assert!(e < 4e-15 && m < 1e-9, "{name}: batch differs by {e:e} rad, magnification {m:e}: {a:?} {b:?}");
                }
            }
        }
        println!("{name}: {visible}/300 visible; source recovered to {back:.1e} rad (tol 1e-13), magnification against differences {mag:.1e} (tol 2e-5), limb sweeps {:.4} pi",
            exact::sweep_to_infinity(rg, r, (star.b_max() / (r / (1.0 - rg / r).sqrt())).min(1.0).asin()) / PI);
        assert!(back < 1e-13 && mag < 2e-5);
    }
}

#[test]
fn images_on_the_axis() {
    let (_, star, cam) = scenes().remove(0);
    let fr = Frame::new(&star, &cam);
    let r = cam.event().position;
    let im = fr.images(r, 1)[0];
    assert!(im.magnification.is_finite() && im.magnification > 0.0);
    let near = fr.images(unit(add(r, scale(cam.event().normal, 1e-6)), "s"), 0)[0];
    let e = im.magnification / near.magnification - 1.0;
    println!("source straight behind the camera: magnification {:.12}, 1e-6 rad off axis rel diff {e:.1e}, tol 1e-5", im.magnification);
    assert!(e.abs() < 1e-5);
    // light of the same source that went round the star once comes from a ring
    let ring = fr.images(r, 1)[1];
    assert!(ring.magnification.is_infinite() && (ring.order, ring.sense) == (1, -1), "{ring:?}");
    // Einstein ring
    let im = fr.images(scale(r, -1.0), 0)[0];
    println!("Einstein ring: magnification {:e}, expected infinite up to the rounding of the direction (> 1e12)", im.magnification);
    assert!(im.magnification > 1e12);
}

#[test]
fn disc_weights_and_convergence() {
    for (name, star, cam) in scenes() {
        let fr = Frame::new(&star, &cam);
        let l = fr.limb();
        let nodes = fr.disc(24, 48);
        let sum: f64 = nodes.iter().map(|n| n.weight).sum();
        let want = 4.0 * PI * (0.5 * l.radius).sin().powi(2);
        // a smooth surface pattern with every node output in it
        let flux = |nr, na| -> f64 {
            fr.disc(nr, na)
                .iter()
                .map(|n| n.weight * n.g.powi(3) * (1.0 + 0.5 * n.cos_em) * (1.0 + 0.3 * n.n_body[2] + 0.2 * n.n_body[0] * n.n_body[1]) * (0.2 * n.k_body[0]).exp())
                .sum()
        };
        let (f0, f1, f2) = (flux(12, 24), flux(24, 48), flux(48, 96));
        println!("{name}: sum of weights {sum:.14} sr, cap {want:.14} sr, rel err {:.1e} (tol 1e-13); 12x24 {:.1e}, 24x48 {:.1e} (tol 1e-11)",
            sum / want - 1.0, f0 / f2 - 1.0, f1 / f2 - 1.0);
        // near the surface the limb radius itself carries 1e-16/delta
        assert!((sum / want - 1.0).abs() < 1e-13 && (f1 / f2 - 1.0).abs() < 1e-11, "{name}");
    }
}

#[test]
fn disc_at_infinity_is_the_limit_of_a_distant_camera() {
    let rng = &mut Rng(23);
    for spin in [0.8905747, 4000.0] {
        let star = Star::new(GM_SUN * 1.4, 1.1e6).with_spin([0.3, 0.2, 1.0], [1.0, 0.0, 0.0], spin);
        let obs = rng.direction();
        let nodes = disc_at_infinity(&star, obs, 0.3, 20, 40);
        let sum: f64 = nodes.iter().map(|n| n.weight).sum();
        let want = PI * star.b_max().powi(2);
        println!("spin {spin}: sum of weights {sum:.8e} cm^2, pi b_max^2 {want:.8e}, rel err {:.1e}, tol 1e-14", sum / want - 1.0);
        assert!((sum / want - 1.0).abs() < 1e-14);
        // node by node against a static camera at r: same azimuths when the
        // camera's orbit frame is lined up with the observer's sky axes
        let r = 1e11;
        let mut ev = CameraEvent::static_at(&star, r, obs);
        let up = unit_orthogonal(star.axis(), obs, "up");
        ev.normal = up; // phi_hat = up x obs = right
        let delay = exact::light_time(star.r_g(), star.radius(), 0.0, r);
        ev.t = 0.3 + delay;
        let cam = Camera::from_event(&star, ev, cross(up, obs), up, Projection::Pinhole { f_px: 1e8 }, 100, 100);
        let near = Frame::new(&star, &cam).disc(20, 40);
        let mut worst = [0f64; 6];
        for (a, b) in nodes.iter().zip(&near) {
            let e = [
                norm(add(a.n_body, scale(b.n_body, -1.0))),
                norm(add(a.k_body, scale(b.k_body, -1.0))),
                (a.g / b.g - 1.0).abs(),
                (a.pol[0] - b.pol[0]).hypot(a.pol[1] - b.pol[1]),
                (a.delay - (b.delay - delay)).abs() * exact::C_CGS / star.r_g(),
                (a.weight / (b.weight * r * r) - 1.0).abs(),
            ];
            for k in 0..6 {
                worst[k] = worst[k].max(e[k]);
            }
        }
        let tol = 20.0 * star.radius() / r;
        println!("  camera at {r:.0e} cm: worst n {:.1e} k {:.1e} g {:.1e} pol {:.1e} delay {:.1e} weight {:.1e}, tol 20 R/r = {tol:.1e}",
            worst[0], worst[1], worst[2], worst[3], worst[4], worst[5]);
        assert!(worst.iter().all(|e| *e < tol));
    }
}

#[test]
fn disc_flux_equals_the_sum_over_pixels() {
    let (_, star, cam0) = scenes().remove(4); // the millisecond pulsar
    let ev = *cam0.event();
    let r = ev.position;
    let cam = Camera::from_event(&star, ev, cross(ev.normal, r), ev.normal, Projection::Equidistant { f_px: 400.0 }, 1200, 1200);
    let fr = Frame::new(&star, &cam);
    let l = fr.limb();
    let intensity = |n_z: f64, cos_em: f64| (1.0 + 0.6 * cos_em) * (1.0 + 0.5 * n_z);
    let mut run = Run::new();
    let mut sum = 0.0;
    for j in 0..1200u32 {
        for i in (0..1200u32).step_by(40) {
            fr.trace_run(i, j, 40, &mut run);
            for k in 0..40 {
                let c = fr.coverage_with(&l, i + k as u32, j);
                if c == 0.0 {
                    continue;
                }
                // limb pixels whose centre is on the sky: the star's edge value there
                let (g, z, ce) = if run.hit[k] != 0 {
                    (run.g[k], run.dir[2][k], run.cos_em[k])
                } else {
                    let (x, y) = (i as f64 + k as f64 + 0.5, j as f64 + 0.5);
                    let n = cam.sight(x, y);
                    let t = unit_orthogonal(n, l.center, "t");
                    let rho = l.radius * (1.0 - 1e-9);
                    let e = reference::trace_sight(&star, &cam, unit(combine(rho.cos(), l.center, rho.sin(), t, 0.0, t), "n"));
                    (e.g, e.dir[2], e.cos_em)
                };
                sum += c * cam.pixel_solid_angle(i as f64 + k as f64 + 0.5, j as f64 + 0.5) * g.powi(3) * intensity(z, ce);
            }
        }
    }
    let want: f64 = fr.disc(48, 96).iter().map(|n| n.weight * n.g.powi(3) * intensity(n.n_body[2], n.cos_em)).sum();
    println!("flux: pixels {sum:.8}, disc quadrature {want:.8}, rel err {:.1e}, tol 2e-4 (limb radius {:.0} px)", sum / want - 1.0, l.radius * 400.0);
    assert!((sum / want - 1.0).abs() < 2e-4);
}

#[test]
fn surface_jacobian_against_differences() {
    let mut rng = Rng(29);
    for (name, star, cam) in scenes() {
        let fr = Frame::new(&star, &cam);
        let l = fr.limb();
        let mut worst = 0f64;
        for _ in 0..40 {
            // a point well inside the limb
            let t = unit_orthogonal(rng.direction(), l.center, "t");
            let rho = l.radius * 0.97 * rng.u().sqrt();
            let n = combine(rho.cos(), l.center, rho.sin(), t, 0.0, t);
            let Some((x, y)) = cam.project(n) else { continue };
            let j = fr.surface_jacobian(x, y);
            let at = |k: V3| reference::trace_sight(&star, &cam, unit(k, "n")).dir;
            let h = 3e-4 * (l.radius - rho);
            let (a, b) = {
                let a = unit_orthogonal(rng.direction(), n, "a");
                (a, cross(n, a))
            };
            let da = add(at(add(n, scale(a, h))), scale(at(add(n, scale(a, -h))), -1.0));
            let db = add(at(add(n, scale(b, h))), scale(at(add(n, scale(b, -h))), -1.0));
            let area = dot(cross(da, db), at(n)) / (4.0 * h * h) * star.radius().powi(2);
            // orientation: camera axes are left-handed, and an outward normal faces the camera
            worst = worst.max((area * j - 1.0).abs());
        }
        println!("{name}: dOmega/dA x difference quotient - 1: {worst:.1e}, tol 1e-6");
        assert!(worst < 1e-6, "{name}");
    }
    let _ = TAU;
}
