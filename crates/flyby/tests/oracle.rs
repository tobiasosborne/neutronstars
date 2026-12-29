//! The rendered frame against the direct line-of-sight computation.
mod common;
use common::*;
use flyby::shot::PointingSpec;
use flyby::*;
use ns_render::math::*;
use ns_render::*;
use std::f64::consts::PI;

/// Interior pixels of the resolved disc equal the exact chain at the pixel
/// centre, in I, Q, U and V, for a moving camera in both pointing modes.
fn disc_against_the_exact_chain(pointing: PointingSpec, tau: f64) {
    disc_of(pointing, tau, None);
}
fn disc_of(pointing: PointingSpec, tau: f64, star: Option<(f64, f64)>) {
    const M: f64 = 12.0; // pixels
    {
        let mut sh = shot(960, 540);
        sh.camera.pointing = pointing;
        sh.star.inclination_deg = 50.0;
        if let Some((m, r)) = star {
            (sh.star.m_star_n, sh.star.radius_km) = (m, r);
        }
        let mut s = Session::open(sh).unwrap();
        s.surface = Box::new(Patterned);
        let f = s.render(tau);
        let p = f.quv.as_ref().unwrap();
        let nb = f.nu.len();
        let (mut worst, mut n) = ([0f64; 4], 0);
        let i_max = f.i.iter().copied().fold(0.0, f32::max) as f64;
        for y in (0..f.height).step_by(11) {
            for x in (0..f.width).step_by(11) {
                let c = |dx: f64, dy: f64| s.trace(tau, x as f64 + 0.5 + dx, y as f64 + 0.5 + dy).hit;
                // Clear of the limb: the PSF sees only the disc.
                if [(0.0, 0.0), (M, 0.0), (-M, 0.0), (0.0, M), (0.0, -M)].iter().any(|d| !c(d.0, d.1)) {
                    continue;
                }
                // Mean over PSF and pixel: f + (var/2) Laplacian f, with
                // var = sigma^2 + 1/12 per axis.
                let at = |dx: f64, dy: f64| s.trace(tau, x as f64 + 0.5 + dx, y as f64 + 0.5 + dy).stokes;
                let (t, n4) = (at(0.0, 0.0), [at(1.0, 0.0), at(-1.0, 0.0), at(0.0, 1.0), at(0.0, -1.0)]);
                n += 1;
                let want = |b: usize, c: usize| t[b][c] + 0.5 * (0.25 + 1.0 / 12.0) * (n4.iter().map(|s| s[b][c]).sum::<f64>() - 4.0 * t[b][c]);
                for b in [0, nb - 1] {
                    let k = ((y - p.y0) * p.w + x - p.x0) * 3 * nb;
                    let got = [f.i[(y * f.width + x) * nb + b], p.v[k + b], p.v[k + nb + b], p.v[k + 2 * nb + b]];
                    for c in 0..4 {
                        worst[c] = worst[c].max((got[c] as f64 - want(b, c)).abs() / i_max);
                    }
                }
            }
        }
        println!("{pointing:?} tau = {tau:e} s, R = {:.1} px, {n} pixels: largest |frame - exact|/I_max for I, Q, U, V = {:.1e} {:.1e} {:.1e} {:.1e} (tol 3e-5)",
            f.report.star_radius_px, worst[0], worst[1], worst[2], worst[3]);
        assert!(n > 100, "only {n} pixels compared");
        assert!(worst.iter().all(|w| *w < 3e-5));
    }
}

#[test]
fn disc_pixels_match_the_exact_chain_at_periastron() {
    disc_against_the_exact_chain(PointingSpec::Track, 0.0);
}
/// The most compact member of ns-surf's posterior sample, 1.96 r_g.
#[test]
fn disc_pixels_match_the_exact_chain_of_a_compact_star() {
    disc_of(PointingSpec::Track, 0.0, Some((2.14393, 12.4075)));
}
#[test]
fn disc_pixels_match_the_exact_chain_outbound() {
    disc_against_the_exact_chain(PointingSpec::Track, 9e-4);
}
#[test]
fn disc_pixels_match_the_exact_chain_inertial() {
    disc_against_the_exact_chain(PointingSpec::Inertial { reference_tau_s: 0.0 }, 3e-4);
}

/// Where the renderer puts the image of a star, the traced ray must point at
/// that star.
#[test]
fn star_images_trace_back_to_their_stars() {
    let s = Session::open(shot(1920, 1080)).unwrap();
    for tau in [-2e-3, 0.0, 5e-4] {
        let ev = s.optics.event(tau);
        let v = camera::View::new(&s.camera, &ev);
        let radial = s.optics.lens(ev.r_cm);
        let lt = lens::LensTable::new(&*radial);
        let tb = stars::ImageTables::new(&lt);
        let cat = mock::catalogue(1, 1, [0.0, 0.0, 1.0], mock::star_library((1e14, 3e15)), &[0]);
        let sx = stars::StarXform::new(&cat, &lt, &tb, &v, &s.camera);
        let (mut worst, mut n) = ([0f64; 2], [0; 2]);
        for i in 0..200_000u64 {
            let u = |k| mock::uniform(9, 3 * i + k);
            let z = 2.0 * u(0) - 1.0;
            let (sn, cs) = (2.0 * PI * u(1)).sin_cos();
            let d = [(1.0 - z * z).sqrt() * cs, (1.0 - z * z).sqrt() * sn, z];
            for (k, w) in [stars::Image::Primary, stars::Image::Secondary].into_iter().enumerate() {
                let Some((x, y, ..)) = sx.exact(d, w) else { continue };
                if !(x > 0.0 && x < 1920.0 && y > 0.0 && y < 1080.0) || n[k] > 400 {
                    continue;
                }
                let t = s.trace(tau, x, y);
                assert!(!t.hit);
                let got: V3 = serde_json::from_value(t.steps[11]["value"].clone()).unwrap();
                worst[k] = worst[k].max(norm(cross(got, d)).atan2(dot(got, d)));
                n[k] += 1;
            }
        }
        println!("tau {tau:e} s, r = {:.1} km, theta_limb = {:.3} rad, lens residual {:.1e} rad: {} primary images off by <= {:.1e} rad, {} secondary by <= {:.1e} rad (tol 1e-6 rad; a pixel is {:.1e} rad)",
            ev.r_cm / 1e5, lt.theta_limb, lt.residual, n[0], worst[0], n[1], worst[1], 1.0 / s.camera.f_px);
        assert!(n[0] > 300 && n[1] > 3);
        assert!(worst.iter().all(|w| *w < 1e-6));
    }
}

/// `CameraEvent::gyro` against a direct integration of the transport equation
/// dS^mu/dtau = -Gamma^mu_ab u^a S^b along the orbit (RK4, G = c = r_g = 1).
#[test]
fn gyro_triad_is_parallel_transported() {
    let s = Session::open(shot(64, 36)).unwrap();
    let o = &s.optics;
    let rg = o.r_g_cm();
    let (e, l) = (o.orbit.energy(), o.orbit.angular_momentum() / (rg * ns_core::cgs::C));
    // State: r, rdot, phi, S^t, S^r, S^phi in the orbital plane; start at
    // periastron with S along phi_hat of the camera's own frame.
    let f = |r: f64| 1.0 - 1.0 / r;
    let rp = o.orbit.r_peri() / rg;
    let ut = |r: f64| e / f(r);
    let up = |r: f64| l / (r * r);
    let rhs = |y: [f64; 6]| {
        let [r, rd, _, st, sr, sp] = y;
        let (a, b) = (ut(r), up(r));
        let gt = 0.5 / (r * r * f(r)); // Gamma^t_tr
        let gr = 0.5 * f(r) / (r * r); // Gamma^r_tt
        let g = |p: [f64; 3], q: [f64; 3]| {
            [-gt * (p[0] * q[1] + p[1] * q[0]), -(gr * p[0] * q[0] - gt * p[1] * q[1] - r * f(r) * p[2] * q[2]), -(p[1] * q[2] + p[2] * q[1]) / r]
        };
        let u = [a, rd, b];
        let (acc, ds) = (g(u, u), g(u, [st, sr, sp]));
        [rd, acc[1], b, ds[0], ds[1], ds[2]]
    };
    // e_phi boosted along phi: S = (gamma beta, 0, gamma) on static legs.
    let gb = l / rp;
    let gamma = (1.0 + gb * gb).sqrt();
    let mut y = [rp, 0.0, 0.0, gb / f(rp).sqrt(), 0.0, gamma / rp];
    let tau = 2.5e-3;
    let n = 200_000;
    let h = tau * ns_core::cgs::C / rg / n as f64;
    for _ in 0..n {
        let add = |a: [f64; 6], b: [f64; 6], k: f64| std::array::from_fn(|i| a[i] + k * b[i]);
        let k1 = rhs(y);
        let k2 = rhs(add(y, k1, 0.5 * h));
        let k3 = rhs(add(y, k2, 0.5 * h));
        let k4 = rhs(add(y, k3, h));
        y = std::array::from_fn(|i| y[i] + h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]));
    }
    let ev = o.event(tau);
    let p0 = o.event(0.0);
    // The same gyroscope from the triad: phi_hat at periastron.
    let f0 = cross(p0.orbit_normal, p0.r_hat);
    let g = [0, 1, 2].map(|k| ev.gyro[k]);
    let on_b = add(comb(g[0], f0[0], g[1], f0[1]), scale(g[2], f0[2]));
    // Boosted leg n -> static components: n + (gamma beta . n) gamma beta/(1 + gamma).
    let b2 = dot(ev.beta, ev.beta);
    let gm = 1.0 / (1.0 - b2).sqrt();
    let w = scale(ev.beta, gm);
    let st = comb(on_b, 1.0, w, dot(w, on_b) / (1.0 + gm));
    let ph = cross(ev.orbit_normal, ev.r_hat);
    let got = [dot(w, on_b), dot(st, ev.r_hat), dot(st, ph)];
    let want = [y[3] * f(y[0]).sqrt(), y[4] / f(y[0]).sqrt(), y[5] * y[0]];
    println!("r = {:.3} r_g (integrated {:.3}), swept {:.3} rad; gyroscope (t, r, phi) on static legs: integrated {want:.9?}, closed form {got:.9?}", ev.r_cm / rg, y[0], ev.phi_rad);
    for (a, b) in got.iter().zip(want) {
        assert!((a - b).abs() < 1e-8, "{a} against {b}");
    }
    for i in 0..3 {
        for j in 0..3 {
            assert!((dot(ev.gyro[i], ev.gyro[j]) - (i == j) as u8 as f64).abs() < 1e-14);
        }
    }
}

/// The critical impact parameter lies close below the limb of a compact star;
/// ns-gr covers R >= 1.6 r_g.
#[test]
fn lens_table_resolves_the_limb_of_compact_stars() {
    for (m, r_km) in [(1.36, 12.24), (2.14393, 12.4075), (2.0, 10.5), (2.0, 9.6)] {
        let mut sh = shot(64, 36);
        (sh.star.m_star_n, sh.star.radius_km) = (m, r_km);
        let s = Session::open(sh).unwrap();
        for tau in [0.0, 0.1] {
            let ev = s.optics.event(tau);
            let radial = s.optics.lens(ev.r_cm);
            let t = lens::LensTable::new(&*radial);
            let (mut worst, mut back) = ((0f64, 0.0), 0f64);
            // Dense towards the limb.
            for i in 0..4000 {
                let th = (t.theta_limb * (1.0 + 1e-7 * (PI / t.theta_limb * 1e7).powf(i as f64 / 3999.0))).min(PI);
                let phi = radial.sky_angle(th);
                let e = (t.sky_angle(th) - phi).abs() / th;
                if e > worst.0 {
                    worst = (e, th / t.theta_limb - 1.0);
                }
                if phi > t.phi_min {
                    back = back.max((t.image(phi).0 / th - 1.0).abs());
                }
            }
            println!("R = {:.3} r_g, r = {:.0} km, smallest sky angle {:+.4} rad: forward error {:.1e} theta (at theta/theta_limb - 1 = {:.1e}, tol 1e-9), inverse {back:.1e} theta (tol 1e-7)",
                r_km * 1e5 / s.optics.r_g_cm(), ev.r_cm / 1e5, t.phi_min, worst.0, worst.1);
            assert!(worst.0 < 1e-9 && back < 1e-7);
        }
    }
}

/// Light that turns by more than a full circle past the limb gives every star a
/// third image. The renderer has two and must refuse.
#[test]
fn a_third_image_is_refused() {
    let cat = mock::catalogue(1000, 5, [0.0, 0.0, 1.0], mock::star_library((1e14, 3e15)), &[0]);
    for (r_km, refused) in [(10.8, false), (9.6, true)] {
        let mut sh = shot(64, 36);
        (sh.star.m_star_n, sh.star.radius_km) = (2.0, r_km);
        let s = Session::open(sh).unwrap();
        let mut sc = s.scene(0.0);
        sc.stars = Some(&cat);
        let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| render_frame(&sc, &s.camera, 0.0, &s.nu)));
        println!("R = {:.3} r_g: refused {}, expected {refused}", r_km * 1e5 / s.optics.r_g_cm(), r.is_err());
        assert_eq!(r.is_err(), refused);
    }
}
