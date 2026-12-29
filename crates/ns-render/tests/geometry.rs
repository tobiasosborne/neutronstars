mod common;
use common::*;
use ns_render::camera::View;
use ns_render::lens::LensTable;
use ns_render::limb::{moments, polygon_area};
use ns_render::math::*;
use ns_render::mock::*;
use ns_render::psf::*;
use ns_render::*;
use std::f64::consts::PI;

fn row(what: &str, exp: f64, got: f64, tol: f64) {
    println!("{what:58} expected {exp:+.12e} computed {got:+.12e} err {:+.1e} tol {tol:.0e}", got - exp);
    assert!((got - exp).abs() <= tol, "{what}: {got} vs {exp}");
}

/// gr.camera-aberration (James et al. 2015 eq. A.9), typed out here from the
/// entry: velocity along e_y, n_F the direction of motion in the static frame.
#[test]
fn boost_matches_the_james_aberration_formula() {
    for beta in [0.0, 1e-4, 0.35, 0.9] {
        let b = Boost::new([0.0, beta, 0.0]);
        for k in 0..50 {
            let (z, f) = (2.0 * uniform(1, 2 * k) - 1.0, 2.0 * PI * uniform(1, 2 * k + 1));
            let s = (1.0 - z * z).sqrt();
            let n = [s * f.cos(), s * f.sin(), z]; // N in the camera frame
            let q = 1.0 - beta * n[1];
            let g = (1.0f64 - beta * beta).sqrt();
            let nf = [-g * n[0] / q, (-n[1] + beta) / q, -g * n[2] / q];
            let (e, v) = b.inverse(1.0, n);
            for a in 0..3 {
                assert!((v[a] / e + nf[a]).abs() < 1e-14, "axis {a}: {} vs {}", -v[a] / e, nf[a]);
            }
            // gr.doppler-factor-sr: nu_cam/nu_st = sqrt(1-b^2)/(1 - b N_y).
            assert!((1.0 / e - g / q).abs() < 1e-13 / q);
            let (e2, v2) = b.forward(e, v);
            assert!((e2 - 1.0).abs() < 1e-13 && (0..3).all(|a| (v2[a] - n[a]).abs() < 1e-13));
        }
        println!("beta = {beta}: 50 directions agree with eq. A.9 and the Doppler factor to 1e-13");
    }
}

#[test]
fn tracking_puts_the_star_in_the_middle_with_the_orbit_normal_up() {
    for p in [Projection::Pinhole, Projection::Equidistant] {
        let c = Camera::with_hfov(640, 360, 1.0, p, Pointing::Track);
        let o = flat(1e7, 0.4);
        let ev = o.event(1e-3);
        let v = View::new(&c, &ev);
        let (_, n) = v.to_camera(scale(ev.r_hat, -1.0));
        let (x, y) = c.project(n).unwrap();
        row("star centre x", 320.0, x, 1e-9);
        row("star centre y", 180.0, y, 1e-9);
        // u_x x u_y = -a (gr.camera-projection-convention).
        let k = cross(v.triad[0], v.triad[1]);
        assert!((0..3).all(|i| (k[i] + v.triad[2][i]).abs() < 1e-14));
        assert!(dot(v.triad[1], ev.orbit_normal) > 1.0 - 1e-12);
        for (x, y) in [(3.5, 7.5), (600.0, 100.0), (320.0, 180.0)] {
            let (px, py) = c.project(c.ray(x, y)).unwrap();
            assert!((px - x).abs() < 1e-9 && (py - y).abs() < 1e-9);
            let (d, m) = v.to_static(c.ray(x, y));
            let (d2, n2) = v.to_camera(m);
            assert!((d - d2).abs() < 1e-14 && (0..3).all(|i| (n2[i] - c.ray(x, y)[i]).abs() < 1e-14));
        }
    }
}

/// Sum of Omega_pix against the exact solid angle of the image rectangle.
#[test]
fn pixel_solid_angles_tile_the_field() {
    let c = cam(640, 360, 60.0);
    let s: f64 = (0..360).flat_map(|y| (0..640).map(move |x| (x, y))).map(|(x, y)| c.omega_pix(x as f64 + 0.5, y as f64 + 0.5)).sum();
    let (a, b) = (320.0 / c.f_px, 180.0 / c.f_px);
    row("pinhole field, 4 atan(ab/sqrt(1+a^2+b^2))", 4.0 * (a * b / (1.0 + a * a + b * b).sqrt()).atan(), s, 0.12 / (c.f_px * c.f_px)); // midpoint rule
    let c = Camera::with_hfov(400, 400, 2.0, Projection::Equidistant, Pointing::Track);
    let s: f64 = (0..400).flat_map(|y| (0..400).map(move |x| (x as f64 + 0.5, y as f64 + 0.5))).filter(|(x, y)| (x - 200.0).hypot(y - 200.0) < 150.0).map(|(x, y)| c.omega_pix(x, y)).sum();
    row("equidistant cap, 2 pi (1 - cos 0.75)", 2.0 * PI * (1.0 - 0.75f64.cos()), s, 2e-3);
}

#[test]
fn lens_table_inverts_the_toy_lens() {
    for (tl, k) in [(0.16, 0.04), (0.02, 0.0005), (1e-5, 3e-11), (0.5, 0.2), (0.3, 0.0)] {
        let l = ToyLens { theta_limb: tl, rg_over_r: k };
        let t = LensTable::new(&l);
        let (mut e1, mut e2) = (0f64, 0f64);
        for i in 0..2000 {
            let phi = t.phi_min + (PI - t.phi_min) * uniform(7, i);
            // Exact inverse by bisection on the supplied function.
            let (mut a, mut b) = (tl, PI);
            for _ in 0..200 {
                let m = 0.5 * (a + b);
                if l.sky_angle(m) < phi { a = m } else { b = m }
            }
            let (th, d) = t.image(phi);
            e1 = e1.max((th - a).abs() / a);
            let s2 = (0.5 * a).sin().powi(2);
            e2 = e2.max((d * (1.0 + 0.5 * k / s2) - 1.0).abs());
        }
        println!("theta_limb {tl:e}, r_g/r {k:e}: max rel err theta {e1:.1e} (tol 1e-10), dtheta/dPhi {e2:.1e} (tol 1e-7), forward residual {:.1e}", t.residual);
        assert!(e1 < 1e-10 && e2 < 1e-7);
    }
}

/// Adaptive brute force: midpoint cells split until inside or outside.
fn brute(p: &[(f64, f64); 4]) -> [f64; 5] {
    // Parametrise the quadrilateral bilinearly; Gauss-Legendre in x after an
    // exact clip in y would share code with the closed form, so use a plain
    // 2000 x 2000 midpoint rule.
    let n = 2000;
    let mut s = [0.0; 5];
    for i in 0..n {
        for j in 0..n {
            let (u, v) = ((i as f64 + 0.5) / n as f64, (j as f64 + 0.5) / n as f64);
            let q = |k: fn(&(f64, f64)) -> f64| (1.0 - u) * (1.0 - v) * k(&p[0]) + u * (1.0 - v) * k(&p[1]) + u * v * k(&p[2]) + (1.0 - u) * v * k(&p[3]);
            let (x, y) = (q(|p| p.0), q(|p| p.1));
            let h2 = 1.0 - x * x - y * y;
            if h2 > 0.0 {
                for (a, b) in s.iter_mut().zip([1.0, h2.sqrt(), h2, x, y]) {
                    *a += b;
                }
            }
        }
    }
    let k = polygon_area(p) / (n * n) as f64;
    s.map(|v| v * k)
}

#[test]
fn limb_moments_match_brute_force() {
    // Parallelograms, for which the bilinear map has a constant Jacobian.
    let sq = |cx: f64, cy: f64, a: f64, b: f64, t: f64| {
        let (s, c) = t.sin_cos();
        [(-a, -b), (a, -b), (a, b), (-a, b)].map(|(x, y)| (cx + x * c - y * s, cy + x * s + y * c))
    };
    for (name, p) in [
        ("pixel across the limb", sq(0.93, 0.31, 0.05, 0.05, 0.4)),
        ("corner just inside", sq(0.74, 0.74, 0.05, 0.05, 0.1)),
        ("two limb crossings on one edge", sq(1.04, 0.0, 0.05, 0.3, 0.0)),
        ("disc inside the polygon", sq(0.2, -0.1, 1.5, 1.4, 0.7)),
        ("polygon inside the disc", sq(-0.3, 0.2, 0.1, 0.2, 1.1)),
        ("around the centre, larger than the disc on two sides", sq(0.1, 0.0, 0.4, 2.0, 0.3)),
        ("outside", sq(1.5, 0.3, 0.1, 0.1, 0.0)),
    ] {
        let (m, b) = (moments(&p), brute(&p));
        for (k, (g, e)) in [m.area, m.h1, m.h2, m.mx, m.my].into_iter().zip(b).enumerate() {
            row(&format!("{name}: moment {k}"), e, g, 4e-5 * polygon_area(&p).max(1e-3));
        }
    }
    // Whole disc: pi, 2 pi/3, pi/2, exactly.
    let m = moments(&sq(0.1, 0.2, 3.0, 3.0, 0.3));
    row("disc area", PI, m.area, 1e-14);
    row("hemisphere volume", 2.0 * PI / 3.0, m.h1, 1e-14);
    row("integral of h^2", PI / 2.0, m.h2, 1e-14);
}

/// A grid of 1/600 pixels must add up to the whole disc: tests cancellation.
#[test]
fn limb_moments_are_additive_at_pixel_scale() {
    let n = 1300;
    let d = 1.0 / 600.0;
    let mut s = [0.0; 3];
    for i in 0..n {
        for j in 0..n {
            let (x, y) = ((i as f64 - 650.3) * d, (j as f64 - 649.8) * d);
            let m = moments(&[(x, y), (x + d, y), (x + d, y + d), (x, y + d)]);
            s[0] += m.area;
            s[1] += m.h1;
            s[2] += m.h2;
        }
    }
    row("sum of 1.69e6 pixel areas", PI, s[0], 1e-10);
    row("sum of 1.69e6 pixel volumes", 2.0 * PI / 3.0, s[1], 1e-10);
    row("sum of 1.69e6 pixel h^2", PI / 2.0, s[2], 1e-10);
}

#[test]
fn psf_has_unit_sum_and_the_right_moments() {
    // M4 is four boxes convolved: mean 0, variance 4/12.
    let mut worst = [0f64; 4];
    for i in 0..=20_000 {
        let x = 37.0 + i as f64 / 20_000.0;
        let ((j, w), (k, v)) = (weights(x as f32), weights_f64(x));
        let m = |p: i32| w.iter().enumerate().map(|(t, w)| ((j + t as i32) as f64 + 0.5 - x).powi(p) * *w as f64).sum::<f64>();
        worst[0] = worst[0].max((m(0) - 1.0).abs());
        worst[1] = worst[1].max(m(1).abs());
        worst[2] = worst[2].max((m(2) - SIGMA_PX * SIGMA_PX).abs());
        assert!(j == k && w.iter().all(|w| *w >= 0.0));
        for t in 0..4 {
            worst[3] = worst[3].max((w[t] as f64 - v[t]).abs());
        }
    }
    println!("cubic B-spline, worst over 20001 phases: |sum - 1| {:.1e}, |centroid| {:.1e} px, |variance - 1/3| {:.1e} px^2, f32 - f64 {:.1e} (tol 2e-7, 3e-6, 3e-6, 3e-6)", worst[0], worst[1], worst[2], worst[3]);
    assert!(worst[0] < 2e-7 && worst[1..].iter().all(|w| *w < 3e-6));
    // Weights for half-cell means: together with the cell's own width they have
    // the moments of M4, and every cell is shared out completely.
    let c = |i: usize| -1.25 + 0.5 * i as f64;
    let m = |p: i32| HALF_CELLS.iter().enumerate().map(|(i, w)| w * c(i).powi(p)).sum::<f64>();
    row("half cells: sum", 1.0, m(0), 1e-15);
    row("half cells: variance", 1.0 / 3.0, m(2) + 0.25 / 12.0, 1e-15);
    row("half cells: share of an even cell", 0.5, HALF_CELLS[0] + HALF_CELLS[2] + HALF_CELLS[4], 1e-15);
    let s: f64 = SAMPLED.iter().map(|v| *v as f64).sum();
    row("samples: sum", 1.0, s, 1e-7);
    row("samples: variance", 1.0 / 3.0, (SAMPLED[0] + SAMPLED[2]) as f64, 1e-7);
}

#[test]
fn clock_is_monotone_and_invertible() {
    let c = Clock::new(60.0, 3600, 1e-3, 4.0);
    row("first instant", -4.0, c.tau(0.0), 1e-14);
    row("last instant", 4.0, c.tau(60.0), 1e-14);
    let mut last = f64::NEG_INFINITY;
    let mut e = 0f64;
    for i in 0..3600 {
        let f = c.frame(i);
        assert!(f.tau_s > last);
        last = f.tau_s;
        e = e.max((c.video(f.tau_s) - f.video_s).abs());
        let h = 1e-5;
        let d = (c.tau(f.video_s + h) - c.tau(f.video_s - h)) / (2.0 * h);
        assert!((d * f.slow_motion - 1.0).abs() < 1e-7, "frame {i}: d tau/d video = {d}, slow motion {}", f.slow_motion);
    }
    println!("video(tau(v)) - v: max {e:.1e} s (tol 1e-12); slow motion at periastron {:.1}, at the ends {:.4}", c.slow_motion(0.0), c.slow_motion(4.0));
    assert!(e < 1e-12);
}

/// The short cut for cells away from the limb, against the closed form, for
/// half-pixel cells of a disc of 20 to 2000 pixels radius.
#[test]
fn cell_moments_match_the_closed_form() {
    let (mut worst, mut n, mut none) = ([0f64; 4], 0, 0);
    for k in 0..200_000u64 {
        let u = |j: u64| mock::uniform(23, 8 * k + j);
        let step = 1.0 / (20.0 * 100f64.powf(u(0)));
        // Cells within 8 pixels of the limb.
        let (r, a, t) = (1.0 - (8.0 * u(1) - 2.0) * step, 6.3 * u(2), 6.3 * u(3));
        let (cx, cy, e, f) = (r * a.cos(), r * a.sin(), 0.5 * step * t.cos(), 0.5 * step * t.sin());
        let p = [(cx, cy), (cx + e, cy + f), (cx + e - f, cy + f + e), (cx - f, cy + e)];
        let m = limb::moments(&p);
        let area = limb::polygon_area(&p);
        let Some(q) = limb::cell_moments(&p, step) else {
            assert!(m.area.abs() < 1e-12 * area + 3e-15, "a cell that touches the disc was skipped: {p:?}, covered {:e}", m.area / area);
            none += 1;
            continue;
        };
        n += 1;
        if m.area < area * (1.0 - 1e-12) {
            assert_eq!(m, q);
            continue;
        }
        for (w, (a, b)) in worst.iter_mut().zip([(m.area, q.area), (m.h1, q.h1), (m.h2, q.h2), (m.mx, q.mx)]) {
            // Moments of the closed form carry rounding of 1e-16 per area.
            *w = w.max((a - b).abs() / (if a == m.h1 { a } else { area }) - 3e-15 / area);
        }
    }
    println!("{n} cells, {none} outside; worst relative difference of area, h, h^2, centroid: {:?} (tol 1e-9, 5e-6, 1e-9, 1e-9)", worst.map(|w| format!("{w:.1e}")));
    assert!(worst[1] < 5e-6 && worst[0] < 1e-9 && worst[2] < 1e-9 && worst[3] < 1e-9);
    assert!(none > 10_000);
}

/// The limb is a circle in the gnomonic plane, and the gnomonic plane also
/// holds the mirror image of everything behind: a camera that looks away from
/// the star must not see it.
#[test]
fn no_mirror_star_behind_the_camera() {
    let o = flat(4e6, 0.3);
    let ev = o.event(0.0);
    let s = bb();
    for (p, name) in [(Projection::Pinhole, "pinhole"), (Projection::Equidistant, "equidistant")] {
        for (sign, seen) in [(-1.0, true), (1.0, false)] {
            let look = scale(ev.r_hat, sign);
            let c = Camera::with_hfov(320, 180, 1.0, p, Pointing::Inertial { axis: look, up: ev.orbit_normal });
            let f = render_frame(&scene(&o, &s, None, None), &c, 0.0, &NU8);
            let lit = f.i.chunks_exact(8).filter(|v| v[0] > 0.0).count();
            println!("{name}, camera looks {}: {lit} lit pixels", if seen { "at the star" } else { "away from it, expected 0" });
            assert_eq!(lit > 0, seen);
        }
    }
    // A fisheye that reaches around to the star sees it at its rim only.
    for off in [0.4, -0.8] {
        let axis = unit(comb(ev.r_hat, 1.0, ev.orbit_normal, off));
        let c = Camera::with_hfov(300, 300, 4.2, Projection::Equidistant, Pointing::Inertial { axis, up: unit(cross(ev.r_hat, ev.orbit_normal)) });
        let f = render_frame(&scene(&o, &s, None, None), &c, 0.0, &NU8);
        let lit: Vec<f64> = (0..300 * 300).filter(|k| f.i[k * 8] > 0.0).map(|k| ((k % 300) as f64 - 149.5).hypot((k / 300) as f64 - 149.5) / c.f_px).collect();
        let near = lit.iter().copied().fold(f64::MAX, f64::min);
        println!("fisheye, axis {off} off: {} lit pixels, nearest {near:.2} rad from the axis, expected beyond 1.57", lit.len());
        assert!(!lit.is_empty() && near > 0.5 * PI);
    }
}

/// Far from the optical axis every component of the limb cone's axis matters.
#[test]
fn a_star_near_the_corner_keeps_its_flux_and_place() {
    let o = flat(2e7, 0.0);
    let ev = o.event(0.0);
    let s = bb();
    let side = cross(ev.orbit_normal, ev.r_hat);
    for p in [Projection::Pinhole, Projection::Equidistant] {
        let axis = unit(add(comb(ev.r_hat, -1.0, side, 0.55), scale(ev.orbit_normal, 0.35)));
        let c = Camera::with_hfov(1600, 1000, 1.5, p, Pointing::Inertial { axis, up: unit(comb(ev.orbit_normal, 1.0, axis, -dot(axis, ev.orbit_normal))) });
        let r = render_frame(&scene(&o, &s, None, None), &c, 0.0, &NU8);
        let top = r.i.iter().step_by(8).copied().fold(0.0, f32::max);
        let lit = (0..1600 * 1000).filter(|k| r.i[k * 8] > 0.5 * top);
        let area: f64 = lit.map(|k| c.omega_pix((k % 1600) as f64 + 0.5, (k / 1600) as f64 + 0.5)).sum();
        let theta = r.report.star_flux[0] / top as f64;
        row("solid angle of the disc's pixels over that of the disc", 1.0, area / theta, 3e-3);
        row("flux in the image over the quadrature", 1.0, r.report.star_flux_image[0] / r.report.star_flux[0], 2e-5);
    }
}
