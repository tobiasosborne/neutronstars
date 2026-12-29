//! PRD R2: the camera is special relativity far from the star, and `I_nu/nu^3`
//! is invariant (gr.invariant-inu-over-nu3). The invariance is not assumed
//! anywhere here. It is tested through what it means: photons are neither made
//! nor lost between the surface and the camera, and two cameras that pass each
//! other at one event measure one radiation tensor.
use ns_gr::{camera::*, disc::gauss_legendre, exact, exact::C_CGS, frame::*, orbit::*, reference, star::Star, vec3::*};
use std::f64::consts::{PI, TAU};

mod common;
use common::*;

fn moving(star: &Star, r: f64, pos: V3, v: V3) -> CameraEvent {
    let mut ev = CameraEvent::static_at(star, r, pos);
    ev.velocity = v;
    ev.gamma = 1.0 / (1.0 - dot(v, v)).sqrt();
    ev
}
fn wide(star: &Star, ev: CameraEvent) -> Camera {
    Camera::from_event(star, ev, [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], Projection::Equidistant { f_px: 100.0 }, 2, 2)
}
fn spinning(comp: f64, speed: f64) -> Star {
    let radius = 1.2e6;
    let s = Star::new(0.5 * C_CGS * C_CGS * radius / comp, radius);
    s.with_spin([0.3, -0.5, 0.8], [1.0, 0.2, 0.1], speed * C_CGS / radius / s.one_plus_z())
}

/// Sky pixels of the fast kernel against James 2015 A.9 and A.16 in flat space
/// (gr.camera-aberration, gr.doppler-factor-sr). A ray that misses the star by
/// about the camera distance is bent by less than 2 r_g/r + 2 r_g/r, and the
/// static clock runs slow by r_g/2r: the difference must fall like r_g/r.
#[test]
fn far_from_the_star_the_fast_kernel_is_special_relativity() {
    let star = spinning(2.9, 0.1);
    let mut rng = Rng(5);
    let mut out = Run::default();
    for far in [1e3, 1e6, 1e9, 1e12] {
        let r = far * star.r_g();
        let (mut worst, mut n_used) = ([0f64; 2], 0);
        for _ in 0..200 {
            let pos = rng.direction();
            let beta = rng.range(0.0, 0.95);
            let y = rng.direction();
            let cam = wide(&star, moving(&star, r, pos, scale(y, beta)));
            let sights: Vec<V3> = (0..RUN).map(|_| rng.direction()).collect();
            Frame::new(&star, &cam).trace_sights(&sights, &mut out);
            for (i, n) in sights.iter().enumerate() {
                // camera sight vector on (right, up, forward) = W axes x, y and right x up = -forward
                let w = [n[0], n[1], -n[2]];
                // James: e_y along the velocity, N the direction on the camera's sky
                let ny = dot(w, y);
                let d = 1.0 - beta * ny;
                let perp = add(w, scale(y, -ny));
                let g = (1.0 - beta * beta).sqrt();
                let k = add(scale(perp, g / d), scale(y, (ny - beta) / d));
                if dot(k, pos) < -0.8 || out.hit[i] != 0 {
                    continue; // passes closer than 0.6 r
                }
                n_used += 1;
                let dir = [out.dir[0][i], out.dir[1][i], out.dir[2][i]];
                worst[0] = worst[0].max(angle(dir, k));
                worst[1] = worst[1].max((out.g[i] / (g / d) - 1.0).abs());
            }
        }
        let tol = [6.0 / far + 1e-14, 0.6 / far + 1e-14];
        println!("r = {far:.0e} r_g, {n_used} rays, speed to 0.95 c: aberration differs from James 2015 A.9 by {:.2e} rad (tol {:.1e}), Doppler from A.16 by {:.2e} (tol {:.1e})", worst[0], tol[0], worst[1], tol[1]);
        assert!(n_used > 10_000 && worst[0] < tol[0] && worst[1] < tol[1]);
    }
}

/// `g = nu_cam/nu_em` counts wave crests: it is the rate of the emitter's
/// clock over the camera's clock for signals that connect the two worldlines.
/// So it can be had from arrival times alone: follow one spot of the turning
/// surface from the moving camera and difference `t_cam - delay`.
#[test]
fn g_is_the_ratio_of_clock_rates_from_light_times_alone() {
    let mut rng = Rng(9);
    let mut worst = 0f64;
    for case in 0..24 {
        let star = spinning(rng.range(1.62, 6.0), rng.range(0.0, 0.4));
        let orbit = Orbit::new(&star, rng.range(0.01, 0.6), rng.range(1.4, 6.0) * star.radius(), rng.direction(), rng.direction());
        let tau0 = rng.range(-1.0, 1.0) * 1e-4;
        let camera = |tau: f64| Camera::new(&star, &orbit, tau, Pointing::TrackStar { roll: 0.0 }, Projection::Pinhole { f_px: 1.0 }, 2, 2);
        let cam = camera(tau0);
        // a sight line inside the limb
        let limb = Frame::new(&star, &cam).limb();
        let (a, p) = (limb.radius * 0.9 * rng.u().sqrt(), rng.range(0.0, TAU));
        let e1 = unit(cross(limb.center, [0.3, 1.0, 0.2]), "e1");
        let e2 = cross(limb.center, e1);
        let n0 = combine(a.cos(), limb.center, a.sin() * p.cos(), e1, a.sin() * p.sin(), e2);
        let at = reference::trace_sight(&star, &cam, n0);
        assert!(at.star);
        // emission time of the light that shows the spot `at.dir` at proper time tau
        let emitted = |tau: f64| {
            let cam = camera(tau);
            let mut n = n0;
            let h = 1e-5;
            let (b1, b2) = tangents(at.dir);
            let miss = |n: V3| {
                let q = reference::trace_sight(&star, &cam, n);
                assert!(q.star, "case {case}: the spot set");
                ([dot(q.dir, b1), dot(q.dir, b2)], q.delay)
            };
            for _ in 0..30 {
                let (t1, t2) = tangents(n);
                let step = |x: f64, y: f64| unit(combine(1.0, n, x, t1, y, t2), "sight");
                let f = miss(n).0;
                if f[0].hypot(f[1]) < 3e-16 {
                    break;
                }
                let d = |a: [f64; 2], b: [f64; 2]| [(a[0] - b[0]) / (2.0 * h), (a[1] - b[1]) / (2.0 * h)];
                let c1 = d(miss(step(h, 0.0)).0, miss(step(-h, 0.0)).0);
                let c2 = d(miss(step(0.0, h)).0, miss(step(0.0, -h)).0);
                let det = c1[0] * c2[1] - c2[0] * c1[1];
                n = step(-(f[0] * c2[1] - f[1] * c2[0]) / det, -(c1[0] * f[1] - c1[1] * f[0]) / det);
            }
            cam.event().t - miss(n).1
        };
        // central differences of steps h, 2h, 4h extrapolated: error O(h^6)
        let h = 2e-7;
        let d = [1.0, 2.0, 4.0].map(|k| (emitted(tau0 + k * h) - emitted(tau0 - k * h)) / (2.0 * k * h));
        let e = [(4.0 * d[0] - d[1]) / 3.0, (4.0 * d[1] - d[2]) / 3.0];
        let dt_dtau = (16.0 * e[0] - e[1]) / 15.0;
        // proper time of the spot per Schwarzschild time (gr.static-tetrad and SR)
        let beta = star.omega() * star.radius() / C_CGS * star.one_plus_z() * norm(cross(star.axis(), body_to_w(&star, at.dir)));
        let clock = (1.0 - beta * beta).sqrt() / star.one_plus_z();
        let g = clock * dt_dtau;
        let e = (g / at.g - 1.0).abs();
        worst = worst.max(e);
        assert!(e < 1e-11, "case {case}: g from light times {g}, from the tetrads {}, err {e:e}", at.g);
    }
    println!("g from arrival times against g from tetrads, 24 random orbits, spins to 0.4 c: max rel err {worst:.1e}, tol 1e-11");
}

fn tangents(n: V3) -> (V3, V3) {
    let k = if n[0].abs() < 0.7 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let a = unit(cross(n, k), "tangent");
    (a, cross(n, a))
}
/// Any rotation about the axis will do: only the distance from the axis is used.
fn body_to_w(star: &Star, b: V3) -> V3 {
    let (t1, t2) = tangents(star.axis());
    combine(b[0], t1, b[1], t2, b[2], star.axis())
}

/// Photon number. A patch of the turning surface shines `I_em/(h nu_em)
/// cos(a) dA_em dOmega_em dnu_em` photons per unit of its time into the solid
/// angle that the camera's aperture `dA_cam` subtends; the camera counts
/// `I_cam/(h nu_cam) dA_cam dOmega_cam dnu_cam` from the solid angle that the patch
/// subtends. With `dnu dtau` equal at both ends the counts agree for
/// `I/nu^3` equal if and only if
/// `nu_em^2 dA_em cos(a) dOmega_em = nu_cam^2 dA_cam dOmega_cam`.
/// The left side fans rays out of one emission event, the right side fans them
/// out of one camera event: two different differentials of the map.
#[test]
fn photons_are_conserved_between_the_surface_and_the_camera() {
    let mut rng = Rng(21);
    let mut worst = 0f64;
    for case in 0..60 {
        let star = spinning(rng.range(1.62, 6.0), rng.range(0.0, 0.5));
        let (rg, radius) = (star.r_g(), star.radius());
        let r = radius * (1.0 + 10f64.powf(rng.range(-1.0, 3.0)));
        let pos = rng.direction();
        let ev = moving(&star, r, pos, scale(rng.direction(), rng.range(0.0, 0.8)));
        let cam = wide(&star, ev);
        // static sight line at 0.1..0.9 of the limb
        let kappa = star.b_max() / (r / (1.0 - rg / r).sqrt());
        let sx = kappa * rng.range(0.1, 0.9);
        let (t1, t2) = tangents(pos);
        let phi = rng.range(0.0, TAU);
        let side = combine(phi.cos(), t1, phi.sin(), t2, 0.0, pos);
        let k0 = combine(-(1.0 - sx * sx).sqrt(), pos, sx, side, 0.0, pos);

        // camera side: dOmega_cam/dA_em, a pencil of sight lines from one camera event
        let n0 = cam.sight_of_static(k0).0;
        let (c1, c2) = tangents(n0);
        // emission point in axes W: exact arc in the plane of the sight line
        let spot = |n: V3| {
            let (k, _) = static_of(&cam, n);
            let cx = -dot(k, pos);
            let t = add(k, scale(pos, cx));
            let s = norm(t);
            let alpha = (s / kappa).asin();
            let psi = exact::deflection(rg, radius, alpha, r);
            combine(psi.cos(), pos, psi.sin() / s, t, 0.0, pos)
        };
        let h = 1e-4 * kappa.min(0.3) / 0.3;
        let d = |a: V3| {
            let f = |x: f64| spot(unit(combine(1.0, n0, x, a, 0.0, n0), "sight"));
            let c = |h: f64| scale(add(f(h), scale(f(-h), -1.0)), 0.5 / h);
            scale(add(scale(c(h), 4.0), scale(c(2.0 * h), -1.0)), 1.0 / 3.0)
        };
        let area = norm(cross(d(c1), d(c2))) * radius * radius; // dA_static/dOmega_cam
        let at = reference::trace_sight(&star, &cam, n0);
        let alpha = (sx / kappa).asin();

        // surface side: dOmega_em/dA_cam, all rays from one emission event
        let e0 = spot(n0);
        let t_em = -at.delay; // camera event at t = 0
        let light = scale(k0, -1.0);
        let (p1, p2) = tangents(light); // the aperture, perpendicular to the light
        let ray_to = |x: f64, y: f64| {
            // the aperture point at static proper lengths x p1 + y p2 from the camera
            let s = combine(x, p1, y, p2, 0.0, pos);
            let up = dot(s, pos);
            let r1 = r + up * (1.0 - rg / r).sqrt();
            let q = unit(add(pos, scale(add(s, scale(pos, -up)), 1.0 / r)), "aperture point");
            let psi = angle(q, e0);
            let alpha = exact::emission_angle(rg, radius, psi, r1);
            let mut ev = CameraEvent::static_at(&star, r1, q);
            ev.t = t_em + exact::light_time(rg, radius, alpha, r1);
            let b = alpha.sin() * star.b_max();
            let sx = b * (1.0 - rg / r1).sqrt() / r1;
            let toward = unit(add(e0, scale(q, -dot(q, e0))), "toward");
            let cam = wide(&star, ev);
            let n = cam.sight_of_static(combine(-(1.0 - sx * sx).sqrt(), q, sx, toward, 0.0, q)).0;
            let hit = reference::trace_sight(&star, &cam, n);
            assert!(hit.star && angle(hit.dir, at.dir) < 1e-11, "case {case}: another spot, {:e} rad off", angle(hit.dir, at.dir));
            hit.k_body
        };
        let hl = 3e-4 * r;
        let dl = |a: f64, b: f64| {
            let c = |h: f64| scale(add(ray_to(a * h, b * h), scale(ray_to(-a * h, -b * h), -1.0)), 0.5 / h);
            scale(add(scale(c(hl), 4.0), scale(c(2.0 * hl), -1.0)), 1.0 / 3.0)
        };
        let beam = norm(cross(dl(1.0, 0.0), dl(0.0, 1.0))); // dOmega_em/dA_cam

        // the cross-section of a bundle is the same for every observer, so
        // cos(a) dA in the static frame serves for the co-rotating one
        let left = alpha.cos() * area * beam;
        let right = at.g * at.g;
        let e = (left / right - 1.0).abs();
        worst = worst.max(e);
        assert!(e < 2e-9, "case {case}: etendue ratio {left} against g^2 {right}, err {e:e}");
    }
    println!("nu^2 dA dOmega at the surface and at the camera, 60 random cases (spin to 0.5 c, camera to 0.8 c): max rel err {worst:.1e}, tol 2e-9");
}

/// Static-frame direction of a camera sight line and the static energy.
fn static_of(cam: &Camera, n: V3) -> (V3, f64) {
    let ev = cam.event();
    // camera axes of `wide`: right = x, up = y, forward = -z (static labels)
    let w = [n[0], n[1], -n[2]];
    let u = scale(ev.velocity, ev.gamma);
    let e = ev.gamma - dot(u, w);
    let k = add(w, scale(u, dot(u, w) / (1.0 + ev.gamma) - 1.0));
    (unit(scale(k, 1.0 / e), "static sight"), e)
}

/// Two cameras at one event see the star with different aberration, Doppler
/// shifts and solid angles, but `T^ab = int I n^a n^b dOmega` is a tensor and
/// `N^a = int (I/nu) n^a dOmega` a vector. This holds for `I_cam = g^4 I_em`
/// (bolometric), and `g^3` for photon numbers, and for no other power.
#[test]
fn radiation_of_a_spotted_star_is_a_tensor_at_the_camera() {
    let mut rng = Rng(33);
    let rule = gauss_legendre(48);
    let n_az = 96;
    let mut worst = [0f64; 2];
    let mut wrong = f64::INFINITY;
    let mut out = Run::default();
    for case in 0..12 {
        let star = spinning(rng.range(1.62, 6.0), rng.range(0.0, 0.3));
        let r = star.radius() * rng.range(1.3, 8.0);
        let pos = rng.direction();
        let v = scale(rng.direction(), rng.range(0.2, 0.7));
        let mut sums = vec![];
        for v in [[0.0; 3], v] {
            let cam = wide(&star, moving(&star, r, pos, v));
            let f = Frame::new(&star, &cam);
            let limb = f.limb();
            let (e1, e2) = tangents(limb.center);
            // nodes of the disc on this camera's own sky: angle a = radius sin(t),
            // which removes the square root at the limb
            let (mut n, mut w) = (vec![], vec![]);
            for &(x, gw) in &rule {
                let t = 0.5 * PI * x;
                let a = limb.radius * t.sin();
                for j in 0..n_az {
                    let p = TAU * j as f64 / n_az as f64;
                    n.push(combine(a.cos(), limb.center, a.sin() * p.cos(), e1, a.sin() * p.sin(), e2));
                    w.push(gw * 0.5 * PI * limb.radius * t.cos() * a.sin() * TAU / n_az as f64);
                }
            }
            let mut t4 = [[[0f64; 4]; 4]; 2]; // with g^4, and with g^3 as the control
            let mut n4 = [0f64; 4];
            for (n, w) in n.chunks(RUN).zip(w.chunks(RUN)) {
                f.trace_sights(n, &mut out);
                for i in 0..n.len() {
                    assert!(out.hit[i] != 0);
                    let d = [out.dir[0][i], out.dir[1][i], out.dir[2][i]];
                    // any smooth pattern on the body, beamed about the normal
                    let i_em = (0.8 * d[0] - 0.5 * d[1] + 0.3 * d[2]).exp() * (1.0 + 0.7 * out.cos_em[i] + out.k_body[0][i] * 0.2);
                    let g = out.g[i];
                    // light moves along minus the sight line; components on x, y, z labels
                    let q = [1.0, -n[i][0], -n[i][1], n[i][2]];
                    for a in 0..4 {
                        n4[a] += w[i] * i_em * g.powi(3) * q[a];
                        for b in 0..4 {
                            t4[0][a][b] += w[i] * i_em * g.powi(4) * q[a] * q[b];
                            t4[1][a][b] += w[i] * i_em * g.powi(3) * q[a] * q[b];
                        }
                    }
                }
            }
            sums.push((t4, n4));
        }
        // boost of the static components to the camera, James 2015 A.7 written as a matrix
        let g = 1.0 / (1.0 - dot(v, v)).sqrt();
        let mut l = [[0f64; 4]; 4];
        l[0][0] = g;
        for i in 0..3 {
            l[0][i + 1] = -g * v[i];
            l[i + 1][0] = -g * v[i];
            for j in 0..3 {
                l[i + 1][j + 1] = f64::from(u8::from(i == j)) + (g - 1.0) * v[i] * v[j] / dot(v, v);
            }
        }
        let (stat, cam) = (&sums[0], &sums[1]);
        for power in 0..2 {
            let mut e = 0f64;
            for a in 0..4 {
                for b in 0..4 {
                    let want: f64 = (0..16).map(|k| l[a][k / 4] * l[b][k % 4] * stat.0[power][k / 4][k % 4]).sum();
                    e = e.max((cam.0[power][a][b] - want).abs() / cam.0[power][0][0]);
                }
            }
            if power == 0 {
                worst[0] = worst[0].max(e);
                assert!(e < 1e-13, "case {case}: T^ab is not a tensor, {e:e}");
            } else {
                wrong = wrong.min(e);
            }
        }
        let e = (0..4)
            .map(|a| ((0..4).map(|b| l[a][b] * stat.1[b]).sum::<f64>() - cam.1[a]).abs() / cam.1[0])
            .fold(0.0, f64::max);
        worst[1] = worst[1].max(e);
        assert!(e < 1e-13, "case {case}: N^a is not a vector, {e:e}");
    }
    println!("static camera boosted against moving camera, 12 random stars: T^ab {:.1e}, N^a {:.1e} relative, tol 1e-13; with g^3 in T^ab the smallest violation is {wrong:.1e}", worst[0], worst[1]);
    assert!(wrong > 1e-3, "the test cannot tell g^3 from g^4");
}
