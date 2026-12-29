//! The camera worldline in centimetres and seconds. The oracle fixture works in
//! units of `r_g`, where a factor `r_g` in the wrong place cannot be seen.
use ns_gr::{exact::C_CGS, orbit::*, star::Star, vec3::*};

mod common;
use common::*;

struct Case {
    star: Star,
    o: Orbit,
    v: f64,
    rp: f64,
}
fn cases() -> Vec<Case> {
    let mut rng = Rng(21);
    let star = Star::new(GM_SUN * 1.4, 1.2e6);
    [(0.05, 1e7), (1e-3, 1e7), (0.9, 1.3e6), (3e-4, 5e7), (0.5, 1.25e6), (0.01, 1e10), (0.3, 3e6)]
        .into_iter()
        .map(|(v, rp)| Case { star, o: Orbit::new(&star, v, rp, rng.direction(), rng.direction()), v, rp })
        .collect()
}
fn sub(a: V3, b: V3) -> V3 {
    add(a, scale(b, -1.0))
}

/// At periastron all motion is across the radius: `E = gamma sqrt(1 - r_g/r)`
/// (gr.timelike-constants-schwarzschild) gives `L = c r_p sqrt(E^2/(1 - r_g/r_p) - 1)`.
#[test]
fn constants_of_motion_in_cgs() {
    let mut worst = [0f64; 5];
    for Case { star, o, v, rp } in cases() {
        let e = 1.0 / (1.0 - v * v).sqrt();
        let u = star.r_g() / rp;
        // E^2/(1 - u) - 1 without cancellation
        let l = C_CGS * rp * ((e * e * v * v + u) / (1.0 - u)).sqrt();
        worst[0] = worst[0].max((o.energy() / e - 1.0).abs());
        worst[1] = worst[1].max((o.angular_momentum() / l - 1.0).abs());
        for k in [0.0, 1e-6, 0.1, 3.0, 1e4] {
            for out in [true, false] {
                let ev = o.at_radius(rp * (1.0 + k), out);
                let f = 1.0 - star.r_g() / ev.r;
                let across = cross(ev.normal, ev.position);
                // static three-velocity from the four-velocity in cm/s and rad/s
                let (vr, vp) = (ev.u[1] / f.sqrt() / C_CGS / ev.gamma, ev.r * ev.u[3] / C_CGS / ev.gamma);
                worst[2] = worst[2].max((dot(ev.velocity, ev.position) - vr).abs()).max((dot(ev.velocity, across) - vp).abs());
                worst[3] = worst[3].max((ev.u[3] * ev.r * ev.r / l - 1.0).abs());
                worst[4] = worst[4].max((ev.u[0] * f / e - 1.0).abs());
                assert!((ev.u[1] > 0.0) == (out && k > 0.0) && ev.u[2] == 0.0, "u^r = {} at {k} {out}", ev.u[1]);
            }
        }
    }
    println!("E {:.1e}, L {:.1e}, velocity {:.1e}, r^2 u^phi/L {:.1e}, f u^t/E {:.1e} (tolerance 4e-15)", worst[0], worst[1], worst[2], worst[3], worst[4]);
    assert!(worst.iter().all(|w| *w < 4e-15), "{worst:?}");
}

/// Position, azimuth and coordinate time along the worldline have the
/// derivatives with respect to proper time that the four-velocity states.
#[test]
fn four_velocity_is_the_derivative_of_the_worldline() {
    let mut worst = [0f64; 4];
    for Case { o, rp, .. } in cases() {
        // time in which the camera passes the star
        let pass = rp * rp / o.angular_momentum();
        for t in [-30.0, -1.0, -0.1, 0.05, 0.7, 4.0, 300.0] {
            let (tau, h) = (t * pass, 2e-3 * pass * f64::max(1.0, f64::abs(t)));
            let at = |k: f64| o.at_proper_time(tau + k * h);
            let e = at(0.0);
            assert!(e.tau == tau && (o.proper_time_at_radius(e.r) / tau.abs() - 1.0).abs() < 1e-12, "tau {tau}"); // r_p/(r - r_p) = 1e3 at worst
            let x = [-2.0, -1.0, 1.0, 2.0].map(at);
            // five-point rule, error O(h^4)
            let d = |f: &dyn Fn(&CameraEvent) -> f64| (f(&x[0]) - 8.0 * f(&x[1]) + 8.0 * f(&x[2]) - f(&x[3])) / (12.0 * h);
            let size = C_CGS * (e.gamma * e.gamma - 1.0).sqrt();
            worst[0] = worst[0].max((d(&|e| e.r) - e.u[1]).abs() / size);
            worst[1] = worst[1].max((d(&|e| e.phi) - e.u[3]).abs() * e.r / size);
            worst[2] = worst[2].max((d(&|e| e.t) / e.u[0] - 1.0).abs());
            // dx/dtau = u^r r_hat + r u^phi phi_hat
            let dx = [0, 1, 2].map(|k| d(&|e| e.r * e.position[k]));
            let want = add(scale(e.position, e.u[1]), scale(cross(e.normal, e.position), e.r * e.u[3]));
            worst[3] = worst[3].max(norm(sub(dx, want)) / size);
        }
    }
    println!("d/dtau against u: r {:.1e}, phi {:.1e}, t {:.1e}, position {:.1e} (tolerance 1e-9)", worst[0], worst[1], worst[2], worst[3]);
    assert!(worst.iter().all(|w| *w < 1e-9), "{worst:?}");
}

/// Far out the velocity points along the asymptote, up to `O(b/r)`; Richardson in 1/r.
#[test]
fn asymptotic_directions_are_the_limits() {
    let mut worst = 0f64;
    for Case { o, rp, .. } in cases() {
        let (inn, out) = o.asymptotic_directions();
        for (dir, outbound) in [(out, true), (inn, false)] {
            let at = |k: f64| {
                let e = o.at_radius(rp * k, outbound);
                scale(e.position, if outbound { 1.0 } else { -1.0 })
            };
            // position = limit + a/r + b/r^2 + ...
            let (a, b, c) = (at(1e6), at(2e6), at(4e6));
            let two = |a: V3, b: V3| sub(scale(b, 2.0), a);
            let (ab, bc) = (two(a, b), two(b, c));
            let lim = scale(sub(scale(bc, 4.0), ab), 1.0 / 3.0);
            worst = worst.max(norm(sub(lim, dir)));
        }
    }
    println!("asymptotic directions against the position at 4e6 periastron distances, extrapolated: {worst:.1e} (tolerance 1e-7)");
    assert!(worst < 1e-7);
}

/// Any proper time is reached, from 1e-20 s to 1e9 s.
#[test]
fn proper_times_over_thirty_decades() {
    let mut worst = 0f64;
    for Case { o, .. } in cases() {
        for k in -20..=9 {
            let tau = 10f64.powi(k);
            let e = o.at_proper_time(tau);
            // near periastron tau(r) has a square root, r alone cannot give it back
            if e.r > o.r_peri() * 1.001 {
                worst = worst.max((o.proper_time_at_radius(e.r) / tau - 1.0).abs());
            } else {
                // r - r_p = r''/2 tau^2: compare with the time read off the azimuth
                worst = worst.max((e.phi / e.u[3] / tau - 1.0).abs() - 0.01);
            }
        }
    }
    println!("tau -> r -> tau for 1e-20 s to 1e9 s: {worst:.1e} (tolerance 1e-12)");
    assert!(worst < 1e-12);
}

#[test]
fn static_cameras() {
    let star = Star::new(GM_SUN * 1.4, 1.2e6);
    let mut rng = Rng(4);
    for i in 0..60 {
        let (r, p) = (1.2e6 * (1.0 + rng.range(1e-3, 3.0)), if i == 0 { [0.0, 0.0, 2.0] } else { rng.direction() });
        let e = CameraEvent::static_at(&star, r, p);
        let want = (r / (r - star.r_g())).sqrt();
        assert!((e.u[0] / want - 1.0).abs() < 4e-16, "u^t = {} expected {want} at r = {r}", e.u[0]);
        assert_eq!((e.gamma, e.velocity, e.u[1], e.u[3]), (1.0, [0.0; 3], 0.0, 0.0));
        assert!((norm(e.normal) - 1.0).abs() < 4e-16 && dot(e.normal, e.position).abs() < 4e-16);
    }
}
