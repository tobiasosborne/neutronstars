//! The closed forms hold their precision in double-double (u = 2^-104 = 5e-32),
//! far beyond what the f64 oracle comparison can see: a ray cut in two gives the
//! same azimuth and light time as the whole ray, although the pieces use other
//! arc coordinates, other numbers of halvings and other series arguments.
mod common;
use common::Rng;
use ns_gr::exact::{Ends, late_rg, light_time_rg, psi, sweep};
use ns_gr::real::{Dd, Real};

fn log(r: &mut Rng, a: f64, b: f64) -> f64 {
    r.range(a.ln(), b.ln()).exp()
}
/// `1/v = r1 < r2 < r3` without rounding in the differences.
fn ends(v1: Dd, v2: Dd) -> Ends<Dd> {
    Ends { vr: v1, vc: v2, dv: v1 - v2 }
}

#[test]
fn arcs_compose_in_double_double() {
    let mut rng = Rng(77);
    let mut worst = [const { (0f64, String::new()) }; 4];
    const N: usize = 4000;
    for i in 0..N {
        let r1 = 1.5 + log(&mut rng, 1e-2, if i % 4 == 0 { 1e6 } else { 10.0 });
        let r2 = r1 * (1.0 + log(&mut rng, 1e-3, 1e4));
        let r3 = r2 * (1.0 + log(&mut rng, 1e-3, 1e4));
        let (v1, v2, v3) = (Dd::of(1.0) / Dd::new(r1), Dd::of(1.0) / Dd::new(r2), Dd::of(1.0) / Dd::new(r3));
        let v3 = if i % 5 == 0 { Dd::of(0.0) } else { v3 };
        // emission angles down to 1e-12 and up to 1e-9 below the horizon
        let a = match i % 3 {
            0 => log(&mut rng, 1e-12, 1.0),
            1 => std::f64::consts::FRAC_PI_2 - log(&mut rng, 1e-9, 1.0),
            _ => rng.range(0.0, std::f64::consts::FRAC_PI_2),
        };
        let (s1, c1) = Dd::new(a).sin_cos();
        // local angle at r2: sin = beta sqrt(q), cos from positive terms only
        let s2 = s1 * Ends::rtq(v2) / Ends::rtq(v1);
        let c2 = ends(v1, v2).cos_out(s1, c1);
        let mut note = |k: usize, whole: Dd, parts: Dd, size: Dd| {
            let e = ((whole - parts) / size).hi.abs();
            if e > worst[k].0 {
                worst[k] = (e, format!("r = {r1:.6} {r2:.6} {r3:.3e}, alpha = {a:.3e}: {:.20e}", whole.hi));
            }
        };
        let p = psi(&ends(v1, v3), s1, c1);
        note(0, p, psi(&ends(v1, v2), s1, c1) + psi(&ends(v2, v3), s2, c2), p);
        // to infinity by the other formula, as seen by a camera at r2 looking inwards:
        // the ray leaves r2 at angle pi - xi from the inward radial
        note(1, sweep(v1, s1, -c1), psi(&ends(v1, v2), s1, c1) + sweep(v2, s2, -c2), p);
        if v3.hi > 0.0 {
            let t = light_time_rg(&ends(v1, v3), s1, c1);
            // on a short arc the time is the small sum of terms of the size of the radius
            let size = t.hi.min(t.hi * (1.0 - r2 / r3).min(1.0 - r1 / r2));
            note(2, t, light_time_rg(&ends(v1, v2), s1, c1) + light_time_rg(&ends(v2, v3), s2, c2), Dd::new(t.hi * t.hi / size));
            assert!(late_rg(&ends(v1, v3), s1, c1).hi >= 0.0);
        }
        // the same ray family through its turning point r1: near side + far side = 2 halves
        let one = Dd::of(1.0);
        let (sx, cx) = (Ends::rtq(v2) / Ends::rtq(v1), ends(v1, v2).cos_out(one, Dd::of(0.0)));
        let half = sweep(v1, one, Dd::of(0.0));
        // rounding of sx moves the impact parameter: tan(xi), and 1.5/(r_t - 1.5)^2 near the critical ray
        let react = (sx / cx).hi + 1.5 / (r1 - 1.5).powi(2);
        note(3, half + half, sweep(v2, sx, -cx) + sweep(v2, sx, cx), Dd::new(half.hi + react));
    }
    for (what, (e, at)) in ["azimuth", "azimuth to infinity", "light time", "through the turning point"].iter().zip(&worst) {
        println!("{what}: worst of {N} rays, relative {e:.1e} at {at}; expected 0, tol 1e-28");
    }
    assert!(worst.iter().all(|w| w.0 < 1e-28));
}
