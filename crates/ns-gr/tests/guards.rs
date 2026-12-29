//! Rule 5: whatever is outside the domain is refused, with the offending
//! value in the message, and the last admissible value is still accepted.
use ns_gr::{camera::*, disc::*, exact::*, frame::*, orbit::*, star::Star, vec3::V3};
use std::f64::consts::{FRAC_PI_2, PI};
use std::panic::{catch_unwind, AssertUnwindSafe};

/// Runs every case, then reports: `None` = must be accepted, `Some(text)` =
/// must be refused with a message that contains `text`.
struct Cases(Vec<String>, usize);
impl Cases {
    fn new() -> Cases {
        std::panic::set_hook(Box::new(|_| {}));
        Cases(vec![], 0)
    }
    fn check<R>(&mut self, what: &str, want: Option<&str>, f: impl FnOnce() -> R) {
        self.1 += 1;
        let got = catch_unwind(AssertUnwindSafe(|| {
            f();
        }))
        .err()
        .map(|e| e.downcast_ref::<String>().cloned().or(e.downcast_ref::<&str>().map(|s| s.to_string())).unwrap_or_default());
        let ok = match (&got, want) {
            (None, None) => true,
            (Some(g), Some(w)) => g.contains(w),
            _ => false,
        };
        if !ok {
            self.0.push(format!("{what}: expected {want:?}, got {got:?}"));
        }
    }
    fn no<R>(&mut self, what: &str, text: &str, f: impl FnOnce() -> R) {
        self.check(what, Some(text), f)
    }
    fn yes<R>(&mut self, what: &str, f: impl FnOnce() -> R) {
        self.check(what, None, f)
    }
    fn done(self) {
        let _ = std::panic::take_hook();
        println!("{} calls at the edge of the domain, {} answered wrongly", self.1, self.0.len());
        assert!(self.0.is_empty(), "{}", self.0.join("\n"));
    }
}

const X: V3 = [1.0, 0.0, 0.0];
const Z: V3 = [0.0, 0.0, 1.0];
fn star() -> Star {
    Star::new(1.4 * 1.3271244e26, 1.2e6)
}
fn view(r: f64, projection: Projection, w: u32, h: u32) -> Camera {
    Camera::from_event(&star(), CameraEvent::static_at(&star(), r, X), [0.0, 1.0, 0.0], Z, projection, w, h)
}
const PIN: Projection = Projection::Pinhole { f_px: 500.0 };

#[test]
fn guards_of_rays() {
    let mut c = Cases::new();
    let nan = f64::NAN;
    let inf = f64::INFINITY;
    let up = |x: f64| x * (1.0 + 1e-12);
    c.no("r_g = 0", "r_g = 0", || deflection(0.0, 2.0, 0.5, 3.0));
    c.no("inside the photon sphere", "r_in = 1.5", || deflection(1.0, 1.5, 0.5, 3.0));
    c.yes("just above it", || deflection(1.0, up(1.5), 0.5, 3.0));
    c.no("inverted radii", "r_out = 2", || deflection(1.0, 2.0, 0.5, 2.0));
    c.no("r_in infinite", "r_in = inf", || deflection(1.0, inf, 0.5, inf));
    c.no("NaN radius", "NaN", || deflection(1.0, nan, 0.5, 3.0));
    for (what, f) in [
        ("deflection", (|a| { deflection(1.0, 2.0, a, 9.0); }) as fn(f64)),
        ("jacobian", |a| { deflection_jacobian(1.0, 2.0, a, 9.0); }),
        ("light time", |a| { light_time(1.0, 2.0, a, 9.0); }),
    ] {
        c.no(what, "-0.1", || f(-0.1));
        c.no(what, "1.6", || f(1.6));
        c.no(what, "NaN", || f(nan));
        c.yes(what, || f(FRAC_PI_2));
        c.yes(what, || f(0.5));
    }
    c.no("light time from infinity", "infinite", || light_time(1.0, 2.0, 0.5, inf));
    let top = deflection(1.0, 2.0, FRAC_PI_2, 9.0);
    c.no("negative sweep", "-1", || emission_angle(1.0, 2.0, -1.0, 9.0));
    c.no("hidden point", "exceeds the grazing value", || emission_angle(1.0, 2.0, top * (1.0 + 1e-14), 9.0));
    c.yes("grazing point", || emission_angle(1.0, 2.0, top, 9.0));
    c.no("sky ray, r_g = 0", "camera radius 5", || sweep_to_infinity(0.0, 5.0, 2.0));
    c.no("sky ray at 1.5 r_g", "camera radius 1.5", || sweep_to_infinity(1.0, 1.5, 2.0));
    c.no("sky ray from infinity", "inf", || sweep_to_infinity(1.0, inf, 2.0));
    c.no("sky angle", "-0.1", || sweep_to_infinity(1.0, 5.0, -0.1));
    c.no("sky angle", "3.2", || sweep_to_infinity(1.0, 5.0, 3.2));
    c.no("captured ray", "no turning point", || sweep_to_infinity(1.0, 5.0, 0.2));
    c.yes("sky angle pi", || sweep_to_infinity(1.0, 5.0, PI));
    c.done();
}

#[test]
fn guards_of_star_and_orbit() {
    let mut c = Cases::new();
    let (s, inf, nan) = (star(), f64::INFINITY, f64::NAN);
    let gm = 1.4 * 1.3271244e26;
    c.no("gm", "gm = 0", || Star::new(0.0, 1.2e6));
    c.no("gm", "gm = inf", || Star::new(inf, 1.2e6));
    c.no("radius", "radius = inf", || Star::new(gm, inf));
    c.no("compact", "photon sphere", || Star::new(gm, 1.5 * s.r_g()));
    c.yes("compact", || Star::new(gm, 1.500001 * s.r_g()));
    let fast = C_CGS / s.b_max();
    c.no("spin", "at the equator", || s.with_spin(Z, X, fast * 1.0000001));
    c.no("spin", "at the equator", || s.with_spin(Z, X, -fast * 1.0000001));
    c.no("spin", "NaN", || s.with_spin(Z, X, nan));
    c.yes("spin", || s.with_spin(Z, X, fast * 0.999));
    c.no("axis", "spin axis", || s.with_spin([0.0; 3], X, 1.0));
    c.no("meridian", "parallel", || s.with_spin(Z, Z, 1.0));

    let r = s.radius();
    c.no("speed", "speed at infinity 0", || Orbit::new(&s, 0.0, 3.0 * r, X, Z));
    c.no("speed", "speed at infinity 1", || Orbit::new(&s, 1.0, 3.0 * r, X, Z));
    c.no("periastron", "not outside the star", || Orbit::new(&s, 0.1, r, X, Z));
    c.no("periastron", "inf", || Orbit::new(&s, 0.1, inf, X, Z));
    // a slow orbit has no periastron inside 2 r_g (marginally bound radius)
    let close = Star::new(gm, 1.61 * s.r_g());
    c.no("captured", "captured", || Orbit::new(&close, 1e-3, 1.99 * s.r_g(), X, Z));
    c.yes("not captured", || Orbit::new(&close, 1e-3, 2.01 * s.r_g(), X, Z));
    let o = Orbit::new(&s, 0.1, 3.0 * r, X, Z);
    c.no("radius", "inside the periastron", || o.at_radius(2.9 * r, true));
    c.no("radius", "inf", || o.at_radius(inf, true));
    c.yes("periastron itself", || o.at_radius(3.0 * r, true));
    c.no("proper time", "NaN", || o.at_proper_time(nan));
    c.no("proper time", "inf", || o.at_proper_time(inf));
    c.no("too far", "more than 1e15 periastron", || o.at_radius(3.01e15 * r, true));
    c.yes("too far", || o.at_radius(2.99e15 * r, true));
    c.no("too far", "more than 1e15 periastron", || o.at_proper_time(1e20));
    // the first guess is 300 times farther than the camera, and beyond the limit
    let slow = Orbit::new(&s, 3e-4, 5e7, X, Z);
    c.yes("slow and far", || slow.at_proper_time(1e15));
    c.no("static camera", "not outside", || CameraEvent::static_at(&s, r, X));
    c.no("static camera", "inf", || CameraEvent::static_at(&s, inf, X));
    c.no("static camera", "camera position", || CameraEvent::static_at(&s, 2.0 * r, [0.0; 3]));
    c.done();
}

#[test]
fn guards_of_camera_and_frame() {
    let mut c = Cases::new();
    let (s, nan) = (star(), f64::NAN);
    let r = 50.0 * s.radius();
    c.no("empty", "0x5", || view(r, PIN, 0, 5));
    c.no("empty", "5x0", || view(r, PIN, 5, 0));
    c.no("focal length", "0 px", || view(r, Projection::Pinhole { f_px: 0.0 }, 5, 5));
    c.no("focal length", "inf px", || view(r, Projection::Pinhole { f_px: f64::INFINITY }, 5, 5));
    // the corner of 600 x 800 is 500 px from the middle
    c.no("fisheye", "exceeds pi", || view(r, Projection::Equidistant { f_px: 500.0 / PI * 0.9999 }, 600, 800));
    c.no("fisheye", "exceeds pi", || view(r, Projection::Equidistant { f_px: f64::INFINITY }, 600, 800));
    c.yes("fisheye", || view(r, Projection::Equidistant { f_px: 500.0 / PI * 1.0001 }, 600, 800));
    let eye = view(r, Projection::Equidistant { f_px: 200.0 }, 600, 800);
    c.no("beyond the fisheye", "exceeds pi", || eye.sight(1000.0, 400.0));

    // a camera built above one star and used with a larger one
    let ev = CameraEvent::static_at(&s, 1.1 * s.radius(), X);
    let big = Star::new(1.4 * 1.3271244e26, 1.2 * s.radius());
    c.no("camera inside", "inside the star", || Camera::from_event(&big, ev, [0.0, 1.0, 0.0], Z, PIN, 5, 5));

    let f = Frame::new(&s, &view(r, PIN, 300, 200));
    let mut out = Box::new(Run::new());
    let mut out32 = Box::new(Run32::new());
    c.no("row", "row 200", || f.trace_run(0, 200, 10, &mut out));
    c.no("column", "column 295", || f.trace_run(295, 0, 10, &mut out));
    c.no("length", "129 pixels", || f.trace_run(0, 0, 129, &mut out));
    c.no("row", "row 200", || f.trace_run32(0, 200, 10, &mut out32));
    c.yes("last run", || f.trace_run(172, 199, 128, &mut out));
    let xs = [1.0; 129];
    c.no("points", "129 x", || f.trace_points(&xs, &xs, &mut out));
    c.no("points", "2 x and 3 y", || f.trace_points(&xs[..2], &xs[..3], &mut out));
    c.no("points", "NaN", || f.trace_points(&[nan], &[1.0], &mut out));
    c.no("points", "NaN", || f.trace_points(&[1.0], &[nan], &mut out));
    c.yes("points off the image", || f.trace_points(&[-50.0], &[400.0], &mut out));
    let fe = Frame::new(&s, &eye);
    c.no("beyond the fisheye", "beyond a field angle", || fe.trace_points(&[1000.0], &[400.0], &mut out));
    c.no("sights", "129 sight", || f.trace_sights(&[Z; 129], &mut out));
    c.no("sights", "not a unit vector", || f.trace_sights(&[Z, [0.0, 0.1, 1.0]], &mut out));
    c.yes("no sights", || f.trace_sights(&[], &mut out));

    c.no("disc", "0 x 4", || f.disc(0, 4));
    c.no("disc", "4 x 0", || f.disc(4, 0));
    c.no("disc", "0 x 4", || disc_at_infinity(&s, Z, 0.0, 0, 4));
    c.no("disc", "4 x 0", || disc_at_infinity(&s, Z, 0.0, 4, 0));
    c.no("quadrature", "empty", || gauss_legendre(0));
    c.no("jacobian off the star", "not on the star", || f.surface_jacobian(1.0, 1.0));
    c.no("jacobian behind", "not on the star", || fe.surface_jacobian(300.0, 0.0));
    c.yes("jacobian", || f.surface_jacobian(150.0, 100.0));
    c.no("coverage of a dot", "below 8 pixels", || Frame::new(&s, &view(1e4 * r, PIN, 300, 200)).coverage(1, 1));
    c.no("image order", "order 11", || f.images(X, 11));
    c.yes("image order", || f.images(X, 10));
    c.no("source", "source direction", || f.images([0.0; 3], 0));
    c.no("compactness", "need R >= 1.6 r_g", || {
        let t = Star::new(1.4 * 1.3271244e26, 1.59 * s.r_g());
        Frame::new(&t, &Camera::from_event(&t, CameraEvent::static_at(&t, r, X), [0.0, 1.0, 0.0], Z, PIN, 5, 5))
    });
    // light needs up to ~10 r_g/c more from the limb: a spin near 1e4 rad/s is too fast
    c.no("spin during the light time", "turns by", || Frame::new(&s.with_spin(Z, X, 2e4), &view(r, PIN, 5, 5)));
    c.done();
}
