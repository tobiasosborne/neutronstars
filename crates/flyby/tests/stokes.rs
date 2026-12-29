//! Sense of V, `pipeline.stokes-iau`: V > 0 has the electric vector turning
//! counter-clockwise for the viewer. Neither test takes the sign from a
//! comment: one follows the field in time, the other asks the electrons.
mod common;
use common::*;
use flyby::*;
use ns_render::math::*;
use ns_render::*;
use ns_surf::condensed::*;
use ns_surf::cplx::{C, c};
use ns_surf::surfaces::Condensed;

/// A wave E_s = a, E_p = b e^(i delta) in ns-surf's basis, times e^(-i omega t).
struct Wave {
    a: f64,
    b: f64,
    delta: f64,
}
impl Wave {
    /// ns-surf's Stokes parameters of a surface that emits this wave. Its
    /// coherency is (1 - r r^+)/2; r = 1 + (sqrt(1 - 2 m) - 1) v v^+/m makes
    /// that v v^+ for any field v with |v|^2 = m < 1/2.
    fn stokes(&self) -> [f64; 4] {
        let v: [C; 2] = [c(self.a, 0.0), c(self.b * self.delta.cos(), self.b * self.delta.sin())];
        let m = self.a * self.a + self.b * self.b;
        let k = ((1.0 - 2.0 * m).sqrt() - 1.0) / m;
        let e = |i: usize, j: usize| (v[i] * v[j].conj()).scale(k) + c((i == j) as u8 as f64, 0.0);
        let s = emissivity_stokes(&[[e(0, 0), e(0, 1)], [e(1, 0), e(1, 1)]]);
        [s.i, s.q, s.u, s.v]
    }
}
impl SurfaceRadiance for Wave {
    fn source(&self) -> Provenance {
        Provenance::new("MOCK one wave", &[])
    }
    fn radiance(&self, _n: V3, _k: V3, _p: f64, _nu: &[f64], out: &mut [[f64; 4]]) {
        out.fill(self.stokes());
    }
}

/// Follow the wave to the screen: E(t) = Re[(a s + b e^(i delta) p) e^(-i omega t)]
/// with B = k x E, boosted to the camera, on (up, left) as the viewer sees them.
/// Time averages over a turn: I = <x^2 + y^2>, Q = <x^2 - y^2>, U = <2 x y>,
/// V = <x y' - y x'>/omega, positive when the vector turns from up to left.
fn on_screen(s: &Session, ev: &CameraEvent, w: &Wave, x: f64, y: f64) -> [f64; 4] {
    let v = camera::View::new(&s.camera, ev);
    let nc = s.camera.ray(x, y);
    let (_, m) = v.to_static(nc);
    let k = scale(m, -1.0);
    // The surface point lies on the camera's side of the ray's plane, so n x k
    // there has the direction of r_hat x k here.
    let e_s = unit(cross(ev.r_hat, k));
    let e_p = cross(e_s, k);
    let (b2, up) = (dot(ev.beta, ev.beta), v.triad[1]);
    let gamma = 1.0 / (1.0 - b2).sqrt();
    let n = add(comb(v.triad[0], nc[0], v.triad[1], nc[1]), scale(v.triad[2], nc[2]));
    let up = unit(comb(up, 1.0, n, -dot(up, n)));
    // Left on the image, normal to the line of sight and to up.
    let right = v.triad[0];
    let left = unit(comb(comb(right, -1.0, n, dot(right, n)), 1.0, up, dot(right, up)));
    const N: usize = 64;
    let mut o = [0.0; 4];
    for i in 0..N {
        let t = 2.0 * std::f64::consts::PI * i as f64 / N as f64;
        let boost = |e: V3| {
            let bf = cross(k, e);
            add(comb(e, gamma, cross(ev.beta, bf), gamma), scale(ev.beta, -gamma * gamma / (gamma + 1.0) * dot(ev.beta, e)))
        };
        let e = boost(comb(e_s, w.a * t.cos(), e_p, w.b * (t - w.delta).cos()));
        let d = boost(comb(e_s, -w.a * t.sin(), e_p, -w.b * (t - w.delta).sin()));
        let ((ex, ey), (dx, dy)) = ((dot(e, up), dot(e, left)), (dot(d, up), dot(d, left)));
        let k = 1.0 / N as f64;
        o = [o[0] + k * (ex * ex + ey * ey), o[1] + k * (ex * ex - ey * ey), o[2] + k * 2.0 * ex * ey, o[3] + k * (ex * dy - ey * dx)];
    }
    o
}

#[test]
fn stokes_follow_the_turning_field() {
    let mut s = Session::open(shot(640, 360)).unwrap();
    for (tau, delta, b) in [(0.0, 0.5, 0.3), (0.0, 1.5707963, 0.4), (3e-4, -1.2, 0.2), (-5e-4, 2.6, 0.45)] {
        let w = Wave { a: 0.4, b, delta };
        let ev = s.optics.event(tau);
        let points = [(330, 150), (280, 195), (350, 205), (300, 150)];
        s.surface = Box::new(Wave { a: 0.4, b, delta });
        let f = s.render(tau);
        let (p, nb) = (f.quv.as_ref().unwrap(), f.nu.len());
        for (x, y) in points {
            let want = on_screen(&s, &ev, &w, x as f64 + 0.5, y as f64 + 0.5);
            let t = s.trace(tau, x as f64 + 0.5, y as f64 + 0.5);
            assert!(t.hit, "pixel ({x}, {y}) misses the star");
            let i = f.i[(y * f.width + x) * nb] as f64;
            let at = ((y - p.y0) * p.w + x - p.x0) * 3 * nb;
            for q in 1..4 {
                let (want, tr, fr) = (want[q] / want[0], t.stokes[0][q] / t.stokes[0][0], p.v[at + (q - 1) * nb] as f64 / i);
                println!("tau {tau:+.0e} delta {delta:+.2} pixel ({x}, {y}) {}/I: field {want:+.9}, trace {tr:+.9}, frame {fr:+.6}", ["", "Q", "U", "V"][q]);
                assert!((tr - want).abs() < 1e-9, "trace");
                assert!((fr - want).abs() < 2e-3, "frame");
            }
        }
    }
}

/// Bare iron with fixed ions and the field along the normal everywhere.
struct Radial {
    outward: bool,
    b: f64,
}
impl SurfaceRadiance for Radial {
    fn source(&self) -> Provenance {
        Provenance::new("MOCK iron in a radial field", &[])
    }
    fn radiance(&self, n: V3, k: V3, _p: f64, nu: &[f64], out: &mut [[f64; 4]]) {
        let iron = Condensed::iron(Ions::Fixed, 1.0).surface(self.b);
        for (v, o) in nu.iter().zip(out) {
            let s = iron.emission(*v, 6e5, dot(n, k).clamp(1e-6, 1.0), if self.outward { 0.0 } else { std::f64::consts::PI }, 0.0);
            *o = [s.i, s.q, s.u, s.v];
        }
    }
}

/// dv/dt = -(e/m c) v x B turns an electron counter-clockwise for a viewer
/// whom B points at. Far below the cyclotron line the wave that turns with it
/// has a refractive index and leaves the metal; the other is totally reflected.
/// So V > 0 at the centre of the disc where B points at the viewer.
#[test]
fn v_is_positive_for_light_that_turns_with_the_electrons() {
    let mut s = Session::open(shot(320, 180)).unwrap();
    let b = 2e13;
    for outward in [true, false] {
        s.surface = Box::new(Radial { outward, b });
        let f = s.render(0.0);
        let (p, nb) = (f.quv.as_ref().unwrap(), f.nu.len());
        let (x, y) = (160, 90);
        let t = s.trace(0.0, x as f64 + 0.5, y as f64 + 0.5);
        // Fresnel emissivities at normal incidence of eps = 1 - w_p^2/(w (w -+ w_ce)).
        let nu_em = t.steps.iter().find(|v| v["quantity"] == "emitted frequency").unwrap()["value"][0].as_f64().unwrap();
        let d = Condensed::iron(Ions::Fixed, 1.0).surface(b).dielectric(nu_em);
        let e = |eps: C| {
            let n = eps.sqrt();
            1.0 - ((c(1.0, 0.0) - n) * (c(1.0, 0.0) + n).inv()).norm2()
        };
        // With the electrons: Re eps > 1, against them: Re eps < 0.
        let (with, against) = if d.plus.re > d.minus.re { (d.plus, d.minus) } else { (d.minus, d.plus) };
        assert!(with.re > 1.0 && against.re < 0.0, "{d:?}");
        let want = (e(with) - e(against)) / (e(with) + e(against)) * if outward { 1.0 } else { -1.0 };
        let (tr, fr) = (t.stokes[0][3] / t.stokes[0][0], (p.v[((y - p.y0) * p.w + x - p.x0) * 3 * nb + 2 * nb] / f.i[(y * f.width + x) * nb]) as f64);
        println!("B {} the viewer: V/I at the centre expected {want:+.5} (Fresnel, electrons turn counter-clockwise about B), trace {tr:+.5}, frame {fr:+.5}, tol 1e-3", if outward { "towards" } else { "away from" });
        assert!((tr - want).abs() < 1e-3 && (fr - want).abs() < 1e-3);
    }
}
