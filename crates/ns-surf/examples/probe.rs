use ns_surf::condensed::*;
use ns_surf::consts::*;
use std::f64::consts::PI;
fn main() {
    let (z, a) = (26.0, 55.845);
    let j = |b: f64, ions: Ions, f: f64, e: f64, mu: f64, th: f64, ph: f64| {
        let rho = surface_density(b, z, a, 1.0);
        let s = CondensedSurface::new(b, z, a, rho, f, f, ions);
        emissivity_stokes(&s.reflect(kev_to_hz(e), mu, th, ph)).i
    };
    let nu0 = 3e16;
    println!("B -> -B:");
    for (e, mu, th, ph) in [(0.002, 0.3, 0.7, 0.9), (0.03, 0.6, 1.2, 2.2), (0.3, 0.2, 0.5, 1.0), (1.0, 0.7, 1.0, 0.3)] {
        for ions in [Ions::Free, Ions::Fixed] {
            println!("E {e} {:.9} {:.9} | phi->-phi {:.9}", j(1e13, ions, nu0, e, mu, th, ph), j(1e13, ions, nu0, e, mu, PI - th, ph + PI), j(1e13, ions, nu0, e, mu, th, -ph));
        }
    }
    println!("angle-mean J at theta_B = 45 deg; columns: damping 1e15 1e16 1e17 1e18 s^-1");
    for b in [4e12, 1e13, 3e13] { for ions in [Ions::Free, Ions::Fixed] {
        for e in [0.002, 0.004, 0.008, 0.03, 0.06, 0.1, 0.2, 0.3, 0.5, 1.0] {
            print!("B {b:.0e} {ions:?} E {e}:");
            for f in [1e15, 1e16, 1e17, 1e18] {
                let (mut s, mut n) = (0.0, 0.0);
                for i in 0..10 { for k in 0..12 { let mu = (i as f64 + 0.5) / 10.0; s += mu * j(b, ions, f, e, mu, PI / 4.0, k as f64 * PI / 6.0); n += mu; } }
                print!(" {:.3}", s / n);
            }
            println!();
        }
    } }
    let t = std::time::Instant::now();
    let mut s = 0.0;
    for i in 0..100000 { s += j(1e13, Ions::Free, 3e16, 0.1 + 1e-6 * i as f64, 0.5, 0.7, 0.3); }
    println!("{s} per call {:.2} us", t.elapsed().as_secs_f64() * 10.0);
}
