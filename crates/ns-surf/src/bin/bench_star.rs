//! Single-thread timing of the forward model.
use ns_surf::consts::*;
use ns_surf::engine::*;
use ns_surf::star::*;
use ns_surf::tmap::MapKind;
use std::hint::black_box;
use std::time::Instant;

fn main() {
    let nu: Vec<f64> = (0..340).map(|i| kev_to_hz(0.001 * 2000f64.powf(i as f64 / 339.0))).collect();
    let map = MapKind::FluxTube { depth: 0.003, chi: 0.003 };
    let mut out = vec![0.0; L_EVEN * nu.len()];
    let mut time = |name: &str, f: &mut dyn FnMut(usize)| {
        let mut best = f64::INFINITY;
        for _ in 0..7 {
            let t = Instant::now();
            for i in 0..50 {
                f(i);
            }
            best = best.min(t.elapsed().as_secs_f64() / 50.0);
        }
        println!("{name}: {:.1} us", best * 1e6);
    };
    let geom = |i: usize| Geometry::new(Body::new((1.4 + 1e-4 * i as f64) * GM_SUN / G_NEWTON, 1.3e6));
    time("everything new (lens, maps, deposit, spectrum; 340 nu, 4 Legendre moments)", &mut |i| {
        let s = ThermalStar::new(&geom(i), map, 1e13, &nu, None, 12, 16);
        s.moments(9e5, &mut out);
        black_box(&out);
    });
    let s = ThermalStar::new(&geom(0), map, 1e13, &nu, None, 12, 16);
    let mut out = vec![0.0; L_EVEN * nu.len()];
    time("new T_pole on a prepared star", &mut |i| {
        s.moments(9e5 + i as f64, &mut out);
        black_box(&out);
    });
}
