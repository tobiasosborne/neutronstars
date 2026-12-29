//! Cost of one evaluation of a tabulated atmosphere, one thread. Times are on-CPU times of the thread
//! (/proc/thread-self/schedstat), so that other jobs on the machine do not count.
use ns_atm::consts::*;
use ns_atm::medium::IonisedStub;
use ns_atm::patch::Layout;
use ns_atm::solver::*;
use ns_atm::transfer::BlackBase;
use std::hint::black_box;

fn cpu() -> f64 {
    let s = std::fs::read_to_string("/proc/thread-self/schedstat").unwrap();
    s.split_whitespace().next().unwrap().parse::<f64>().unwrap() * 1e-9
}

fn main() {
    let runs: usize = std::env::args().nth(1).map_or(9, |a| a.parse().unwrap());
    let only = std::env::args().nth(2);
    let med = IonisedStub::new(1.5e13, true);
    for column in [Extent::SemiInfinite, Extent::Finite(1.0)] {
        let base = BlackBase;
        let base: Option<&dyn ns_atm::transfer::LowerBoundary> = if column == Extent::SemiInfinite { None } else { Some(&base) };
        let spec = ModelSpec { teff: 5e5, gravity: 1.4e14, theta_bn: 0.8, column };
        let atm = solve(&med, base, &spec, &SolverConfig::default()).unwrap();
        let p = atm.patch(&med, base, &Layout::default()).unwrap();
        let g = |k: usize, a: f64| (0.5 + k as f64 * a).fract();
        let scattered: Vec<(f64, f64, f64)> = (0..50_000).map(|k| (1e-3 * 5e3f64.powf(g(k, 0.7548776662466927)) * KEV / H, 0.001 + 0.999 * g(k, 0.5698402909980532), 6.28 * g(k, 0.6180339887498949))).collect();
        // an image: one frequency after the other, directions changing slowly
        let image: Vec<(f64, f64, f64)> = (0..50_000).map(|k| (scattered[k / 2000].0, 0.2 + 0.7 * (k % 2000) as f64 / 2000.0, 1.0 + 1e-3 * (k % 2000) as f64)).collect();
        let r = [[0.3, 0.05], [0.05, 0.2]];
        if only.as_ref().is_some_and(|o| !format!("{column:?}").starts_with(o)) {
            continue;
        }
        for (name, q) in [("scattered", &scattered), ("coherent", &image)] {
            let mut best = f64::INFINITY;
            for _ in 0..runs {
                std::thread::yield_now(); // brings the kernel's counter up to date
                let t = cpu();
                let mut s = 0.0;
                for &(nu, mu, phi) in q {
                    let i = if base.is_none() { p.intensity(nu, mu, phi) } else { p.intensity_over(nu, mu, phi, &r) }.unwrap();
                    s += i[0] + i[1];
                }
                black_box(s);
                std::thread::yield_now();
                best = best.min((cpu() - t) / q.len() as f64);
            }
            println!("{column:?} {name}: {:.1} ns per direction (both modes), best of {runs} runs of {}", best * 1e9, q.len());
        }
    }
}
