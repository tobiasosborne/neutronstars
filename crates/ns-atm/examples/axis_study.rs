//! How many nodes does each axis of the grid need? One axis at a time, the others fixed at a typical value;
//! prints the largest and rms error at points between the nodes. Usage: axis_study [n ...]
use ns_atm::consts::*;
use ns_atm::grid::*;
use ns_atm::ionised::{IonisedMicro, Rates};
use ns_atm::patch::*;
use ns_atm::solver::*;
use ns_atm::transfer::{BlackBase, LowerBoundary};
use rayon::prelude::*;

const HOME: [f64; 5] = [4e5, 1.5e13, 0.7, 1.6e14, 1.0];

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let axis: usize = args[0].parse().expect("axis: 0 T_eff, 1 B, 2 theta_Bn, 3 g, 4 column");
    let finite = axis == 4 || args.get(1).is_some_and(|s| s == "finite");
    let range = [(1e5, 1.2e6), (3e12, 1e14), (0.0, 0.0), (6e13, 6e14), (1e-2, 30.0)][axis];
    let ns: Vec<usize> = args.iter().skip(2).map(|x| x.parse().unwrap()).collect();
    let layout = Layout::default();
    let table = |x: f64| -> Raw {
        let mut h = HOME;
        h[axis] = x;
        let med = IonisedMicro::with_rates(h[1], true, Rates::Exact);
        let cache = std::path::PathBuf::from("target/atm-cache").join(format!("rates-micro-{:e}.bin", h[1]));
        if cache.exists() { med.load(&cache).unwrap(); }
        let base: Option<&dyn LowerBoundary> = finite.then_some(&BlackBase);
        let spec = ModelSpec { teff: h[0], gravity: h[3], theta_bn: h[2], column: if finite { Extent::Finite(h[4]) } else { Extent::SemiInfinite } };
        let atm = solve(&med, base, &spec, &SolverConfig { parallel: false, ..Default::default() }).unwrap_or_else(|e| panic!("{spec:?} {e:?}"));
        let r = atm.raw(&med, base, &layout).unwrap();
        if axis != 1 && !cache.exists() { med.save(&cache).unwrap(); }
        r
    };
    let checks: Vec<f64> = [0.07, 0.21, 0.38, 0.5, 0.64, 0.81, 0.95].iter().map(|f| if axis == 2 { f * std::f64::consts::FRAC_PI_2 } else { (f64::ln(range.0) + f * f64::ln(range.1 / range.0)).exp() }).collect();
    let want: Vec<Raw> = checks.par_iter().map(|x| table(*x)).collect();
    let nu = layout.lattice(1.5e13).nodes();
    let na = layout.angles * (layout.mus + 1);
    for n in ns {
        let nodes: Vec<f64> = if axis == 2 { (0..n).map(|i| std::f64::consts::FRAC_PI_2 * i as f64 / (n - 1) as f64).collect() } else { Axis::log(range.0, range.1, n).nodes };
        let t = std::time::Instant::now();
        let tab: Vec<Raw> = nodes.par_iter().map(|x| table(*x)).collect();
        println!("axis {axis}, {n} nodes ({:.0} s):", t.elapsed().as_secs_f64());
        for (x, w) in checks.iter().zip(&want) {
            let (e, o) = if axis == 2 { inclination_weights(n, *x) } else { let w = Axis::log(range.0, range.1, n).weights(*x).unwrap(); (w.clone(), w) };
            // per band: rms and largest error of the intensity (alpha > 0.01) and of the share
            let mut s = vec![[0.0f64; 5]; 5];
            for (k, v) in nu.iter().enumerate() {
                let kev = v * H / KEV;
                let ib = [0.01, 0.1, 1.0, 5.0, 21.0].iter().position(|b| kev < *b).unwrap();
                let lat = layout.lattice(if axis == 1 { *x } else { HOME[1] });
                let teff = if axis == 0 { *x } else { HOME[0] };
                let xx = (H * lat.nodes()[k] / (KB * teff)).max(1.0);
                let first = (0..layout.angles).find(|i| layout.angle(lat.ratio(lat.nodes()[k]), *i as f64) >= 0.01).unwrap();
                for i in first * (layout.mus + 1)..na {
                    let c = k * na + i;
                    for l in 0..6 {
                        let ww = if l == 2 || l == 3 { &o } else { &e };
                        let g: f64 = ww.iter().zip(&tab).map(|(a, t)| a * t.up[c][l] as f64).sum::<f64>() - w.up[c][l] as f64;
                        let g = if l == 0 { g * xx } else { g }.abs();
                        let j = if l == 0 { 0 } else { 2 };
                        s[ib][j] += g * g;
                        s[ib][j + 1] = s[ib][j + 1].max(g);
                    }
                    s[ib][4] += 1.0;
                }
            }
            let dt = (0..PROFILE).map(|i| (e.iter().zip(&tab).map(|(a, t)| a * t.profile[i] as f64).sum::<f64>() - w.profile[i] as f64).abs()).fold(0.0, f64::max);
            println!("  at {x:9.3e}: T {dt:.0e}; I rms/max by band {}", s.iter().map(|s| format!("{:.0e}/{:.0e} ({:.0e}/{:.0e})", (s[0] / s[4]).sqrt(), s[1], (s[2] / s[4] / 5.0).sqrt(), s[3])).collect::<Vec<_>>().join("  "));
        }
    }
}
