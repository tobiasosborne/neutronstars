use ns_atm::consts::*;
use ns_atm::lines::LineSet;
use ns_atm::medium::*;
use ns_atm::simd::V;
use ns_atm::transfer::*;

/// Around the proton cyclotron line every number entering the solver is finite and the solve converges.
#[test]
fn proton_cyclotron_line_is_regular() {
    let med = IonisedStub::new(1.5e13, true);
    let mesh = Mesh::uniform(1e-7, 1e4, 26);
    let th: Vec<f64> = mesh.nodes().iter().map(|x| (4e5f64).ln() + 0.25 * (0.5 + 0.75 * x.exp() * 0.05).ln()).collect();
    let col = Column::new(&med, 1.4e14, &mesh, &th);
    let eb = HBAR * E * 1.5e13 / (MP * C);
    for d in [-0.3, -0.01, -1e-3, -1e-4, -1e-5, 0.0, 1e-5, 1e-4, 1e-3, 0.01, 0.3] {
        let nu = eb * (1.0 + d) / H;
        let mut s = NuSystem::new(&col, nu, &LineSet::<V>::aligned(8), None, 0.0, MeshOptions::default());
        let fin = |v: &[V]| v.iter().position(|v| v.0.iter().any(|x| !x.is_finite() || *x < 0.0));
        println!("d={d:e} split {:?} nq {} res {:?}", s.n.split, s.n.nq, s.n.resonance());
        for (name, v) in [("chi", &s.main.chi), ("kap", &s.main.kap), ("pj", &s.main.pj)] {
            assert_eq!(fin(v), None, "{name} at d={d:e}: {:?}", fin(v).map(|i| v[i]));
        }
        s.solve(1e-9);
        println!("  iterations {}", s.iterations);
    }
}

#[test]
fn frequency_lattice_is_shared_and_integrates() {
    use ns_atm::solver::frequency_grid;
    use std::collections::HashSet;
    let (h, k) = (6.62607015e-27, 1.380649e-16);
    let kt = |t: f64| k * t / 1.602176634e-9;
    for b in [0.0, 1.5e13, 1e14] {
        let g = |t: f64| frequency_grid(3e-3 * kt(t), 32.0 * kt(t), b, 4, 4.0, (0.1 * kt(4e5), 20.0 * kt(4e5)));
        let (a, c) = (g(4e5), g(4.6e5));
        let s: HashSet<u64> = a.iter().map(|x| x.0.to_bits()).collect();
        let common = c.iter().filter(|x| s.contains(&x.0.to_bits())).count();
        println!("B {b:e}: {} and {} frequencies, {common} shared", a.len(), c.len());
        assert!(common + 12 >= c.len());
        assert!(a.windows(2).all(|w| w[1].0 > w[0].0));
        // int B_nu dnu = sigma T^4/pi; below 3e-3 kT it holds 2e-9 of the total
        let t = 4e5;
        let q: f64 = a.iter().map(|&(nu, w)| w * 2.0 * h * nu.powi(3) / 2.99792458e10f64.powi(2) / (h * nu / (k * t)).exp_m1()).sum();
        let want = 5.670374419e-5 * t.powi(4) / std::f64::consts::PI;
        println!("  int B dnu expected {want:.8e} (sigma T^4/pi) computed {q:.8e} err {:.1e} tol 2e-6", q / want - 1.0);
        assert!((q / want - 1.0).abs() < 2e-6);
    }
}

/// Nearly conservative scattering through tau ~ 2e4, where the moment iteration cannot converge
/// (h nu = 52 kT even at the base, and no refinement for it).
#[test]
fn deep_scattering_column() {
    let mesh = Mesh::uniform(1e-7, 6e4, 30);
    for (b, teff, nu) in [(1e13, 5e6, 4.44e19), (4e13, 1e6, 2.405e19), (4e13, 5e6, 3.4e19)] {
        let med = IonisedStub::new(b, true);
        let th: Vec<f64> = mesh.nodes().iter().map(|x| f64::ln(teff) + 0.25 * (0.5 + 0.75 * x.exp() * 0.1).ln()).collect();
        let col = Column::new(&med, 2.4e14, &mesh, &th);
        let mut s = NuSystem::new(&col, nu, &LineSet::<V>::aligned(8), None, 0.0, MeshOptions::default());
        let t = std::time::Instant::now();
        s.solve(1e-9);
        println!("B {b:e} nu {nu:e}: {} iterations, dense {}, largest local residual {:.1e}, tol 1e-9, {:.1} ms", s.iterations, s.dense(), s.residual(), t.elapsed().as_secs_f64() * 1e3);
        assert!(s.residual() < 1e-9);
    }
}

/// The direct solution of the scattering coupling is the converged iteration.
#[test]
fn dense_and_iterative_scattering_agree() {
    let mesh = Mesh::uniform(1e-7, 1e4, 26);
    let med = IonisedStub::new(1.5e13, true);
    let th: Vec<f64> = mesh.nodes().iter().map(|x| f64::ln(4e5) + 0.25 * (0.5 + 0.75 * x.exp() * 0.05).ln()).collect();
    let col = Column::new(&med, 1.4e14, &mesh, &th);
    for e in [0.03, 0.3, 1.0, 5.0] {
        let new = || NuSystem::new(&col, e * KEV / H, &LineSet::<V>::aligned(8), None, 0.0, MeshOptions::default());
        let (mut a, mut b) = (new(), new());
        a.solve(1e-12);
        b.make_dense();
        b.solve(1e-12);
        let d = a.x.iter().zip(&b.x).map(|(x, y)| (x / y - 1.0).abs()).fold(0.0, f64::max);
        println!("E {e} keV: iterations {} vs direct {}, worst relative difference {d:.1e}, tol 1e-8", a.iterations, b.iterations);
        assert!(d < 1e-8 && b.iterations < 4);
    }
}

/// 1e5 K, 3e12 G: at 10 to 20 keV the light at the top is 1e-50 to 1e-100 of that at the base and has scattered hundreds
/// of times. The iteration needs a good first estimate of it at every depth, or it measures its residual on scales that
/// are wrong by powers of ten.
#[test]
fn light_from_far_below_takes_few_scattering_iterations() {
    let mesh = Mesh::uniform(1e-7, 1e4, 26);
    let med = IonisedStub::new(3e12, true);
    let th: Vec<f64> = mesh.nodes().iter().map(|x| 0.25 * (3e4f64.powi(4) + (5.7e5 * ((x.exp() / 100.0).powf(2.0 / 7.0))).powi(4)).ln()).collect();
    let col = Column::new(&med, 6e13, &mesh, &th);
    for theta in [60.0f64, 90.0] {
        let theta = theta.to_radians();
        for e in [2.0, 8.0, 14.0, 20.0] {
            let o = MeshOptions { wien_step: 2.0, derivatives: false, ..Default::default() };
            let mut s = NuSystem::new(&col, e * KEV / H, &LineSet::<f64>::inclined(8, 8, theta), None, theta, o);
            s.solve(1e-9);
            println!("theta_Bn {theta:.2} E {e} keV: {} nodes, mean intensity at the top {:.2e} of the base, {} iterations (tol 40), dense {}, residual {:.1e} (tol 1e-9)", s.n.nq, s.x[0] / s.x[s.x.len() - 6], s.iterations, s.dense(), s.residual());
            assert!(s.residual() < 1e-9 && s.iterations <= 40 && !s.dense());
        }
    }
}
