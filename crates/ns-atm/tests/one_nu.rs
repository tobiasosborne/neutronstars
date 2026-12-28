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
