//! Mesh refinement in the Wien tail: cheap where the layer's own emission cannot matter, accurate all the same.
use ns_atm::consts::*;
use ns_atm::medium::IonisedStub;
use ns_atm::solver::*;
use ns_atm::transfer::*;
use rayon::prelude::*;

#[test]
fn refinement_of_visible_layers_suffices() {
    let med = IonisedStub::new(1.5e13, true);
    let dirs = [(0.95, 0.3), (0.5, 2.0), (0.7, 0.0), (0.15, 1.0)];
    for (teff, theta) in [(2e5, 0.0), (6e5, 0.8)] {
        let spec = ModelSpec { teff, gravity: 1.6e14, theta_bn: theta, column: Extent::SemiInfinite };
        let atm = solve(&med, None, &spec, &SolverConfig::default()).unwrap();
        let mesh = Mesh::uniform(atm.m[0], atm.m[atm.m.len() - 1], (atm.m.len() - 1) / 4);
        let th: Vec<f64> = atm.temperature.iter().map(|t| t.ln()).collect();
        let col = Column::new(&med, spec.gravity, &mesh, &th);
        let lines = AnyLines::new(true, theta, 8, 4, false);
        let all: Vec<_> = [0.3, 1.0, 3.0, 8.0, 20.0]
            .par_iter()
            .map(|&e| {
                let nu = e * KEV / H;
                let f = |step: f64, range: f64| {
                    let mut s = lines.system(&col, nu, None, theta, MeshOptions { wien_step: step, wien_range: range, derivatives: false, ..Default::default() });
                    s.solve(1e-10);
                    (s.nodes(), s.emergent(&col, &dirs, theta, None))
                };
                let (n0, want) = f(0.7, 1e9);
                let rows: Vec<_> = [(1.0, 1e9), (2.0, 1e9), (2.0, 25.0), (4.0, 25.0)]
                    .iter()
                    .map(|&(s, r)| {
                        let (n, i) = f(s, r);
                        let err = i.iter().zip(&want).flat_map(|(a, b)| [(a[0] - b[0]).abs() / (b[0] + b[1]), (a[1] - b[1]).abs() / (b[0] + b[1])]).fold(0.0, f64::max);
                        (s, r, n, err)
                    })
                    .collect();
                (e, n0, rows)
            })
            .collect();
        for (e, n0, rows) in all {
            for (s, r, n, err) in rows {
                println!("T_eff {teff:e} theta_Bn {theta} E {e} keV step {s} range {r:e}: {n} nodes, reference {n0} nodes; relative difference {err:.1e} (tol 1e-3 for step 2, range 25)");
                if (s, r) == (2.0, 25.0) {
                    assert!(err < 1e-3);
                }
            }
        }
    }
}
