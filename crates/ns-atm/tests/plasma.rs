//! Rays close to the field axis below the plasma energy: the O mode turns longitudinal where eps_zz = 0, in a
//! layer as thin as the collisional width of the resonance. The emergent intensity must not depend on where mesh nodes happen to fall.
use ns_atm::consts::*;
use ns_atm::medium::IonisedStub;
use ns_atm::solver::AnyLines;
use ns_atm::transfer::*;

#[test]
fn optical_beam_along_the_field_does_not_depend_on_the_mesh() {
    let med = IonisedStub::new(1.5e13, true);
    let theta = 0.0;
    let run = |ne: usize| -> Vec<[f64; 2]> {
        let mesh = Mesh::uniform(1e-7, 3e3, ne);
        let th: Vec<f64> = mesh.nodes().iter().map(|x| (3e5f64.powi(4) * (1.0 + 30.0 * x.exp().powf(0.7))).powf(0.25).ln()).collect();
        let col = Column::new(&med, 1.4e14, &mesh, &th);
        let mut o = vec![];
        for ev in [1.0, 3.0, 10.0, 40.0] {
            let mut s = AnyLines::new(true, theta, 8, 4, false).system(&col, ev * 1e-3 * KEV / H, None, theta, MeshOptions { wien_step: 2.0, derivatives: false, ..Default::default() });
            s.solve(1e-10);
            let a = [1e-5f64, 3e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 0.1];
            o.extend(s.emergent(&col, &a.map(|a| (a.cos(), 0.0)), theta, None));
        }
        o
    };
    let want = run(70);
    for (ne, tol) in [(26, 1e-3), (27, 1e-3), (40, 1e-3)] {
        let got = run(ne);
        let e: Vec<f64> = got.iter().zip(&want).map(|(a, b)| (a[0] - b[0]).abs().max((a[1] - b[1]).abs()) / (b[0] + b[1])).collect();
        let worst = e.iter().fold(0.0f64, |a, b| a.max(*b));
        println!("{ne} elements against 70: largest difference {worst:.1e} (tol {tol:.0e}); by energy (1, 3, 10, 40 eV) and angle: {:?}", e.chunks(8).map(|c| c.iter().map(|x| format!("{x:.0e}")).collect::<Vec<_>>().join(" ")).collect::<Vec<_>>());
        assert!(worst < tol);
    }
}
