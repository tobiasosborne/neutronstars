//! Azimuthal parts of the emergent field on a tensor grid of (angle to B, mu): the exact decomposition behind the grid product.
use ns_atm::consts::*;
use ns_atm::lines::{LineSet, line_of};
use ns_atm::medium::*;
use ns_atm::solver::AnyLines;
use ns_atm::transfer::*;
use std::f64::consts::PI;

struct Mirror;
impl LowerBoundary for Mirror {
    fn label(&self) -> String {
        "test: mode-exchanging mirror".into()
    }
    fn optics(&self, nu: f64, _t: f64, mu: f64, phi: f64, _th: f64) -> SurfaceOptics {
        let e = H * nu / KEV;
        let a = 0.5 * (1.0 + phi.cos());
        SurfaceOptics { r: [[0.6 * (1.0 - 0.5 * mu), 0.1 * a], [0.05 + 0.1 * a, 0.7 / (1.0 + e)]] }
    }
}
const DIRS: [(f64, f64); 7] = [(0.95, 0.2), (0.6, 0.0), (0.31, 2.0), (0.7, PI), (0.04, 1.0), (1.0, 0.0), (0.8, 4.0)];
const EV: [f64; 5] = [2.0, 60.0, 300.0, 1500.0, 6000.0];

/// A warm column with an outward temperature drop, dense enough to scatter and to hold the resonance.
fn profile(m: &Mesh) -> Vec<f64> {
    m.nodes().iter().map(|x| (3e5f64.powi(4) * (1.0 + 30.0 * x.exp().powf(0.7))).powf(0.25).ln()).collect()
}

fn check(theta: f64, bottom: f64, base: Option<&dyn LowerBoundary>, tol: f64) {
    let med = IonisedStub::new(1.5e13, true);
    let mesh = Mesh::uniform(1e-7, bottom, 24);
    let th = profile(&mesh);
    let col = Column::new(&med, 1.4e14, &mesh, &th);
    for ev in EV {
        let nu = ev * 1e-3 * KEV / H;
        let mut s = AnyLines::new(true, theta, 8, 4, false).system(&col, nu, base, theta, MeshOptions::default());
        s.solve(1e-11);
        let want = s.emergent(&col, &DIRS, theta, base);
        let ray: Vec<_> = DIRS.iter().map(|&(m, p)| line_of(m, p, theta)).collect();
        let partner: Vec<_> = DIRS.iter().map(|&(m, p)| line_of(m, p + PI, theta)).collect();
        // one tensor grid that holds every ray and every partner
        let c: Vec<f64> = ray.iter().chain(&partner).map(|l| l.0).collect();
        let mu: Vec<f64> = DIRS.iter().map(|d| d.0).collect();
        let g = s.parts(&col, &c, &mu);
        let mut worst = 0.0f64;
        let mut azimuthal = 0.0f64;
        for (k, w) in want.iter().enumerate() {
            let harm = |l: &(f64, f64, f64, f64), p: &[[f64; 2]; 3], j: usize| p[0][j] + l.2 * p[1][j] + l.3 * p[2][j];
            let up = &g.up[k * mu.len() + k];
            let mut got = [0, 1].map(|j| harm(&ray[k], up, j));
            azimuthal = azimuthal.max((up[1][0].abs() + up[2][0].abs()) / up[0][0]).max((up[1][1].abs() + up[2][1].abs()) / up[0][1]);
            if let Some(b) = base {
                let dn = &g.deficit[(DIRS.len() + k) * mu.len() + k];
                let d = [0, 1].map(|j| harm(&partner[k], dn, j));
                let r = b.optics(nu, 0.0, DIRS[k].0, DIRS[k].1, theta).r;
                let i = [0, 1].map(|j| r[j][0] * d[0] + r[j][1] * d[1]);
                let t = g.depth[k].transmission(DIRS[k].0);
                for j in 0..2 {
                    got[j] -= t[j][0] * i[0] + t[j][1] * i[1];
                }
            }
            for j in 0..2 {
                worst = worst.max((got[j] / w[j] - 1.0).abs());
            }
        }
        println!("theta_Bn {theta:.3} bottom {bottom:e} E {ev} eV: expected the ray solution, worst relative error {worst:.1e} (tol {tol:.0e}); azimuthal parts up to {azimuthal:.1e}");
        assert!(worst < tol);
        assert!(theta == 0.0 || ev > 100.0 || azimuthal < 1.0);
    }
}

#[test]
fn parts_reproduce_every_ray_of_a_semi_infinite_column() {
    for theta in [0.0, 0.7, PI / 2.0] {
        check(theta, 3e3, None, 1e-9);
    }
}
#[test]
fn parts_reproduce_every_ray_over_a_mirror() {
    for theta in [0.0, 0.7] {
        check(theta, 0.7, Some(&Mirror), 2e-5);
    }
}
#[test]
fn unphysical_nodes_of_the_tensor_grid_are_finite_and_positive() {
    // theta_Bn = 0.3: a ray along B cannot be grazing, the parts exist all the same
    let med = IonisedStub::new(1.5e13, true);
    let mesh = Mesh::uniform(1e-7, 3e3, 24);
    let th = profile(&mesh);
    let col = Column::new(&med, 1.4e14, &mesh, &th);
    let mut s = NuSystem::new(&col, 0.4 * KEV / H, &LineSet::<f64>::inclined(8, 4, 0.3), None, 0.3, MeshOptions::default());
    s.solve(1e-10);
    let g = s.parts(&col, &[0.0, 0.5, 1.0 - 1e-9, 1.0], &[1e-3, 0.5, 1.0]);
    assert!(g.up.iter().all(|p| p[0][0] > 0.0 && p[0][1] > 0.0 && p.iter().flatten().all(|x| x.is_finite())), "{:?}", g.up);
    assert!(g.deficit.is_empty());
}
#[test]
fn directions_along_and_across_the_field_are_limits_of_their_neighbours() {
    let v = Vacuum::one_loop(1.5e13);
    let med = IonisedStub::new(1.5e13, true);
    let nu = 0.4 * KEV / H;
    for rho in [1e-5, 30.0] {
        let m = ModeState::new(&med.response(nu, rho, 6e5), &v, true);
        for (c, near) in [(1.0f64, 1.0 - 1e-13), (0.0, 1e-9)] {
            let (a, b) = (m.vectors(c, 0.0), m.vectors(near, 0.0));
            println!("rho {rho:e} (sign of the detuning {}) c = {c}: expected {b:.6?}, computed {a:.6?}, tol 1e-4", m.a0.signum());
            // the overall sign of a mode vector is free
            for j in 0..2 {
                for k in 0..3 {
                    assert!((a[j][k].powi(2) - b[j][k].powi(2)).abs() < 1e-4, "mode {j} component {k}");
                }
            }
        }
    }
}
