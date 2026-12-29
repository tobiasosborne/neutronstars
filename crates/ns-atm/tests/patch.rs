//! One model tabulated on the product grid: lattice, parity, hot-path evaluation against exact rays.
use ns_atm::consts::*;
use ns_atm::medium::*;
use ns_atm::patch::*;
use ns_atm::solver::*;
use ns_atm::transfer::*;
use proptest::prelude::*;
use rayon::prelude::*;
use std::f64::consts::PI;

fn layout() -> Layout {
    Layout::default()
}

#[test]
fn the_cyclotron_line_lies_between_the_same_nodes_and_the_ends_on_the_range_for_every_field() {
    let l = layout();
    for b in [3e12, 1.5e13, 1e14] {
        let s = l.lattice(b);
        let nu = s.nodes();
        let cyc = E * b / (MP * C) / (2.0 * PI);
        println!("B {b:e}: {} nodes, geometric mean of nodes {} and {} at {:.12} E_cp (expected 1), ends {:.9} {:.9} keV (expected {} {})", nu.len(), l.below - 1, l.below, (nu[l.below] * nu[l.below - 1]).sqrt() / cyc, nu[0] * H / KEV, nu[nu.len() - 1] * H / KEV, l.e_min, l.e_max);
        assert!(((nu[l.below] * nu[l.below - 1]).sqrt() / cyc - 1.0).abs() < 1e-10);
        assert!((nu[0] * H / KEV / l.e_min - 1.0).abs() < 1e-10 && (nu[nu.len() - 1] * H / KEV / l.e_max - 1.0).abs() < 1e-10);
        assert!(nu.windows(2).all(|w| w[1] > w[0]));
    }
}
proptest! {
    #[test]
    fn lattice_and_angle_coordinates_invert(lb in 12.5f64..14.0, f in 0.0f64..1.0, a in 1e-6f64..1.5707) {
        let l = layout();
        let s = l.lattice(10f64.powf(lb));
        let nu = l.e_min * (l.e_max / l.e_min).powf(f) * KEV / H;
        let t = s.index(nu);
        prop_assert!((s.nu(t) / nu - 1.0).abs() < 1e-11, "nu {nu:e} -> {t} -> {:e}", s.nu(t));
        let x = s.ratio(nu);
        let i = l.angle_index(x, a);
        prop_assert!((l.angle(x, i) / a - 1.0).abs() < 1e-10, "alpha {a} -> {i} -> {}", l.angle(x, i));
        prop_assert!(i >= -0.5 && i <= l.angles as f64 - 0.5);
    }
}

struct Mirror;
impl LowerBoundary for Mirror {
    fn label(&self) -> String {
        "test mirror".into()
    }
    fn optics(&self, nu: f64, _t: f64, mu: f64, phi: f64, _th: f64) -> SurfaceOptics {
        let e = H * nu / KEV;
        let a = 0.5 * (1.0 + phi.cos());
        SurfaceOptics { r: [[0.6 * (1.0 - 0.5 * mu), 0.1 * a], [0.05 + 0.1 * a, 0.7 / (1.0 + e)]] }
    }
}

/// Deterministic scatter of directions and energies: half of the rays uniform in solid angle, half inside the beam.
fn rays(theta: f64, n: usize) -> Vec<(f64, f64, f64)> {
    let g = |k: usize, a: f64| (0.5 + k as f64 * a).fract();
    (0..n)
        .map(|k| {
            let e = 1e-3 * 5e3f64.powf(g(k, 0.7548776662466927));
            if k % 2 == 0 {
                (e, 0.02 + 0.98 * g(k, 0.5698402909980532), 2.0 * PI * g(k, 0.6180339887498949))
            } else {
                // angle 1e-4 .. 0.3 from B
                let (al, psi) = (1e-4 * 3e3f64.powf(g(k, 0.5698402909980532)), 2.0 * PI * g(k, 0.6180339887498949));
                let (st, ct) = theta.sin_cos();
                let (x, y, z) = (al.sin() * psi.cos(), al.sin() * psi.sin(), al.cos());
                let k = [x * ct + z * st, y, z * ct - x * st];
                (e, k[2].abs().min(1.0), if k[2] < 0.0 { (-k[1]).atan2(-k[0]) } else { k[1].atan2(k[0]) })
            }
        })
        .filter(|r| r.1 > 0.02)
        .collect()
}

/// Errors of a mode intensity in units of the total intensity: (rms, largest) for rays more than 0.01 rad from
/// the field axis, and the same inside the beam.
fn accuracy(theta: f64, column: Extent, base: Option<&dyn LowerBoundary>, tol: [(f64, f64); 2]) {
    let med = IonisedStub::new(1.5e13, true);
    let spec = ModelSpec { teff: 5e5, gravity: 1.4e14, theta_bn: theta, column };
    let atm = solve(&med, base, &spec, &SolverConfig::default()).unwrap();
    let p = atm.patch(&med, base, &layout()).unwrap();
    let mut worst = [(0.0f64, 0.0, 0.0, 0.0); 2];
    let mut sum = [0.0; 2];
    let mut n = [0; 2];
    let all = rays(theta, 300);
    let exact: Vec<_> = all.par_iter().map(|&(e, mu, phi)| atm.emergent(&med, base, e * KEV / H, &[(mu, phi)]).unwrap()[0]).collect();
    for (&(e, mu, phi), want) in all.iter().zip(&exact) {
        let nu = e * KEV / H;
        let got = match base {
            None => p.intensity(nu, mu, phi).unwrap(),
            Some(b) => p.intensity_over(nu, mu, phi, &b.optics(nu, p.t_base(), mu, phi, theta).r).unwrap(),
        };
        let tot = want[0] + want[1];
        let (c, ..) = ns_atm::lines::line_of(mu, phi, theta);
        let k = usize::from(c > 0.01f64.cos());
        for j in 0..2 {
            let d = (got[j] - want[j]) / tot;
            if d.abs() > worst[k].0 {
                worst[k] = (d.abs(), e, mu, phi);
            }
            sum[k] += d * d;
            n[k] += 1;
        }
    }
    for k in 0..2 {
        let rms = (sum[k] / n[k] as f64).sqrt();
        let w = worst[k];
        println!(
            "theta_Bn {theta:.3} {column:?}, {} rays {} the beam: expected exact rays; mode error / total intensity: rms {rms:.1e} (tol {:.0e}), worst {:.1e} (tol {:.0e}) at E {:.4} keV mu {:.3} phi {:.3}",
            n[k] / 2, ["outside", "inside"][k], tol[k].0, w.0, tol[k].1, w.1, w.2, w.3
        );
        assert!(rms < tol[k].0 && w.0 < tol[k].1);
    }
}
#[test]
fn semi_infinite_patch_reproduces_exact_rays() {
    accuracy(0.8, Extent::SemiInfinite, None, [(2e-3, 2e-2), (4e-2, 3e-1)]);
}
#[test]
fn aligned_patch_reproduces_exact_rays() {
    accuracy(0.0, Extent::SemiInfinite, None, [(2e-3, 2e-2), (4e-2, 3e-1)]);
}
#[test]
fn finite_patch_over_a_mirror_reproduces_exact_rays() {
    accuracy(0.8, Extent::Finite(1.0), Some(&Mirror), [(2e-3, 2e-2), (4e-2, 3e-1)]);
}
#[test]
fn arguments_outside_the_domain_are_errors() {
    let med = IonisedStub::new(1.5e13, true);
    let spec = ModelSpec { teff: 5e5, gravity: 1.4e14, theta_bn: 0.0, column: Extent::SemiInfinite };
    let atm = solve(&med, None, &spec, &SolverConfig::default()).unwrap();
    let p = atm.patch(&med, None, &layout()).unwrap();
    let nu = 0.3 * KEV / H;
    for (n, m, f) in [(nu, 0.0, 0.0), (nu, 1.0 + 1e-9, 0.0), (nu, f64::NAN, 0.0), (nu, 0.5, f64::INFINITY), (1e-5 * nu, 0.5, 0.0), (1e3 * nu, 0.5, 0.0), (f64::NAN, 0.5, 0.0)] {
        assert!(p.intensity(n, m, f).is_err(), "{n:e} {m} {f}");
    }
    assert!(p.intensity_over(nu, 0.5, 0.0, &[[0.0; 2]; 2]).is_err(), "a semi-infinite atmosphere has no base");
}

/// `intensities` takes four rays at a time; single rays are the reference. Every batch length up to 9 is tried,
/// so that all remainders occur, and rays beyond 1e5 rad in phi, which take another path.
#[test]
fn batches_equal_single_rays() {
    let med = IonisedStub::new(1.5e13, true);
    let (theta, nu0) = (0.8, KEV / H);
    for base in [None, Some(&Mirror as &dyn LowerBoundary)] {
        let column = if base.is_some() { Extent::Finite(1.0) } else { Extent::SemiInfinite };
        let spec = ModelSpec { teff: 5e5, gravity: 1.4e14, theta_bn: theta, column };
        let p = solve(&med, base, &spec, &SolverConfig::default()).unwrap().patch(&med, base, &layout()).unwrap();
        let mut all: Vec<[f64; 3]> = rays(theta, 4000).iter().map(|r| [r.0 * nu0, r.1, r.2]).collect();
        let nodes = layout().lattice(1.5e13).nodes();
        // both ends of the band, straight up, along the field, on the cyclotron line, far beyond one turn
        all.extend([[nodes[0], 0.5, 1.0], [nodes[nodes.len() - 1], 0.5, 1.0], [nu0, 1.0, 0.3], [nu0, theta.cos(), 0.0], [E * 1.5e13 / (MP * C) / (2.0 * PI), 0.3, 2.0], [nu0, 0.4, 3e5], [nu0, 0.4, -7.0]]);
        let r: Vec<[[f64; 2]; 2]> = all.iter().map(|a| Mirror.optics(a[0], 0.0, a[1], a[2], theta).r).collect();
        let one = |i: usize| if base.is_none() { p.intensity(all[i][0], all[i][1], all[i][2]) } else { p.intensity_over(all[i][0], all[i][1], all[i][2], &r[i]) }.unwrap();
        let many = |a: usize, b: usize, o: &mut [[f64; 2]]| if base.is_none() { p.intensities(&all[a..b], o) } else { p.intensities_over(&all[a..b], &r[a..b], o) };
        let mut worst = (0.0f64, 0);
        let mut a = 0;
        let mut n = 0;
        while a < all.len() {
            let b = (a + n).min(all.len());
            let mut o = vec![[f64::NAN; 2]; b - a];
            many(a, b, &mut o).unwrap();
            for i in a..b {
                let w = one(i);
                for j in 0..2 {
                    let e = (o[i - a][j] - w[j]).abs() / (w[0] + w[1]).max(1e-280);
                    assert!(e.is_finite());
                    if e > worst.0 {
                        worst = (e, i);
                    }
                }
            }
            a = b;
            n = (n + 1) % 10;
        }
        println!("{column:?}: {} rays in batches of 0 to 9, expected: single rays; largest difference / total intensity {:.1e} (tol 1e-6) at {:?}", all.len(), worst.0, all[worst.1]);
        assert!(worst.0 < 1e-6);
        for bad in 0..6 {
            let mut q = all[..6].to_vec();
            q[bad][1] = 1.5;
            let mut o = [[0.0; 2]; 6];
            let e = if base.is_none() { p.intensities(&q, &mut o) } else { p.intensities_over(&q, &r[..6], &mut o) }.unwrap_err();
            assert!(format!("{e:?}").contains("mu = 1.5"), "{e:?}");
        }
        assert!(p.intensities(&all[..3], &mut [[0.0; 2]; 2]).is_err() && p.intensities_over(&all[..3], &r[..2], &mut [[0.0; 2]; 3]).is_err(), "lengths differ");
    }
}
