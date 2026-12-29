//! Emergent intensities: closed forms, internal consistency, reflecting bases, limits.
use ns_atm::consts::*;
use ns_atm::medium::*;
use ns_atm::quad::gauss_legendre;
use ns_atm::solver::*;
use ns_atm::transfer::*;
use std::f64::consts::PI;

/// Made-up reflector: depends on mode, angle, azimuth and energy, exchanges modes.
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

fn isothermal(col: &Mesh, t: f64) -> Vec<f64> {
    vec![t.ln(); col.n_nodes()]
}

/// Without scattering an isothermal slab over a reflector has the closed solution
/// I_j = B/2 (1 - e^-tau_j) + e^-tau_j [ sum_j' R_jj' B/2 (1 - e^-tau'_j') + (1 - sum_j' R_jj') B/2 ],
/// tau' along the specular partner. The optical depths are integrated here, independently of the solver.
#[test]
fn reflecting_base_closed_form() {
    let mut med = IonisedStub::new(1.5e13, false);
    med.scattering = false;
    let (g, t, y) = (1.4e14, 6e5, 3.0);
    let theta = 40f64.to_radians();
    let lines = ns_atm::lines::LineSet::<f64>::inclined(8, 4, theta);
    let mut errors = vec![];
    for ne in [16, 24, 32, 48] {
        let mesh = Mesh::uniform(1e-7, y, ne);
        let th = isothermal(&mesh, t);
        let col = Column::new(&med, g, &mesh, &th);
        let mut worst = 0.0f64;
    for e in [0.03, 0.2, 0.7, 1.5] {
        let nu = e * KEV / H;
        let mut s = NuSystem::new(&col, nu, &lines, Some(&Mirror), theta, MeshOptions::default());
        s.solve(1e-10);
        let dirs = [(0.9, 0.3), (0.5, 0.0), (0.3, 2.0), (0.7, PI), (0.05, 1.0)];
        let i = s.emergent(&col, &dirs, theta, Some(&Mirror));
        let tau = |mu: f64, phi: f64| -> [f64; 2] {
            let c = mu * theta.cos() + (1.0 - mu * mu).sqrt() * theta.sin() * phi.cos();
            let mut o = [0.0; 2];
            for p in 0..40 {
                let (l0, l1) = ((1e-7f64).ln(), y.ln());
                let d = (l1 - l0) / 40.0;
                let (x, w) = gauss_legendre(12, l0 + p as f64 * d, l0 + (p + 1) as f64 * d);
                for (x, w) in x.iter().zip(&w) {
                    let m = x.exp();
                    let r = med.response(nu, med.density(g * m, t), t);
                    let v = ModeState::new(&r, &med.vacuum(), true).vectors(c.abs(), 0.0);
                    for j in 0..2 {
                        o[j] += w * m / mu * (0..3).map(|k| v[j][k] * v[j][k] * r.abs[k]).sum::<f64>();
                    }
                }
            }
            o
        };
        let b2 = H * nu.powi(3) / (C * C) / (H * nu / (KB * t)).exp_m1();
        for (&(mu, phi), i) in dirs.iter().zip(&i) {
            let (up, dn) = (tau(mu, phi), tau(mu, phi + PI));
            let r = Mirror.optics(nu, t, mu, phi, theta).r;
            for j in 0..2 {
                let base: f64 = (0..2).map(|k| r[j][k] * (1.0 - (-dn[k]).exp())).sum::<f64>() + 1.0 - r[j][0] - r[j][1];
                let want = b2 * (1.0 - (-up[j]).exp() + (-up[j]).exp() * base);
                worst = worst.max((i[j] / want - 1.0).abs());
            }
        }
    }
    println!("slab over a reflector, {ne} elements: expected closed form, worst relative error {worst:.1e}");
    errors.push(worst);
    }
    assert!(errors[3] < 1e-6 && errors[3] < 0.05 * errors[0], "{errors:?}, tol 1e-6 at 48 elements");
}

/// The rays requested from outside and the solver's own lines carry the same flux.
#[test]
fn emergent_rays_carry_the_flux_of_the_model() {
    let med = IonisedStub::new(1.5e13, true);
    for (theta, base) in [(0.0, None), (0.7, None), (0.0, Some(&Mirror as &dyn LowerBoundary)), (0.7, Some(&Mirror as &dyn LowerBoundary))] {
        let spec = ModelSpec { teff: 4e5, gravity: 1.4e14, theta_bn: theta, column: if base.is_some() { Extent::Finite(1.0) } else { Extent::SemiInfinite } };
        let cfg = SolverConfig { rings: 12, azimuths: 8, ..Default::default() };
        let a = solve(&med, base, &spec, &cfg).unwrap();
        println!("theta_Bn {theta}, base {:?}: flux error {:.1e} equilibrium {:.1e}, {} steps", base.map(|b| b.label()), a.report.flux_error, a.report.equilibrium_error, a.report.history.len());
        // product rule in the surface frame, denser towards the pencil along B
        let (nm, np) = (96, if theta == 0.0 { 1 } else { 48 });
        let (mu, wm) = gauss_legendre(nm, 0.0, 1.0);
        // the core of the proton cyclotron line has angular structure that 12 rings follow to about 0.5 %
        for (e, tol) in [(0.02, 2e-3), (0.0947, 1.2e-2), (0.2, 2e-3)] {
            let nu = e * KEV / H;
            let phis: Vec<f64> = (0..np).map(|k| PI * (k as f64 + 0.5) / np as f64).collect();
            let dirs: Vec<(f64, f64)> = mu.iter().flat_map(|&m| phis.iter().map(move |&p| (m, p))).collect();
            let i = a.emergent(&med, base, nu, &dirs).unwrap();
            let f: f64 = i.iter().enumerate().map(|(k, i)| 2.0 * PI * wm[k / np] * mu[k / np] * (i[0] + i[1]) / np as f64).sum();
            let want = a.flux(&med, base, nu);
            println!("  E {e} keV: F_nu from rays {f:.6e}, from the solver {want:.6e}, difference {:.1e}, tol {tol}", f / want - 1.0);
            assert!((f / want - 1.0).abs() < tol);
        }
    }
}

/// Emergent angular law of the conservative grey atmosphere: I(mu)/F = sqrt(3)/(4 pi) H(mu).
#[test]
fn grey_limb_darkening_is_chandrasekhars_h_function() {
    // H(mu) for isotropic conservative scattering, oracle/milne.py (mpmath)
    let hopf = include_str!("data/hopf_h.in");
    let want: Vec<(f64, f64)> = hopf.lines().filter(|l| !l.starts_with('#')).map(|l| {
        let mut w = l.split_whitespace().map(|x| x.parse::<f64>().unwrap());
        (w.next().unwrap(), w.next().unwrap())
    }).collect();
    let med = Grey { kappa: 1.0 };
    let teff = 1e6;
    let spec = ModelSpec { teff, gravity: 1e14, theta_bn: 0.0, column: Extent::SemiInfinite };
    let cfg = SolverConfig { elements: 44, rings: 18, m_top: 1e-6, m_bot: 60.0, tol: 1e-9, conversion: Conversion::None, ..Default::default() };
    let a = solve(&med, None, &spec, &cfg).unwrap();
    let nus = frequency_grid(1e-3 * KB * teff / KEV, 60.0 * KB * teff / KEV, 0.0, 6, 2.0, (0.0, 1e9));
    let dirs: Vec<(f64, f64)> = want.iter().map(|w| (w.0, 0.0)).collect();
    let mut i = vec![0.0; dirs.len()];
    for (nu, w) in nus {
        for (s, v) in i.iter_mut().zip(a.emergent(&med, None, nu, &dirs).unwrap()) {
            *s += w * (v[0] + v[1]);
        }
    }
    let f = SIGMA_SB * teff.powi(4);
    for ((mu, h), i) in want.iter().zip(&i) {
        let e = 3f64.sqrt() / (4.0 * PI) * h;
        println!("mu {mu}: I/F expected {e:.8} (H function) computed {:.8} err {:.1e} tol 2e-6", i / f, i / f / e - 1.0);
        assert!((i / f / e - 1.0).abs() < 2e-6);
    }
}

/// A thick isothermal slab with scattering over any reflector is a black body well below its surface: every line
/// carries B/2 per mode there, and nowhere more (second law).
#[test]
fn isothermal_slab_over_a_reflector_is_an_enclosure() {
    let med = IonisedStub::new(1.5e13, true);
    // thick to X photons of 10 eV as well
    let (t, y) = (6e5, 5e4);
    // high-order elements overshoot where the field drops towards the surface; that must vanish with refinement
    for (ne, over) in [(28, 3e-3), (56, 1e-4)] {
    let mesh = Mesh::uniform(1e-7, y, ne);
    let th = isothermal(&mesh, t);
    let col = Column::new(&med, 1.4e14, &mesh, &th);
    for theta in [0.0f64, 0.9] {
        for e in [0.01, 0.05, 0.12] {
            let nu = e * KEV / H;
            let b2 = H * nu.powi(3) / (C * C) / (H * nu / (KB * t)).exp_m1();
            let lines = AnyLines::new(true, theta, 8, 4, false);
            let mut s = lines.system(&col, nu, Some(&Mirror), theta, MeshOptions::default());
            let (u, nq) = match &mut s {
                AnySystem::Aligned(s) => {
                    s.solve(1e-11);
                    (s.even_parity().to_vec(), s.n.nq)
                }
                AnySystem::Inclined(s) => {
                    s.solve(1e-11);
                    (s.even_parity().to_vec(), s.n.nq)
                }
            };
            let at = |q: usize| u.iter().skip(q).step_by(nq).flat_map(|v| v.0).map(|x| x / b2).collect::<Vec<f64>>();
            let err = at(nq - 1).iter().map(|x| (x - 1.0).abs()).fold(0.0, f64::max);
            let top = at(0).iter().copied().fold(0.0, f64::max);
            let max = (0..nq).flat_map(at).fold(0.0, f64::max);
            println!("{ne} elements, theta_Bn {theta}, E {e} keV: base u/(B/2) expected 1 for every line and mode, worst error {err:.1e}, tol 1e-6; top <= {top:.4}, largest anywhere - 1 = {:.1e}, tol {over:e}", max - 1.0);
            // at the top half of the directions is dark
            assert!(err < 1e-6 && max < 1.0 + over && top < 0.5 + over);
        }
    }
    }
}

/// A nearly normal field approaches the aligned solution, computed by a different quadrature and moment set.
#[test]
fn inclination_to_zero_recovers_axial_symmetry() {
    let med = IonisedStub::new(1.5e13, true);
    let run = |theta: f64| {
        let spec = ModelSpec { teff: 4e5, gravity: 1.4e14, theta_bn: theta, column: Extent::SemiInfinite };
        solve(&med, None, &spec, &SolverConfig { rings: 16, azimuths: 8, ..Default::default() }).unwrap()
    };
    let a = run(0.0);
    let mut last = f64::INFINITY;
    for theta in [0.1, 0.05, 0.025] {
        let b = run(theta);
        let dt = a.theta.iter().zip(&b.theta).skip(12).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
        let mut di = 0.0f64;
        for e in [0.03, 0.2, 0.5] {
            for mu in [0.3, 0.8] {
                let nu = e * KEV / H;
                // the beam tilts with the field: the mean over opposite azimuths removes the linear term
                let i0 = a.emergent(&med, None, nu, &[(mu, 0.0)]).unwrap()[0];
                let i = b.emergent(&med, None, nu, &[(mu, 0.0), (mu, PI), (mu, PI / 2.0)]).unwrap();
                for j in 0..2 {
                    di = di.max((0.5 * (i[0][j] + i[1][j]) - i0[j]).abs() / (i0[0] + i0[1])).max((i[2][j] - i0[j]).abs() / (i0[0] + i0[1]));
                }
            }
        }
        println!("theta_Bn {theta}: max |dlnT| (m > 1e-6) {dt:.1e}, azimuthal mean of I_j off by {di:.1e} against theta_Bn = 0");
        assert!(di < 0.3 * last, "intensity difference does not shrink with inclination");
        last = di;
    }
    assert!(last < 3e-3, "at 0.025 rad: {last:e}, tol 3e-3");
}

/// Rayleigh-Jeans end: absorption dominates and the emergent O intensity is int B/2 e^(-tau/mu) dtau/mu, integrated
/// here independently on the model's temperature profile. Wien end: d ln(F/nu^3)/dnu = -h/(k T*) with T* between
/// T_eff and the base temperature, rising with nu because harder photons come from deeper.
#[test]
fn rayleigh_jeans_and_wien_ends() {
    let med = IonisedStub::new(1.5e13, true);
    let spec = ModelSpec { teff: 4e5, gravity: 1.4e14, theta_bn: 0.5, column: Extent::SemiInfinite };
    let a = solve(&med, None, &spec, &SolverConfig::default()).unwrap();
    let (mu, phi) = (0.7f64, 0.5f64);
    let c = mu * 0.5f64.cos() + (1.0 - mu * mu).sqrt() * 0.5f64.sin() * phi.cos();
    let mut last = 0.0;
    for e in [3e-4, 1e-3, 3e-3] {
        let nu = e * KEV / H;
        let i = a.emergent(&med, None, nu, &[(mu, phi)]).unwrap()[0];
        let (mut tau, mut want) = (0.0, 0.0);
        let (l0, l1) = (a.m[0].ln(), 1e-1f64.ln());
        let np = 4000;
        for p in 0..np {
            let d = (l1 - l0) / np as f64;
            let x = l0 + (p as f64 + 0.5) * d;
            let t = a.mesh.interp(&a.theta, x).exp();
            let r = med.response(nu, med.density(1.4e14 * x.exp(), t), t);
            let v = ModeState::new(&r, &med.vacuum(), true).vectors(c, 0.0)[1];
            let dt = d * x.exp() / mu * (0..3).map(|k| v[k] * v[k] * r.abs[k]).sum::<f64>();
            let b2 = H * nu.powi(3) / (C * C) / (H * nu / (KB * t)).exp_m1();
            want += b2 * (-tau as f64).exp() * -(-dt).exp_m1();
            tau += dt;
        }
        let tb = 2.0 * i[1] * C * C / (2.0 * nu * nu * KB);
        println!("E {e:e} keV: I_O expected {want:.5e} (formal integral) computed {:.5e} err {:.1e} tol 2e-3; brightness temperature {tb:.3e} K", i[1], i[1] / want - 1.0);
        assert!((i[1] / want - 1.0).abs() < 2e-3);
        assert!(tau > 30.0);
        last = tb;
    }
    assert!(last < 4e5);
    let f = |e: f64| (a.flux(&med, None, e * KEV / H) / e.powi(3)).ln();
    let mut last = 0.0;
    for e in [0.5, 1.0, 2.0, 4.0, 8.0] {
        let t = -KEV / KB / ((f(e * 1.01) - f(e * 0.99)) / (0.02 * e));
        println!("E {e} keV: Wien temperature {t:.4e} K, required between T_eff 4e5 and the base {:.4e} K, rising", a.temperature.last().unwrap());
        assert!(t > spec.teff && t < *a.temperature.last().unwrap() && t > last);
        last = t;
    }
}
