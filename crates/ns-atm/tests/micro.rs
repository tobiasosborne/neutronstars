//! `IonisedMicro` against the finished opacities of `ns-micro` (independent assembly, same kernels).
use ns_atm::ionised::IonisedMicro;
use ns_atm::medium::{Medium, ModeState, Response};
use ns_micro::{Config, Matter, Micro, NonBorn};

const KEV_NU: f64 = 2.417989242e17;

#[test]
fn response_reproduces_ns_micro() {
    let mut worst = [0.0f64; 5];
    for b in [1e12, 1.5e13, 1e14] {
        let m = Micro::new(Config { b, matter: Matter::Ionised, non_born: NonBorn::default() }).unwrap();
        let med = IonisedMicro::new(b, true);
        for e in [2e-3, 0.02, 0.0946, 0.3, 1.0, 5.0] {
            let nu = e * KEV_NU;
            let line = m.line(nu).unwrap();
            for (rho, t) in [(1e-6, 7e4), (1e-2, 3e5), (3.0, 1.2e6), (300.0, 6e6)] {
                let p = m.point(rho, t).unwrap();
                let (s, r) = (line.slab(&p), med.response(nu, rho, t));
                // micro orders alpha = -1, 0, +1; the solver +1, -1, 0
                for (mine, theirs) in [(0, 2), (1, 0), (2, 1)] {
                    worst[0] = worst[0].max((r.abs[mine] / s.kappa_abs_a[theirs] - 1.0).abs());
                    worst[1] = worst[1].max((r.scat[mine] / s.sigma_sca[theirs] - 1.0).abs());
                }
                // Im(eta) = (c/w) rho kappa_0 of all extinction along B
                let im = 2.99792458e10 / (2.0 * std::f64::consts::PI * nu) * rho * (s.kappa_abs_a[1] + s.sigma_sca[1]);
                worst[4] = worst[4].max((r.eta_im / im - 1.0).abs());
                // The Hermitian tensor shows in the modes: |e_alpha|^2 at an angle away from both normal
                // directions. ns-micro leaves the damping out of the mode vectors.
                let r = Response { eta_im: 0.0, ..r };
                for c in [0.1, 0.6, 0.95] {
                    let o = line.eval(&p, c);
                    let ms = ModeState::new(&r, &med.vacuum(), true).vectors(c, 0.0);
                    for j in 0..2 {
                        for (mine, theirs) in [(0, 2), (1, 0), (2, 1)] {
                            let d = (ms[j][mine].powi(2) - o.e2[j][theirs]).abs();
                            worst[2] = worst[2].max(d);
                        }
                    }
                }
            }
        }
    }
    // rho(P, T) inverts micro's equation of state
    let med = IonisedMicro::new(1.5e13, true);
    for (rho, t) in [(1e-6, 7e4), (3.0, 1.2e6)] {
        let p = ns_micro::Eos::ionised(rho, t, 1.5e13).p.v;
        worst[3] = worst[3].max((med.density(p, t) / rho - 1.0).abs());
    }
    for (n, w, tol) in [("absorption", worst[0], 3e-6), ("scattering", worst[1], 3e-6), ("|e|^2", worst[2], 1e-6), ("Im eta", worst[4], 3e-6), ("rho(P,T)", worst[3], 1e-12)] {
        println!("{n}: expected ns-micro Line::eval, worst difference {w:.2e}, tol {tol:e}");
        assert!(w < tol, "{n} {w:e}");
    }
}

#[test]
fn cross_scattering_products_are_a_gram_matrix() {
    // s_ab = sum over electrons and protons of Re(f_a f_b*): positive semi-definite, and with one
    // dominant scatterer far from its resonances rank one.
    let med = IonisedMicro::new(1.5e13, true);
    for e in [2e-3, 0.05, 0.0946, 0.0947, 0.3, 5.0] {
        for (rho, t) in [(1e-8, 2e4), (1e-2, 3e5), (300.0, 6e6)] {
            let Response { scat: [a, b, c, ab, ac, bc], .. } = med.response(e * KEV_NU, rho, t);
            assert!(a > 0.0 && b > 0.0 && c > 0.0);
            for (x, y, xy) in [(a, b, ab), (a, c, ac), (b, c, bc)] {
                assert!(xy * xy <= x * y * (1.0 + 1e-12), "E {e} rho {rho}: {xy:e}^2 > {x:e} {y:e}");
            }
            // three real 4-vectors (Re, Im for two species) may be independent; the determinant is >= 0
            let det = a * (b * c - bc * bc) - ab * (ab * c - bc * ac) + ac * (ab * bc - b * ac);
            assert!(det >= -1e-12 * a * b * c, "E {e} rho {rho}: det {:e}", det / (a * b * c));
        }
    }
    let r = med.response(5.0 * KEV_NU, 1e-2, 3e5);
    assert!((r.scat[4].powi(2) / (r.scat[0] * r.scat[2]) - 1.0).abs() < 1e-3);
}

#[test]
fn collision_table_holds_outside_the_domain_of_ns_micro() {
    // T below 5e4 K: the exact kernels are used directly; compare the table with them.
    let b = 1.5e13;
    let m = Micro::new(Config { b, matter: Matter::Ionised, non_born: NonBorn::default() }).unwrap();
    let med = IonisedMicro::new(b, true);
    let mut worst = 0.0f64;
    for e in [2e-3, 0.0946, 0.4, 3.0] {
        for t in [5.3e3, 1.1e4, 2.9e4, 4.7e4, 9e5, 1.7e7] {
            let nu = e * KEV_NU;
            let want = m.collision_rate_exact(nu, t, t * 1.5);
            let got = med.collision_rate(nu, t);
            for k in 0..2 {
                worst = worst.max((got[k] / want[k] - 1.0).abs());
            }
        }
    }
    println!("nu_ei/n_e: expected exact kernel, worst relative difference {worst:.2e}, tol 1e-5");
    assert!(worst < 1e-5);
}

#[test]
fn field_free_absorption_is_kramers_times_gaunt() {
    // kappa_ff = 4 e^6/(3 m c h) sqrt(2 pi/(3 m k T)) n_e n_p/(rho nu^3) (1 - e^-u) g: the CGS form with
    // the coefficient 3.692e8 of refs/haakonsen_2012_mcphac; here against the stub's Kramers constant,
    // whose Coulomb logarithm is (pi/sqrt 3) g_Born, in the Born limit (hot gas).
    use ns_atm::medium::IonisedStub;
    let (m, s) = (IonisedMicro::new(0.0, false), IonisedStub::new(0.0, false));
    for (e, t) in [(0.1, 2e7), (1.0, 3e7), (3.0, 5e7)] {
        let u: f64 = e * 1.602176634e-9 / (1.380649e-16 * t);
        let g2 = 157887.5 / t;
        let ratio = ns_micro::gaunt::gaunt_thermal(u, g2) / ns_micro::gaunt::gaunt_thermal_born(u);
        // same mass density: the stub counts n = rho/m_p, micro rho/(m_p + m_e)
        let n = (1.0f64 + 5.446170214e-4).powi(-2);
        let (a, b) = (m.response(e * KEV_NU, 1.0, t).abs[2], s.response(e * KEV_NU, 1.0, t).abs[2]);
        let got = a / b / n / ratio;
        println!("E {e} keV, T {t:e}: kappa(micro)/kappa(stub), Gaunt ratio removed: expected 1 +- reduced-mass 1.1e-3, got {got:.6}");
        assert!((got - 1.0).abs() < 2e-3);
    }
}

#[test]
fn rate_cache_round_trips_and_refuses_foreign_tables() {
    let dir = std::env::temp_dir().join(format!("ns-atm-cache-test-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let f = dir.join("rates.bin");
    let a = IonisedMicro::new(1.5e13, true);
    let nus = [0.02 * KEV_NU, 0.3 * KEV_NU, 2.0 * KEV_NU];
    let want: Vec<[f64; 2]> = nus.iter().flat_map(|&nu| [2e4, 7e5].map(|t| a.collision_rate(nu, t))).collect();
    a.save(&f).unwrap();
    let b = IonisedMicro::new(1.5e13, true);
    let n = b.load(&f).unwrap();
    assert_eq!((n, b.tabulated()), (6, 3));
    let got: Vec<[f64; 2]> = nus.iter().flat_map(|&nu| [2e4, 7e5].map(|t| b.collision_rate(nu, t))).collect();
    assert_eq!(want, got, "bitwise");
    // another field, a damaged file: refused, not used
    assert!(IonisedMicro::new(1.6e13, true).load(&f).unwrap_err().to_string().contains("field"));
    let mut raw = std::fs::read(&f).unwrap();
    let k = raw.len() - 20;
    raw[k] ^= 0x40;
    std::fs::write(&f, &raw).unwrap();
    assert!(IonisedMicro::new(1.5e13, true).load(&f).unwrap_err().to_string().contains("checksum"));
    std::fs::remove_dir_all(&dir).unwrap();
}
