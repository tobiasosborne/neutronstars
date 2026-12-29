//! The condensed-surface boundary kernel against an independent 40-digit
//! oracle, analytic limits and the values printed in the papers.
use ns_surf::condensed::*;
use ns_surf::consts::*;
use ns_surf::cplx::*;
use proptest::prelude::*;

fn check(name: &str, want: f64, got: f64, tol: f64, source: &str) {
    println!("{name}: expected {want:.10} [{source}] computed {got:.10} error {:.2e} tolerance {tol:.1e}", got - want);
    assert!((got - want).abs() <= tol, "{name}: {got} vs {want}");
}
fn emissivity(r: &M2) -> f64 {
    emissivity_stokes(r).i
}

#[test]
fn matches_the_independent_mpmath_oracle() {
    let text = include_str!("data/condensed_oracle.csv");
    let (mut worst, mut n) = (0.0f64, 0);
    for line in text.lines().skip(1) {
        let v: Vec<f64> = line.split(',').map(|x| x.parse().unwrap()).collect();
        let d = Dielectric { plus: c(v[0], v[1]), minus: c(v[2], v[3]), par: c(v[4], v[5]) };
        let r = reflect_tensor(&d, v[6], field_in_wave_frame(v[7], v[8]));
        for i in 0..2 {
            for j in 0..2 {
                let k = 9 + 4 * i + 2 * j;
                worst = worst.max((r[i][j] - c(v[k], v[k + 1])).abs());
            }
        }
        n += 1;
    }
    println!("oracle: {n} cases, max |r - r_mpmath| = {worst:.2e}, tolerance 1e-10");
    assert!(n == 120 && worst < 1e-10);
}

#[test]
fn isotropic_dielectric_gives_the_scalar_fresnel_law() {
    // eps = 4, normal incidence: J = 4 n/(1+n)^2 = 8/9. The mode pair is degenerate here.
    let e = c(4.0, 1e-13);
    let d = Dielectric { plus: e, minus: e, par: e };
    let r = reflect_tensor(&d, 1.0, [0.3, 0.4, (0.75f64).sqrt()]);
    check("J(eps=4, normal)", 8.0 / 9.0, emissivity(&r), 1e-12, "Fresnel");
    // oblique: textbook r_s, r_p
    for mu in [0.05f64, 0.3, 0.7, 0.95] {
        let r = reflect_tensor(&d, mu, [0.0, 0.0, 1.0]);
        let ct = (1.0 - (1.0 - mu * mu) / 4.0).sqrt();
        let rs = (mu - 2.0 * ct) / (mu + 2.0 * ct);
        let rp = (2.0 * mu - ct) / (2.0 * mu + ct);
        check("|r_s|^2", rs * rs, r[0][0].norm2(), 1e-12, "Fresnel");
        check("|r_p|^2", rp * rp, r[1][1].norm2(), 1e-12, "Fresnel");
        assert!(r[0][1].abs() < 1e-12 && r[1][0].abs() < 1e-12);
    }
}

#[test]
fn perfect_conductor_reflects_everything() {
    // Skin-effect limit: 1 - |r_s|^2 -> 4 mu Re(1/n), 1 - |r_p|^2 -> 4 Re(1/n)/mu.
    let e = c(-1e12, 1e12);
    let d = Dielectric { plus: e, minus: e, par: e };
    let mu = 0.6;
    let y = e.sqrt().inv().re;
    let r = reflect_tensor(&d, mu, [0.6, 0.0, 0.8]);
    check("1-R_s", 4.0 * mu * y, 1.0 - r[0][0].norm2(), 1e-11, "Leontovich");
    check("1-R_p", 4.0 * y / mu, 1.0 - r[1][1].norm2(), 1e-11, "Leontovich");
}

fn iron(b: f64, eta: f64, nu_kev: f64, ions: Ions) -> CondensedSurface {
    let nu = nu_kev * 1e3 * EV / HBAR;
    CondensedSurface::new(b, 26.0, 56.0, surface_density(b, 26.0, 56.0, eta), nu, nu, ions)
}

#[test]
fn normal_incidence_reduces_to_the_two_circular_indices() {
    for ions in [Ions::Free, Ions::Fixed] {
        for e_kev in [0.002, 0.008, 0.1, 0.5, 1.0, 5.0] {
            let s = iron(1.5e13, 0.55, 1e-4, ions);
            let d = s.dielectric(kev_to_hz(e_kev));
            let rf = |n2: C| {
                let n = n2.sqrt();
                ((n - ONE) / (n + ONE)).norm2()
            };
            let want = 1.0 - 0.5 * (rf(d.plus) + rf(d.minus));
            let got = emissivity(&s.reflect(kev_to_hz(e_kev), 1.0, 0.0, 0.0));
            check(&format!("J_normal {ions:?} {e_kev} keV"), want, got, 1e-11, "vA05 eq. 16");
            // The eigenwave of eps + g has E_y = -i E_x, so with s = y, p = x it
            // has C_sp = -i |E_p|^2 and V = -2 Im C_sp = +I: V is the difference
            // of the two circular emissivities, and there is no linear part.
            let st = emissivity_stokes(&s.reflect(kev_to_hz(e_kev), 1.0, 0.0, 0.0));
            check(&format!("V_normal {ions:?} {e_kev} keV"), 0.5 * (rf(d.minus) - rf(d.plus)), st.v, 1e-11, "circular eigenwaves");
            assert!(st.q.abs() < 1e-12 && st.u.abs() < 1e-12, "linear polarisation along the axis: {st:?}");
        }
    }
}

#[test]
fn free_and_fixed_ions_differ_by_the_printed_factor_in_the_optical() {
    let nu = kev_to_hz(0.002);
    let j = |i| emissivity(&iron(1.5e13, 0.55, 1e-6, i).reflect(nu, 1.0, 0.0, 0.0));
    let (free, fixed) = (j(Ions::Free), j(Ions::Fixed));
    // the note used eta_rho with Potekhin's coefficient 8.9e3; ours is computed, 0.07 % away
    check("J_free(2 eV)", 0.882649, free, 1e-3, "analysis note 3.3");
    check("J_fixed(2 eV)", 0.189681, fixed, 1e-3, "analysis note 3.3");
}

#[test]
fn published_targets_of_van_adelsberg_2005() {
    let b = 1e13;
    let s = iron(b, 1.0, 1e-7, Ions::Free);
    let kev = HBAR / (1e3 * EV);
    check("E_pe(Fe, 1e13 G)/keV", 10.8 * 26f64.powf(0.2) * 0.1f64.powf(0.6), s.omega_pe * kev, 0.03, "vA05 eq. 4c");
    check("E_Bi/keV", 0.635 * 0.1 * 26.0 / 56.0, s.omega_ci * kev, 1e-4, "vA05 eq. 4b");
    // "with J -> 0.5 as the energy nears E_C": the cutoff (E + E_ce)(E - E_ci) = E_pe^2
    let (we, wi, wp) = (s.omega_ce, s.omega_ci, s.omega_pe);
    let cut = 0.5 * ((wi - we) + ((we - wi).powi(2) + 4.0 * (we * wi + wp * wp)).sqrt());
    let f = |w: f64| w / (2.0 * std::f64::consts::PI);
    check("J at E_C, normal", 0.5, emissivity(&s.reflect(f(cut * (1.0 - 1e-6)), 1.0, 0.0, 0.0)), 0.02, "vA05 p. 6");
    let th = std::f64::consts::FRAC_PI_3;
    check("J just above E_pe, 60 deg", 0.5, emissivity(&s.reflect(f(wp * (1.0 + 1e-6)), th.cos(), 0.0, 0.0)), 0.005, "vA05 p. 6");
}

#[test]
fn field_free_limit_is_the_drude_metal() {
    let s = iron(1e13, 1.0, 0.01, Ions::Fixed);
    let s0 = CondensedSurface { omega_ce: s.omega_ce * 1e-14, omega_ci: 0.0, ..s };
    let (nu, mu) = (kev_to_hz(7.0), 0.5f64);
    let e = s0.dielectric(nu).par;
    let ct = (e - c(1.0 - mu * mu, 0.0)).sqrt();
    let rs = (c(mu, 0.0) - ct) / (c(mu, 0.0) + ct);
    let rp = (e.scale(mu) - ct) / (e.scale(mu) + ct);
    let want = 1.0 - 0.5 * (rs.norm2() + rp.norm2());
    check("J(B->0, 7 keV)", want, emissivity(&s0.reflect(nu, mu, 1.1, 0.7)), 1e-9, "Drude + Fresnel");
}

#[test]
fn ion_sphere_density_reproduces_both_printed_coefficients() {
    let rho = ion_sphere_density(1e13, 26.0, 56.0) / (56.0 * 26f64.powf(-0.6));
    check("rho_s coefficient", 8.9e3, rho, 60.0, "rt.cond-surface-density, Potekhin 2012 eq. 2");
    let rho = ion_sphere_density(1e12, 1.0, 1.0);
    check("rho_s(B12=1, H)", 560.0, rho, 5.0, "vA05 eq. 1");
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(3000))]
    #[test]
    fn emission_is_physical_and_reciprocal(
        lb in 11.5f64..14.5, le in -3.0f64..1.0, eta in 0.3f64..1.2, lnu in -5.0f64..0.0,
        mu in 0.005f64..0.999, tb in 0.0f64..3.14159, ph in 0.0f64..6.2831, free in any::<bool>()
    ) {
        let s = iron(10f64.powf(lb), eta, 10f64.powf(lnu), if free { Ions::Free } else { Ions::Fixed });
        let nu = kev_to_hz(10f64.powf(le));
        let r = s.reflect(nu, mu, tb, ph);
        let e = emissivity_stokes(&r);
        prop_assert!(e.i > -1e-10 && e.i <= 1.0 + 1e-10, "J = {}", e.i);
        // 1 - r r^+ is positive semidefinite: polarised part <= total
        prop_assert!((e.q*e.q + e.u*e.u + e.v*e.v).sqrt() <= e.i + 1e-9, "{e:?}");
        // Onsager: reverse the ray and the field; r_ab -> +- r_ba, sign from the basis flip
        let back = reflect_tensor(&s.dielectric(nu), mu, {
            let b = field_in_wave_frame(tb, ph);
            [b[0], b[1], -b[2]] // -b seen from the wave frame turned by pi about n
        });
        // In the reversed frame s' = -s, p_in' = -p_out and p_out' = -p_in: every
        // basis vector flips, so r'_ab = +r_ba.
        for i in 0..2 { for j in 0..2 {
            let d = (back[i][j] - r[j][i]).abs();
            prop_assert!(d < 1e-8, "reciprocity {i}{j}: {:?} vs {:?}", back[i][j], r[j][i]);
        }}
    }
}

#[test]
fn mode_reflectivities_conserve_energy_and_match_the_stokes_emissivity() {
    use ns_surf::condensed::*;
    // 1. the sum over modes is basis independent; 2. Q in the mode basis equals
    // the Stokes emissivity rotated to the projected field; 3. a conductor
    // without field structure keeps X in X when B is normal.
    let mut worst = 0.0f64;
    for ions in [Ions::Free, Ions::Fixed] {
        let c = CondensedSurface::new(1e13, 26.0, 55.845, 7e4, 4e17, 2e18, ions);
        for (e, mu, th, ph) in [(0.003, 0.4, 0.8, 1.0), (0.07, 0.8, 1.3, 2.5), (0.4, 0.15, 0.2, 4.0), (1.2, 0.95, 1.5, 0.1)] {
            let r = c.reflect(kev_to_hz(e), mu, th, ph);
            let m = mode_reflectivity(&r, mu, th, ph);
            let j = emissivity_stokes(&r);
            let em = [0.5 * (1.0 - m[0][0] - m[0][1]), 0.5 * (1.0 - m[1][0] - m[1][1])];
            // projection of B on the sky of the outgoing ray, in (s, p)
            let b = field_in_wave_frame(th, ph);
            let sn = (1.0 - mu * mu).sqrt();
            let (bs, bp) = (b[1], b[0] * mu - b[2] * sn);
            let chi = bp.atan2(bs);
            let q = j.q * (2.0 * chi).cos() + j.u * (2.0 * chi).sin();
            worst = worst.max((em[0] + em[1] - j.i).abs()).max((em[1] - em[0] - q).abs());
        }
    }
    println!("mode emissivities against Stokes I and Q about the projected field: worst {worst:.1e} tol 1e-12");
    assert!(worst < 1e-12);
    let c = CondensedSurface::new(1e13, 26.0, 55.845, 7e4, 4e17, 2e18, Ions::Fixed);
    let r = c.reflect(kev_to_hz(0.002), 0.5, 0.0, 0.0);
    let m = mode_reflectivity(&r, 0.5, 0.0, 0.0);
    println!("B along n: R_XX = |r_ss|^2 {:.6} {:.6}, R_OO = |r_pp|^2 {:.6} {:.6}", m[0][0], r[0][0].norm2(), m[1][1], r[1][1].norm2());
    assert!((m[0][0] - r[0][0].norm2()).abs() < 1e-14 && (m[1][1] - r[1][1].norm2()).abs() < 1e-14);
}

#[test]
fn infinitely_heavy_free_ions_are_fixed_ions() {
    // same electron density, ion mass times 1e9: component by component, so that
    // the sense of rotation of the electrons is the same in both limits
    let free = CondensedSurface::new(1e13, 26.0, 55.845e9, 7e4 * 1e9, 4e17, 2e18, Ions::Free);
    let fixed = CondensedSurface::new(1e13, 26.0, 55.845, 7e4, 4e17, 2e18, Ions::Fixed);
    for e in [0.002, 0.03, 0.6] {
        let (a, b) = (free.dielectric(kev_to_hz(e)), fixed.dielectric(kev_to_hz(e)));
        for (name, x, y) in [("plus", a.plus, b.plus), ("minus", a.minus, b.minus), ("par", a.par, b.par)] {
            let d = (x - y).abs() / y.abs();
            println!("{e} keV, {name}: relative difference {d:.1e}, tolerance 1e-5");
            assert!(d < 1e-5);
        }
        // electrons turn one way: the two circular components differ
        assert!((b.plus - b.minus).abs() > 1e-3 * b.plus.abs());
    }
}

#[test]
fn modes_along_the_field_are_degenerate_but_defined() {
    // k, n and B parallel: no projected field, any basis will do; the sum over
    // incident modes must still be the reflectivity
    let c = CondensedSurface::new(1e13, 26.0, 55.845, 7e4, 4e17, 2e18, Ions::Free);
    let r = c.reflect(kev_to_hz(0.05), 1.0, 0.0, 0.0);
    let m = mode_reflectivity(&r, 1.0, 0.0, 0.0);
    let (got, want) = (0.5 * m.iter().flatten().sum::<f64>(), 1.0 - emissivity(&r));
    println!("k along B along n: mean reflectivity expected {want:.12} [Stokes emissivity], computed {got:.12}, tol 1e-12");
    assert!((got - want).abs() < 1e-12);
}
