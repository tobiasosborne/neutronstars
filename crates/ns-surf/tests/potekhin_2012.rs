//! Published fits of Potekhin et al. 2012 as a verification target of the
//! boundary solver. The fits never enter the pipeline.
use ns_surf::condensed::*;
use ns_surf::consts::*;
use ns_surf::surfaces::*;

/// rt.cond-fit-structure, -low-energy, -mid-energy, -high-energy, -line,
/// -fixed-ions. Energies in keV, B in G; cos_a of eq. 5.
fn fit(e: f64, b: f64, ions: Ions, mu: f64, th: f64, phi: f64) -> f64 {
    let rho = surface_density(b, 26.0, 55.845, 1.0);
    let s = CondensedSurface::new(b, 26.0, 55.845, rho, 1.0, 1.0, ions);
    let k = HBAR / (1e3 * EV);
    let (ece, epe) = (s.omega_ce * k, s.omega_pe * k);
    let eci = if ions == Ions::Free { s.omega_ci * k } else { 0.0 };
    let b13 = b / 1e13;
    let (sk, cb, sb) = ((1.0 - mu * mu).sqrt(), th.cos().abs(), th.sin());
    // incident and reflected directions against B
    let ai = (sb * sk * phi.cos() - th.cos() * mu).clamp(-1.0, 1.0).acos();
    let ar = (sb * sk * phi.cos() + th.cos() * mu).clamp(-1.0, 1.0).acos();
    let alpha = ai.min(std::f64::consts::PI - ai).min(ar.min(std::f64::consts::PI - ar));
    let et2 = epe * epe * (3.0 - 2.0 * mu);
    let ec_t = eci + et2 / ece;
    let ec = eci + epe * epe / ece;
    let jc_end = 0.5 + 0.05 / (1.0 + b13) * (1.0 + cb * sk) - 0.15 * (1.0 - cb) * alpha.sin();
    let jb = if ions == Ions::Free {
        let n0 = (1.0 + epe * epe / (2.0 * ece * eci)).sqrt();
        let j0 = 2.0 * n0 / (1.0 + n0).powi(2) * (1.0 + (cb - mu) / (2.0 * (1.0 + b13)));
        (e / ec_t).powf((jc_end / j0).ln() / (ec_t / eci).ln()) * jc_end
    } else {
        let p = 0.1 * (1.0 + sb) / (1.0 + b13);
        jc_end / (1.0 - p + p * (ec_t / e).powf(0.6))
    };
    if ions == Ions::Free && e < eci {
        // normal-incidence reflectivity of the two circular modes, no damping
        let r0 = |sign: f64| {
            let n2 = 1.0 - epe * epe / ((e + sign * ece) * (e - sign * eci));
            if n2 <= 0.0 { 1.0 } else { ((n2.sqrt() - 1.0) / (n2.sqrt() + 1.0)).powi(2) }
        };
        let j0 = 1.0 - 0.5 * (r0(1.0) + r0(-1.0));
        let j00 = 4.0 / (((ec / eci).sqrt() + 1.0) * ((eci / ec).sqrt() + 1.0));
        let a = (1.0 - cb) / (2.0 * (1.0 + b13).sqrt()) + (0.7 - 0.45 / j00) * sk.powi(4) * (1.0 - alpha.cos());
        let ja = (1.0 - a) * j0;
        if ja > jb {
            return ja;
        }
    }
    let jc = if e > ec_t { let n = (1.0 - et2 / (ece * (e - eci))).sqrt(); 4.0 * n / (1.0 + n).powi(2) } else { 0.0 };
    let wl = 0.8 * (ec_t / epe).powf(0.2) * (0.5 * alpha).sin().sqrt() * (1.0 + sb * sb);
    let el = epe * (1.0 + 1.2 * (1.0 - mu).powf(1.5)) * (1.0 - sb * sb / 3.0);
    let l = if wl > 0.0 && mu < 1.0 {
        let x = (e - el) / (2.0 * epe * wl) / (1.0 - mu);
        (0.17 * epe / ec / (1.0 + x.powi(4)) + 0.21 * (-(e / epe).powi(2)).exp()) * sk * sk * wl
    } else {
        0.0
    };
    jb * (1.0 - jc) + jc / (1.0 + l)
}

/// Closed-form limits in the three regimes where the published fit and the
/// solver part ways. `eps`, `g` without damping, field strong and E << E_ce.
#[test]
fn closed_forms_where_the_fit_fails() {
    let pi = std::f64::consts::PI;
    let j = |s: &CondensedSurface, e: f64, mu: f64, th: f64, phi: f64| emissivity_stokes(&s.reflect(kev_to_hz(e), mu, th, phi)).i;
    for b in [1e12, 1e13, 1e14] {
        let rho = surface_density(b, 26.0, 55.845, 1.0);
        let small = 1e9; // s^-1, the limit of no damping
        let fixed = CondensedSurface::new(b, 26.0, 55.845, rho, small, small, Ions::Fixed);
        let free = CondensedSurface::new(b, 26.0, 55.845, rho, small, small, Ions::Free);
        let w = |e: f64| 2.0 * pi * kev_to_hz(e);
        // 1. fixed ions, B and k along n: one circular mode enters, J = 2n/(1+n)^2
        let e = 1e-3;
        let n = (1.0 + fixed.omega_pe.powi(2) / (w(e) * (fixed.omega_ce - w(e)))).sqrt();
        let want = 2.0 * n / (1.0 + n).powi(2);
        let got = j(&fixed, e, 1.0, 0.0, 0.0);
        println!("B {b:.0e} fixed, normal, 1 eV: closed form {want:.5} solver {got:.5} published fit {:.5}", fit(e, b, Ions::Fixed, 1.0, 0.0, 0.0));
        assert!((got / want - 1.0).abs() < 1e-3);
        // 2. free ions, B along n, 80 deg, E << E_ci: gyration cancels, eps_perp
        // is real and eps_par -> -infinity, so a uniaxial Fresnel law holds
        let e = 1e-4 * free.omega_ci * HBAR / (1e3 * EV);
        let mu = 10f64.to_radians().sin();
        let ep = 1.0 + free.omega_pe.powi(2) / (free.omega_ce * free.omega_ci);
        let qs = (ep - 1.0 + mu * mu).sqrt();
        let (rs, rp) = ((mu - qs) / (mu + qs), (ep.sqrt() * mu - 1.0) / (ep.sqrt() * mu + 1.0));
        let want = 1.0 - 0.5 * (rs * rs + rp * rp);
        let got = j(&free, e, mu, 0.0, 0.0);
        println!("B {b:.0e} free, B normal, 80 deg, E -> 0: closed form {want:.5} solver {got:.5} published fit {:.5}", fit(e, b, Ions::Free, mu, 0.0, 0.0));
        assert!((got / want - 1.0).abs() < 3e-3);
        // 3. tangential field, k perpendicular to B, E_ci << E < E_C: E along B
        // meets eps_par < 0, E across B meets the Voigt index (eps^2 - g^2)/eps
        // < 0: total reflection
        let ec = (fixed.omega_pe.powi(2) / fixed.omega_ce) * HBAR / (1e3 * EV);
        let got = j(&fixed, 0.3 * ec, 0.7071, pi / 2.0, pi / 2.0);
        println!("B {b:.0e} fixed, tangential B, k across B, 0.3 E_C: closed form 0 solver {got:.1e} published fit {:.3}", fit(0.3 * ec, b, Ions::Fixed, 0.7071, pi / 2.0, pi / 2.0));
        assert!(got.abs() < 1e-3);
    }
}

#[test]
fn solver_against_the_published_fit() {
    println!("share of -3 < log10 E/keV < 1 in which the published fit is within 10 % of our solver");
    println!("expected: \"within 10%\" over more than 95 % for most geometries (rt.cond-fit-validity); up to 10 % of the range beyond 20 % for inclined fields");
    let pi = std::f64::consts::PI;
    let (mut good, mut total) = (0, 0);
    for b in [1e12, 1e13, 1e14] {
        let rho = surface_density(b, 26.0, 55.845, 1.0);
        let (par, perp) = damping_rates(b, 26.0, 55.845, rho, 1e6);
        for ions in [Ions::Free, Ions::Fixed] {
            let s = CondensedSurface::new(b, 26.0, 55.845, rho, par, perp, ions);
            for (th, mu, phi) in [(0.0, 1.0, 0.0), (0.0, 0.5, 0.0), (0.0, 0.17, 0.0), (pi / 4.0, 0.7071, pi / 4.0), (pi / 4.0, 0.7071, pi / 2.0), (pi / 4.0, 0.2588, pi / 2.0), (pi / 2.0, 0.7071, pi / 2.0), (pi / 2.0, 0.3, pi / 3.0)] {
                let n = 400;
                let (mut within, mut far, mut worst) = (0, 0, (0.0f64, 0.0));
                for i in 0..n {
                    let e = 10f64.powf(-3.0 + 4.0 * (i as f64 + 0.5) / n as f64);
                    // the fit is even in phi up to the reversal of B: average
                    let j = 0.5 * (emissivity_stokes(&s.reflect(kev_to_hz(e), mu, th, phi)).i + emissivity_stokes(&s.reflect(kev_to_hz(e), mu, th, -phi)).i);
                    let d = (fit(e, b, ions, mu, th, phi) / j - 1.0).abs();
                    within += (d < 0.1) as usize;
                    far += (d > 0.2) as usize;
                    if d > worst.0 { worst = (d, e); }
                }
                let share = within as f64 / n as f64;
                println!("B {b:.0e} {ions:?} theta_B {:3.0} theta_k {:3.0} phi {:3.0}: within 10 % {:5.1} %, beyond 20 % {:4.1} %, worst {:.2} at {:.3} keV", th.to_degrees(), mu.acos().to_degrees(), phi.to_degrees(), 100.0 * share, 100.0 * far as f64 / n as f64, worst.0, worst.1);
                // the fit's own validity claim, tested where it honours the
                // closed forms: free ions, theta_B <= 45, theta_k <= 60 degrees
                if ions == Ions::Free && th < 0.8 && mu > 0.49 {
                    total += 1;
                    good += (share > 0.95) as usize;
                }
            }
        }
    }
    println!("{good} of {total} free-ion geometries with theta_B <= 45, theta_k <= 60 deg agree within 10 % over more than 95 % of the range");
    assert!(good == total);
}
