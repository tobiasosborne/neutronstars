use ns_atm::ionised::IonisedMicro;
use ns_atm::solver::*;
use ns_surf::atmos::*;
use ns_surf::condensed::Ions;
use ns_surf::surfaces::Condensed;
fn main() {
    let b = 1.688e13;
    let med = IonisedMicro::new(b, true);
    let iron = CondensedBase::new(&Condensed::iron(Ions::Free, 1.0), b);
    for (el, ri, tol, pan) in [(20, 6, 3e-4, 4.0), (16, 6, 1e-3, 4.0), (16, 4, 1e-3, 3.0)] {
        for warm_on in [true, false] {
            let mut start: Option<(Vec<f64>, f64)> = None;
            for i in 0..6 {
                let teff = 1.25e5 * 1.57f64.powi(i);
                let spec = ModelSpec { teff, gravity: TABLE_G, theta_bn: 0.785, column: Extent::Finite(10.0) };
                let cfg = SolverConfig { tol, elements: el, rings: ri, nu_panels: pan, parallel: false, ..Default::default() };
                let t0 = std::time::Instant::now();
                let warm = if warm_on { start.as_ref().map(|(th, t)| th.iter().map(|x| x + (teff / t).ln()).collect::<Vec<_>>()) } else { None };
                let w = warm.map(|w| solve_from(&med, Some(&iron), &spec, &SolverConfig { max_newton: 12, ..cfg.clone() }, Some(&w)));
                let ok = w.as_ref().map(|w| w.is_ok());
                let tw = t0.elapsed().as_secs_f64();
                let a = w.and_then(|w| w.ok()).unwrap_or_else(|| solve(&med, Some(&iron), &spec, &cfg).unwrap());
                let ts = t0.elapsed().as_secs_f64();
                let f = a.flux(&med, Some(&iron), ns_surf::consts::kev_to_hz(0.004));
                let g = a.flux(&med, Some(&iron), ns_surf::consts::kev_to_hz(0.4));
                println!("el {el} rings {ri} tol {tol} T {teff:.3e}: warm {ok:?} {tw:.2} s, total {ts:.2} s, newton {} coarse {} refinements {} freq {} lines {} | F(4 eV) {f:.4e} F(0.4 keV) {g:.4e} T_base {:.4e}", a.report.history.len(), a.report.coarse_history.len(), a.report.refinements, a.report.frequencies, a.report.lines, a.temperature.last().unwrap());
                start = Some((a.theta.clone(), teff));
            }
        }
    }
}
