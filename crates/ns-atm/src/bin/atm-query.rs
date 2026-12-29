//! Read a grid of atmospheres. Usage: atm-query FILE [teff b theta(deg) g [column]] [profile | flux | beam=E_keV]
//! Without a model: label, axes and certificate. profile: column mass (g/cm^2), T (K). flux: photon energy (keV),
//! F_X, F_O (erg s^-1 cm^-2 Hz^-1) over a black base. beam: mu, then I_X and I_O at phi = 0, 90, 180 deg.
use ns_atm::consts::*;
use ns_atm::grid::*;
use ns_atm::quad::gauss_legendre;
use ns_atm::solver::Extent;
use std::f64::consts::PI;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let grid = AtmGrid::load(std::path::Path::new(a.first().expect("FILE"))).unwrap_or_else(|e| panic!("{e}"));
    let x: Vec<f64> = a[1..].iter().map_while(|s| s.parse().ok()).collect();
    if x.is_empty() {
        println!("{}\n{} basis tables, truncation {:.1e}\n{:#?}\n{}", grid.label(), grid.rank(), grid.truncation(), grid.axes, grid.certificate());
        return;
    }
    assert!(x.len() == 4 || x.len() == 5, "a model is teff b theta(deg) g [column]");
    let p = ModelPoint { teff: x[0], b: x[1], theta_bn: x[2].to_radians(), gravity: x[3], column: x.get(4).map_or(Extent::SemiInfinite, |y| Extent::Finite(*y)) };
    let patch = grid.bind(&p).unwrap_or_else(|e| panic!("{e}"));
    let get = |e: f64, mu: f64, phi: f64| patch.intensity(e * KEV / H, mu, phi).unwrap_or_else(|e| panic!("{e}"));
    match a.get(1 + x.len()).map_or("profile", |s| s.as_str()) {
        "profile" => grid.profile(&p).unwrap().iter().for_each(|(m, t)| println!("{m:.5e} {t:.5e}")),
        "flux" => {
            let (mu, w) = gauss_legendre(16, 0.0, 1.0);
            for k in 0..=120 {
                let e = (5e-4 * 4e4f64.powf(k as f64 / 120.0)).clamp(5.0001e-4, 19.999);
                let mut f = [0.0; 2];
                for (m, w) in mu.iter().zip(&w) {
                    for n in 0..32 {
                        let i = get(e, *m, 2.0 * PI * (n as f64 + 0.5) / 32.0);
                        (0..2).for_each(|j| f[j] += 2.0 * PI / 32.0 * w * m * i[j]);
                    }
                }
                println!("{e:.5e} {:.5e} {:.5e}", f[0], f[1]);
            }
        }
        s => {
            let e: f64 = s.strip_prefix("beam=").and_then(|e| e.parse().ok()).unwrap_or_else(|| panic!("unknown request {s}"));
            for k in 0..=100 {
                let mu = (k as f64 / 100.0).max(1e-3);
                let i = [0.0, 0.5 * PI, PI].map(|phi| get(e, mu, phi));
                println!("{mu:.4} {:.5e} {:.5e} {:.5e} {:.5e} {:.5e} {:.5e}", i[0][0], i[0][1], i[1][0], i[1][1], i[2][0], i[2][1]);
            }
        }
    }
}
