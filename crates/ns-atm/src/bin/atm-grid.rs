//! Build the grid of atmospheres, compress it and measure its errors. Usage: atm-grid out=DIR key=value ...
//! kind=semi (default) or black (finite columns over a black base); label=TEXT
//! teff=lo,hi,n  b=lo,hi,n  theta=n  g=lo,hi,n  column=lo,hi,n (g/cm^2)
//! accept = error of flux and heating at which a model that stalls above 1e-5 is taken all the same (it is listed)
//! tol = tolerance of the reduced basis; check = number of held-out models of the certificate
//! OUT/raw holds one table per model: an interrupted build continues there, and a finer grid takes over the nodes it
//! shares with a coarser one. OUT/rates.bin holds the collision rates. n = 1 with lo = hi fixes a parameter.
use ns_atm::grid::*;
use ns_atm::ionised::{CoulombTable, IonisedMicro, Rates};
use ns_atm::medium::Medium;
use ns_atm::patch::Layout;
use ns_atm::solver::SolverConfig;
use ns_atm::transfer::{BlackBase, LowerBoundary};
use std::collections::HashMap;
use std::path::Path;

fn main() {
    let a: HashMap<String, String> = std::env::args()
        .skip(1)
        .map(|s| s.split_once('=').map(|(k, v)| (k.to_string(), v.to_string())).unwrap_or_else(|| panic!("expected key=value, got {s}")))
        .collect();
    let known = ["out", "kind", "teff", "b", "theta", "g", "column", "tol", "check", "accept"];
    for k in a.keys() {
        assert!(known.contains(&k.as_str()), "unknown key {k}");
    }
    let get = |k: &str, d: &str| a.get(k).cloned().unwrap_or(d.to_string());
    let axis = |k: &str, d: &str| {
        let v: Vec<f64> = get(k, d).split(',').map(|x| x.parse().unwrap_or_else(|_| panic!("{k}: bad number {x}"))).collect();
        assert!(v.len() == 3 && v[2].fract() == 0.0, "{k}=lo,hi,n");
        Axis::log(v[0], v[1], v[2] as usize)
    };
    let out = get("out", "");
    assert!(!out.is_empty(), "out=DIR is needed");
    let out = Path::new(&out);
    let finite = match get("kind", "semi").as_str() {
        "semi" => false,
        "black" => true,
        k => panic!("kind={k}"),
    };
    let axes = Axes {
        teff: axis("teff", "1e5,1.2e6,9"),
        b: axis("b", "3e12,1e14,7"),
        theta: get("theta", "5").parse().expect("theta=n"),
        gravity: axis("g", "6e13,6e14,3"),
        column: finite.then(|| axis("column", "1e-2,30,7")),
    };
    let raw = out.join("raw");
    std::fs::create_dir_all(&raw).unwrap();
    // one table of collision rates serves every field
    let (table, rates) = (CoulombTable::shared(Rates::Exact), out.join("rates.bin"));
    if rates.exists() {
        table.load(&rates).unwrap_or_else(|e| panic!("{e}"));
    }
    let medium = |b: f64| -> Box<dyn Medium> {
        table.save(&rates).unwrap();
        Box::new(IonisedMicro::new(b, true))
    };
    let black = |_: f64| -> Box<dyn LowerBoundary> { Box::new(BlackBase) };
    let base: Option<&dyn Fn(f64) -> Box<dyn LowerBoundary>> = finite.then_some(&black);
    let label = format!("{}; {}", IonisedMicro::new(1.5e13, true).label(), if finite { "finite column over a black base" } else { "semi-infinite" });
    let build = Build { axes, layout: Layout::default(), config: SolverConfig { tol: 1e-5, accept: get("accept", "3e-3").parse().expect("accept"), ..Default::default() }, label };
    let start = std::time::Instant::now();
    println!("{} models: {:?}", build.axes.count(), build.axes);
    let tables = build.compute(&medium, base, Some(&raw)).unwrap_or_else(|e| panic!("{e:?}"));
    table.save(&rates).unwrap();
    println!("models done after {:.0} s", start.elapsed().as_secs_f64());
    let mut grid = AtmGrid::compress(&build, tables, get("tol", "1e-2").parse().expect("tol"));
    println!("{} basis tables for {} models, truncation {:.1e}, {:.0} s", grid.rank(), build.axes.count(), grid.truncation(), start.elapsed().as_secs_f64());
    let text = build.certificate(&grid, &medium, base, get("check", "12").parse().expect("check")).unwrap_or_else(|e| panic!("{e:?}"));
    table.save(&rates).unwrap();
    println!("{text}");
    grid.certify(text);
    let file = out.join(if finite { "atm-black.grid" } else { "atm-semi.grid" });
    grid.save(&file).unwrap();
    println!("{} written, {:.0} s", file.display(), start.elapsed().as_secs_f64());
}
