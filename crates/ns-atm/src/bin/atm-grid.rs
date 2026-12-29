//! Build the grid of atmospheres, compress it and measure its errors. Usage: atm-grid out=DIR key=value ...
//! kind=semi (default) or black (finite columns over a black base); label=TEXT
//! teff=lo,hi,n  b=lo,hi,n  theta=n  g=lo,hi,n  column=lo,hi,n (g/cm^2)
//! tol = tolerance of the reduced basis; check = number of held-out models of the certificate
//! OUT/raw holds one table per model: an interrupted build continues there. OUT/rates holds the collision rates.
use ns_atm::grid::*;
use ns_atm::ionised::{IonisedMicro, Rates};
use ns_atm::medium::Medium;
use ns_atm::patch::Layout;
use ns_atm::solver::SolverConfig;
use ns_atm::transfer::{BlackBase, LowerBoundary};
use std::collections::HashMap;
use std::path::Path;
use std::sync::Arc;

fn main() {
    let a: HashMap<String, String> = std::env::args()
        .skip(1)
        .map(|s| s.split_once('=').map(|(k, v)| (k.to_string(), v.to_string())).unwrap_or_else(|| panic!("expected key=value, got {s}")))
        .collect();
    let known = ["out", "kind", "teff", "b", "theta", "g", "column", "tol", "check"];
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
    let rates = out.join("rates");
    std::fs::create_dir_all(&rates).unwrap();
    let raw = out.join("raw");
    std::fs::create_dir_all(&raw).unwrap();
    let make = |b: f64| -> Arc<IonisedMicro> {
        let m = IonisedMicro::with_rates(b, true, Rates::Exact);
        let f = rates.join(format!("{:016x}.bin", b.to_bits()));
        if f.exists() {
            m.load(&f).unwrap_or_else(|e| panic!("{e}"));
        }
        Arc::new(m)
    };
    let media = std::sync::Mutex::new(vec![]);
    let medium = |b: f64| -> Box<dyn Medium> {
        let m = make(b);
        media.lock().unwrap().push((b, m.clone()));
        Box::new(m)
    };
    let black = |_: f64| -> Box<dyn LowerBoundary> { Box::new(BlackBase) };
    let base: Option<&dyn Fn(f64) -> Box<dyn LowerBoundary>> = finite.then_some(&black);
    let keep_rates = || {
        for (b, m) in media.lock().unwrap().drain(..) {
            m.save(&rates.join(format!("{:016x}.bin", b.to_bits()))).unwrap();
        }
    };
    let label = format!("{}; {}", IonisedMicro::with_rates(1.5e13, true, Rates::Exact).label(), if finite { "finite column over a black base" } else { "semi-infinite" });
    let build = Build { axes, layout: Layout::default(), config: SolverConfig::default(), label };
    let start = std::time::Instant::now();
    println!("{} models: {:?}", build.axes.count(), build.axes);
    let tables = build.compute(&medium, base, Some(&raw)).unwrap_or_else(|e| panic!("{e:?}"));
    keep_rates();
    println!("models done after {:.0} s", start.elapsed().as_secs_f64());
    let mut grid = AtmGrid::compress(&build, &tables, get("tol", "1e-2").parse().expect("tol"));
    println!("{} basis tables for {} models, truncation {:.1e}, {:.0} s", grid.rank(), tables.len(), grid.truncation(), start.elapsed().as_secs_f64());
    drop(tables);
    let text = build.certificate(&grid, &medium, base, get("check", "12").parse().expect("check")).unwrap_or_else(|e| panic!("{e:?}"));
    keep_rates();
    println!("{text}");
    grid.certify(text);
    let file = out.join(if finite { "atm-black.grid" } else { "atm-semi.grid" });
    grid.save(&file).unwrap();
    println!("{} written, {:.0} s", file.display(), start.elapsed().as_secs_f64());
}
