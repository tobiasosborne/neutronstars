//! How many nodes does one axis of the grid need? Takes the tables of a line of models from a store (solving what
//! is missing), drops every other node, and prints the error of the interpolant at the dropped ones, for every
//! nested subset. Usage: axis_study STORE teff|b|g|column lo hi n [kind=black]; the other axes sit at the centre of
//! the production grid. `dump=FILE` writes the tables: f32 [node][theta][cell][6 lanes], then [node][theta][depth].
use ns_atm::consts::*;
use ns_atm::grid::*;
use ns_atm::ionised::{CoulombTable, IonisedMicro, Rates};
use ns_atm::medium::Medium;
use ns_atm::patch::*;
use ns_atm::solver::*;
use ns_atm::transfer::{BlackBase, LowerBoundary};

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let num = |i: usize| -> f64 { a[i].parse().unwrap_or_else(|_| panic!("bad number {}", a[i])) };
    let (store, name) = (std::path::PathBuf::from(&a[0]), a[1].as_str());
    let line = Axis::log(num(2), num(3), a[4].parse().unwrap());
    let finite = a.iter().any(|s| s == "kind=black");
    let mid = |lo: f64, hi: f64| { let x = Axis::log(lo, hi, 3).nodes[1]; Axis::log(x, x, 1) };
    let pick = |n: &str, lo: f64, hi: f64| if n == name { line.clone() } else { mid(lo, hi) };
    let axes = Axes { teff: pick("teff", 1e5, 1.2e6), b: pick("b", 3e12, 1e14), theta: 5, gravity: pick("g", 6e13, 6e14), column: finite.then(|| pick("column", 1e-2, 30.0)) };
    let n = line.nodes.len();
    assert_eq!(axes.count(), 5 * n, "axis {name}");
    let layout = Layout::default();
    let label = format!("{}; {}", IonisedMicro::new(1.5e13, true).label(), if finite { "finite column over a black base" } else { "semi-infinite" });
    let build = Build { axes: axes.clone(), layout: layout.clone(), config: SolverConfig { tol: 1e-5, ..Default::default() }, label };
    let (table, rates) = (CoulombTable::shared(Rates::Exact), store.join("rates.bin"));
    if rates.exists() {
        table.load(&rates).unwrap();
    }
    let medium = |b: f64| -> Box<dyn Medium> {
        table.save(&rates).unwrap();
        Box::new(IonisedMicro::new(b, true))
    };
    let black = |_: f64| -> Box<dyn LowerBoundary> { Box::new(BlackBase) };
    let raw = build.compute(&medium, if finite { Some(&black) } else { None }, Some(&store.join("raw"))).unwrap_or_else(|e| panic!("{e:?}"));
    // tab[node][theta]
    let mut tab: Vec<Vec<&Raw>> = vec![vec![]; n];
    for (m, r) in raw.iter().enumerate() {
        let p = axes.point(m);
        let v = match name { "teff" => p.teff, "b" => p.b, "g" => p.gravity, _ => if let Extent::Finite(y) = p.column { y } else { 0.0 } };
        tab[line.nodes.iter().position(|x| *x == v).unwrap()].push(r);
    }
    if let Some(f) = a.iter().find_map(|s| s.strip_prefix("dump=")) {
        let all = tab.iter().flatten().flat_map(|r| r.up.iter().flat_map(|c| c[..6].to_vec())).chain(tab.iter().flatten().flat_map(|r| r.profile.clone()));
        std::fs::write(f, all.flat_map(f32::to_le_bytes).collect::<Vec<u8>>()).unwrap();
    }
    let na = layout.angles * (layout.mus + 1);
    let mut step = 2;
    while (n - 1) % step == 0 && (n - 1) / step >= 2 {
        let coarse = Axis { nodes: line.nodes.iter().step_by(step).copied().collect() };
        println!("{} of {n} nodes; rms/largest error of ln I (of the shares) outside 0.01 rad, worst inclination", coarse.nodes.len());
        println!("  {name:>9}  T(m)   2-10 eV            10-100 eV          0.1-1 keV          1-5 keV            5-20 keV");
        for i in (step / 2..n).step_by(step) {
            let p = axes.point(0);
            let (b, teff) = (if name == "b" { line.nodes[i] } else { p.b }, if name == "teff" { line.nodes[i] } else { p.teff });
            let w = coarse.weights(line.nodes[i]).unwrap();
            let lat = layout.lattice(b);
            let nu = lat.nodes();
            let mut worst = [[0.0f64; 4]; 5];
            let mut dt = 0.0f64;
            for it in 0..5 {
                let mut s = [[0.0f64; 5]; 5];
                for (k, v) in nu.iter().enumerate() {
                    let ib = [0.01, 0.1, 1.0, 5.0, 21.0].iter().position(|e| v * H / KEV < *e).unwrap();
                    let x = (H * v / (KB * teff)).max(1.0);
                    let first = (0..layout.angles).find(|i| layout.angle(lat.ratio(*v), *i as f64) >= 0.01).unwrap();
                    for c in k * na + first * (layout.mus + 1)..(k + 1) * na {
                        for l in 0..6 {
                            let g = w.iter().enumerate().map(|(j, w)| w * tab[j * step][it].up[c][l] as f64).sum::<f64>() - tab[i][it].up[c][l] as f64;
                            let (g, j) = if l == 0 { ((g * x).abs(), 0) } else { (g.abs(), 2) };
                            s[ib][j] += g * g;
                            s[ib][j + 1] = s[ib][j + 1].max(g);
                        }
                        s[ib][4] += 1.0;
                    }
                }
                for (w, s) in worst.iter_mut().zip(&s) {
                    let v = [(s[0] / s[4]).sqrt(), s[1], (s[2] / s[4] / 5.0).sqrt(), s[3]];
                    (0..4).for_each(|j| w[j] = w[j].max(v[j]));
                }
                for d in 0..PROFILE {
                    dt = dt.max((w.iter().enumerate().map(|(j, w)| w * tab[j * step][it].profile[d] as f64).sum::<f64>() - tab[i][it].profile[d] as f64).abs());
                }
            }
            println!("  {:9.3e}  {dt:.0e}  {}", line.nodes[i], worst.iter().map(|w| format!("{:.0e}/{:.0e} ({:.0e}/{:.0e})", w[0], w[1], w[2], w[3])).collect::<Vec<_>>().join("  "));
        }
        step *= 2;
    }
}
