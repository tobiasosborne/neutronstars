//! Stack the Chandra LETG/HRC-S spectra of RX J1856 and fold the per-order
//! responses into one matrix per side. Usage: fold_letg DIR OUT OBSID...
use ns_surf::fits::read_table;
use ns_surf::xray::*;
use rayon::prelude::*;
use std::path::{Path, PathBuf};

const LO: f64 = 10.0; // Angstrom in the order-1 dispersion coordinate
const HI: f64 = 130.0;
const STEP: f64 = 0.5;
const ORDERS: usize = 8;

fn find(dir: &Path, needle: &str) -> PathBuf {
    let mut v: Vec<PathBuf> = std::fs::read_dir(dir)
        .unwrap_or_else(|e| panic!("{}: {e}", dir.display()))
        .map(|e| e.unwrap().path())
        .filter(|p| p.file_name().unwrap().to_string_lossy().contains(needle))
        .collect();
    assert_eq!(v.len(), 1, "{}: expected one file matching {needle}, found {v:?}", dir.display());
    v.pop().unwrap()
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (root, out) = (PathBuf::from(&args[0]), PathBuf::from(&args[1]));
    let nodes = Nodes::new(0.06, 2.4, 0.0125);
    let nb = ((HI - LO) / STEP).round() as usize;
    let edges: Vec<f64> = (0..=nb).map(|i| LO + STEP * i as f64).collect();
    for (side, tag) in [(-1.0, "m"), (1.0, "p")] {
        let parts: Vec<Spectrum> = args[2..]
            .par_iter()
            .map(|obs| {
                let dir = root.join(obs);
                let pha = read_table(&find(&dir, "_pha2"), &["SPECTRUM"]);
                let row = (0..pha.len()).find(|r| pha.cell("TG_M", *r)[0] == side).expect("side missing");
                let (lo, hi) = (pha.cell("BIN_LO", row), pha.cell("BIN_HI", row));
                let bin: Vec<Option<usize>> = lo
                    .iter()
                    .zip(&hi)
                    .map(|(a, b)| {
                        let x = (0.5 * (a + b) - LO) / STEP;
                        (x >= 0.0 && x < nb as f64).then_some(x as usize)
                    })
                    .collect();
                let (c, up, dn) = (pha.cell("COUNTS", row), pha.cell("BACKGROUND_UP", row), pha.cell("BACKGROUND_DOWN", row));
                let (mut src, mut bkg) = (vec![0.0; nb], vec![0.0; nb]);
                for (i, b) in bin.iter().enumerate() {
                    if let Some(k) = b {
                        src[*k] += c[i];
                        bkg[*k] += up[i] + dn[i];
                    }
                }
                let alpha = pha.key("BACKSCAL") / (pha.key("BACKSCUP") + pha.key("BACKSCDN"));
                let mut resp = vec![0.0; nb * nodes.e_kev.len()];
                for m in 1..=ORDERS {
                    let arf = find(&dir, &format!("_L{tag}{m}_arf2"));
                    let rmf = find(&dir, &format!("_L{tag}{m}_rmf2"));
                    add_response(&arf, &rmf, pha.key("EXPOSURE"), &bin, &nodes, &mut resp);
                }
                println!("{obs} side {tag}: {} source counts, {} background counts, {:.0} s", src.iter().sum::<f64>(), bkg.iter().sum::<f64>(), pha.key("EXPOSURE"));
                Spectrum { label: format!("LETG/HRC-S {tag} {obs}"), edges: edges.clone(), src, bkg, alpha, nodes: nodes.clone(), resp }
            })
            .collect();
        let mut sum = parts[0].clone();
        for p in &parts[1..] {
            sum.stack(p);
        }
        sum.label = format!("LETG/HRC-S side {tag} obsids {}", args[2..].join("+"));
        let path = PathBuf::from(format!("{}_{tag}.fold", out.display()));
        sum.write(&path);
        println!("wrote {} ({} bins x {} nodes)", path.display(), sum.bins(), sum.nodes.e_kev.len());
    }
}
