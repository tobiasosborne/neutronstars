//! Stack XMM-Newton EPIC-pn small-window spectra (PPS products) and fold the
//! canned redistribution matrix with each pipeline ARF.
//! Usage: fold_pn DIR OUT EPOCH OBSID...
use ns_surf::fits::read_table;
use ns_surf::xray::*;
use rayon::prelude::*;
use std::path::PathBuf;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (root, out, epoch) = (PathBuf::from(&args[0]), PathBuf::from(&args[1]), &args[2]);
    let nodes = Nodes::new(0.06, 2.4, 0.0125);
    let (lo, step, nb) = (0.10, 0.02, 70usize); // keV of pulse-invariant channel
    let edges: Vec<f64> = (0..=nb).map(|i| lo + step * i as f64).collect();
    let rmf = root.join(format!("rmf/epn_e{epoch}_sw20_sdY9_v22.0.rmf"));
    let eb = read_table(&rmf, &["EBOUNDS"]);
    let (emin, emax) = (eb.column("E_MIN"), eb.column("E_MAX"));
    let bin: Vec<Option<usize>> = emin
        .iter()
        .zip(&emax)
        .map(|(a, b)| {
            let x = (0.5 * (a + b) - lo) / step;
            (x >= 0.0 && x < nb as f64).then_some(x as usize)
        })
        .collect();
    let parts: Vec<Spectrum> = args[3..]
        .par_iter()
        .map(|obs| {
            let dir = root.join(obs);
            // the pipeline makes one spectrum per detected source; ours is by far the brightest
            let (path, pha) = std::fs::read_dir(&dir)
                .unwrap()
                .map(|e| e.unwrap().path())
                .filter(|p| p.to_string_lossy().contains("SRSPEC") && p.extension().is_some_and(|x| x == "FTZ"))
                .map(|p| { let t = read_table(&p, &["SPECTRUM"]); (p, t) })
                .max_by(|a, b| a.1.column("COUNTS").iter().sum::<f64>().total_cmp(&b.1.column("COUNTS").iter().sum::<f64>()))
                .unwrap_or_else(|| panic!("{}: no pn source spectrum", dir.display()));
            assert_eq!(pha.header["RESPFILE"], format!("epn_e{epoch}_sw20_sdY9.rmf"), "{}: wrong epoch", path.display());
            let name = path.to_string_lossy().to_string();
            let bg = read_table(&PathBuf::from(name.replace("SRSPEC", "BGSPEC")), &["SPECTRUM"]);
            let (c, b) = (pha.column("COUNTS"), bg.column("COUNTS"));
            assert!(c.len() == bin.len() && b.len() == bin.len(), "{name}: {} channels, RMF has {}", c.len(), bin.len());
            let (mut src, mut bkg) = (vec![0.0; nb], vec![0.0; nb]);
            for (i, k) in bin.iter().enumerate() {
                if let Some(k) = k {
                    src[*k] += c[i];
                    bkg[*k] += b[i];
                }
            }
            let alpha = pha.key("BACKSCAL") / bg.key("BACKSCAL") * pha.key("EXPOSURE") / bg.key("EXPOSURE");
            let mut resp = vec![0.0; nb * nodes.e_kev.len()];
            add_response(&PathBuf::from(name.replace("SRSPEC", "SRCARF")), &rmf, pha.key("EXPOSURE"), &bin, &nodes, &mut resp);
            println!("{obs}: {} counts, background {} x {alpha:.4}, {:.0} s", src.iter().sum::<f64>(), bkg.iter().sum::<f64>(), pha.key("EXPOSURE"));
            Spectrum { label: String::new(), edges: edges.clone(), src, bkg, alpha, nodes: nodes.clone(), resp }
        })
        .collect();
    // Background scales differ slightly between pointings; they enter at the
    // per-cent level of a per-cent background, so the stack uses the mean.
    let alpha = parts.iter().map(|p| p.alpha * p.bkg.iter().sum::<f64>()).sum::<f64>() / parts.iter().map(|p| p.bkg.iter().sum::<f64>()).sum::<f64>();
    let mut sum = Spectrum { alpha, label: format!("EPIC-pn SW epoch {epoch} obsids {}", args[3..].join("+")), ..parts[0].clone() };
    for p in &parts[1..] {
        sum.stack(&Spectrum { alpha, ..p.clone() });
    }
    sum.write(&out);
    println!("wrote {}: alpha {alpha:.4}, {} bins", out.display(), sum.bins());
}
