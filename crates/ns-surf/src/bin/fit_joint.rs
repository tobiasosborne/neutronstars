//! Best fits of the surface models to LETG + pn + HST + pulse amplitude.
//! Usage: fit_joint SPEC..., SPEC = blackbody|free|fixed[+layer|+fit][:x][/map]
//! ":x" leaves the HST points out; "/tube" selects one map.
use ns_surf::joint::*;
use ns_surf::model::*;
use std::path::Path;

fn main() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let cache = root.join("../../target/surf-cache");
    let j = Joint::load(&root.join("data"), &root.join("../../refs"));
    println!("{} LETG bins, {} pn bins, 4 HST bands, {} nodes", j.letg.bins, j.pn.bins, j.nu.len());
    for arg in std::env::args().skip(1) {
        let (a, map) = arg.split_once('/').map_or((arg.as_str(), ""), |x| x);
        let (spec, xray_only) = a.strip_suffix(":x").map_or((a, false), |n| (n, true));
        let (grid, optical) = setup(spec, &j, &cache);
        println!("== {} {}", grid.label, if xray_only { "(HST left out)" } else { "" });
        for (n, m) in [("uniform", MapChoice::Uniform), ("slab", MapChoice::Slab), ("tube", MapChoice::Tube), ("caps", MapChoice::Caps)] {
            if map.is_empty() || map == n {
                let pr = Problem { j: &j, grid: &grid, map: m, optical, xray_only, pins: vec![], timing: false };
                println!("{}", pr.report(&pr.best(12).0));
            }
        }
    }
}
