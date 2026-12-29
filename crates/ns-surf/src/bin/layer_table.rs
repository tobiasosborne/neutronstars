//! Solve the table of equilibrium hydrogen layers, one file per field node.
//! Usage: layer_table free|fixed DIR [first..last]   (existing files are kept)
use ns_surf::atmos::*;
use ns_surf::condensed::Ions;
use ns_surf::surfaces::Condensed;
use std::path::Path;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let ions = match a[0].as_str() { "free" => Ions::Free, "fixed" => Ions::Fixed, o => panic!("base {o}") };
    let dir = Path::new(&a[1]);
    std::fs::create_dir_all(dir).unwrap();
    let base = Condensed::iron(ions, 1.0);
    // fields near the spin-down value first
    let mut order: Vec<usize> = (0..TABLE_B.2).collect();
    order.sort_by_key(|i| (*i as i64 - 7).abs());
    for ib in order {
        let path = dir.join(format!("{}_{ib:02}.slab", a[0]));
        if LayerTable::load_slab(&path).is_some() {
            continue;
        }
        let t = std::time::Instant::now();
        let v = LayerTable::solve_slab(ib, &base, &|s| println!("  {s}"));
        LayerTable::save_slab(&path, &v);
        println!("B node {ib} ({:.3e} G) in {:.0} s", TABLE_B.0 * TABLE_B.1.powi(ib as i32), t.elapsed().as_secs_f64());
    }
}
