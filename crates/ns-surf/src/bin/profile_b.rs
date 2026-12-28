//! Profile of chi^2 in the polar field. Usage: profile_b SPEC [slab|tube|caps]
use ns_surf::joint::*;
use ns_surf::model::*;
use std::path::Path;

fn main() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let j = Joint::load(&root.join("data"), &root.join("../../refs"));
    let spec = std::env::args().nth(1).expect("surface");
    let map = match std::env::args().nth(2).as_deref() { Some("slab") => MapChoice::Slab, Some("caps") => MapChoice::Caps, _ => MapChoice::Tube };
    let (grid, optical) = setup(&spec, &j, &root.join("../../target/surf-cache"));
    println!("== {} {map:?}: {} data", grid.label, j.letg.bins + j.pn.bins + 5);
    println!("  B12   total   LETG    pn    HST  pulse prior |   T_pole     M      R      d     NH    AV  lgchi   lgL  fopt | mags");
    let mut warm: Vec<Vec<f64>> = vec![];
    for b12 in [99.0, 60.0, 40.0, 30.0, 25.0, 20.0, 15.0, 10.0, 5.0] {
        let pr = Problem { j: &j, grid: &grid, map, optical, xray_only: false, pins: vec![(4, f64::ln(b12))] };
        let (p, c) = pr.best_from(if warm.is_empty() { 10 } else { 4 }, &warm);
        let (_, o) = pr.eval(&p, &mut pr.work(), true).unwrap();
        println!(
            "{b12:5.0} {c:7.1} {:6.1} {:5.1} {:6.1} {:5.2} {:5.2} | {:.3e} {:5.2} {:6.2} {:6.1} {:6.2} {:5.3} {:6.2} {:5.2} {:5.2} | {}",
            o.chi.letg, o.chi.pn, o.chi.hst, o.chi.pulse, o.prior, p[0].exp(), p[1], p[2], p[3], p[7], p[8], p[5], p[6], p[11],
            o.mags.iter().map(|m| format!("{m:.3}")).collect::<Vec<_>>().join(" ")
        );
        warm = vec![p];
    }
}
