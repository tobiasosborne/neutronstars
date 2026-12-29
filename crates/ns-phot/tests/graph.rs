//! Retrace every light path through the STScI graph table with our own FITS reader.
mod common;
use common::refs;
use ns_phot::{fits::Table, BandId};
use std::collections::HashMap;

#[test]
fn component_lists_follow_the_graph_table() {
    let g = Table::open(&refs().join("data/hst/99c1930om_tmg.fits")).unwrap();
    let c = Table::open(&refs().join("data/hst/aa621124m_tmc.fits")).unwrap();
    let (comp, key) = (g.strings("COMPNAME").unwrap(), g.strings("KEYWORD").unwrap());
    let (inn, out) = (g.numbers("INNODE").unwrap(), g.numbers("OUTNODE").unwrap());
    let files: HashMap<String, String> =
        c.strings("COMPNAME").unwrap().into_iter().zip(c.strings("FILENAME").unwrap()).collect();
    println!("graph rows {}, components {}", g.rows(), c.rows());
    for band in BandId::ALL {
        let keys: Vec<&str> = band.obsmode().split(',').collect();
        let (mut node, mut path, mut used) = (1.0, Vec::new(), std::collections::HashSet::new());
        loop {
            let here: Vec<usize> = (0..g.rows()).filter(|&i| inn[i] == node).collect();
            let hit = here.iter().find(|&&i| keys.contains(&key[i].to_lowercase().as_str()));
            used.extend(hit.map(|&i| key[i].to_lowercase()));
            let Some(&i) = hit.or_else(|| here.iter().find(|&&i| key[i].eq_ignore_ascii_case("default"))) else { break };
            if !comp[i].eq_ignore_ascii_case("clear") && !comp[i].is_empty() {
                let f = files[&comp[i]].rsplit('$').next().unwrap();
                path.push(f.trim_end_matches("_syn.fits").to_string());
            }
            node = out[i];
        }
        assert_eq!(used.len(), keys.len(), "{}: keywords not all consumed", band.name());
        assert_eq!(path, band.components(), "{}", band.name());
    }
}
