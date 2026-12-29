//! Writes `src/excess_table.rs`: the Coulomb free energy surrogate, computed by
//! `ns_micro::coulomb::excess_exact`. Run from the workspace root.
use ns_micro::coulomb::{Excess, NG, NT};

fn main() {
    let c = Excess::build();
    let mut s = String::from("//! Written by `cargo run --release -p ns-micro --example gen_excess`; do not edit.\n//! Chebyshev coefficients computed by `coulomb::excess_exact`, tested in `tests/coulomb.rs`.\n#![allow(clippy::all)]\n#[rustfmt::skip]\n");
    s += &format!("pub const C: [[f64; {NG}]; {NT}] = [\n");
    for r in &c {
        s += &format!("    {r:?},\n");
    }
    s += "];\n";
    std::fs::write("crates/ns-micro/src/excess_table.rs", s).expect("write excess_table.rs");
}
