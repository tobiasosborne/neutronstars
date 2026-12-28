//! Magnetic Coulomb logarithms against two independent high-precision oracles
//! and against their limits.
use ns_micro::ffmag::*;
use ns_micro::special::bessel_k01_scaled;

#[test]
fn matches_both_oracles() {
    let txt = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/oracle/ffmag.txt")).unwrap();
    let mut worst = [0.0f64; 2];
    let mut n = [0; 2];
    for l in txt.lines().filter(|l| !l.starts_with('#')) {
        let c: Vec<&str> = l.split_whitespace().collect();
        let v: Vec<f64> = c[1..].iter().map(|s| s.parse().unwrap()).collect();
        let k = usize::from(c[0] == "P");
        let (a, b) = if k == 0 { coulomb_logs_fixed_ion(v[0], v[1]) } else { coulomb_logs(v[0], v[1]) };
        let e = (a / v[2] - 1.0).abs().max((b / v[3] - 1.0).abs());
        println!("{} u = {} zeta_e = {}: L0 {:.12} vs {a:.12}, L1 {:.12} vs {b:.12}, error {e:.1e}", c[0], v[0], v[1], v[2], v[3]);
        worst[k] = worst[k].max(e);
        n[k] += 1;
    }
    println!("PC03 eq. 44: {} points, worst {:.1e}; Landau-resolved finite mass: {} points, worst {:.1e}; tolerance 1e-7", n[0], worst[0], n[1], worst[1]);
    // The regularised spikes (HARMONIC_WIDTH = 1e-4) shift Lambda by O(1e-8) between harmonics.
    assert!(n[0] >= 6 && n[1] >= 2 && worst[0] < 1e-7 && worst[1] < 1e-7);
}

#[test]
fn time_domain_agrees_with_harmonic_sum() {
    // Fixed ion, no window: two different representations of the same number.
    for (u, z) in [(1.4, 3.0), (0.3, 1.0), (2.7, 6.0), (47.0, 6.0), (150.0, 9.0)] {
        let (a0, a1) = coulomb_logs_fixed_ion(u, z);
        let (b0, b1) = time_domain(u, z, false);
        println!("u {u} zeta {z}: harmonic {a0:.7} {a1:.7}; time {b0:.7} {b1:.7}; tolerance 1e-6");
        assert!((b0 / a0 - 1.0).abs() < 1e-6 && (b1 / a1 - 1.0).abs() < 1e-6);
    }
}

#[test]
fn field_free_limit() {
    // zeta_e -> 0: both logarithms become e^{u/2} K_0(u/2) (PC03 GauntBorn).
    for u in [0.5, 3.0, 20.0, 300.0] {
        let cl = bessel_k01_scaled(0.5 * u).0;
        let (a, b) = coulomb_logs(u, 1e-3);
        println!("u {u}: classical {cl:.8}, L0 {a:.8}, L1 {b:.8}, tolerance 3e-4 (reduced mass is 2.7e-4)");
        assert!((a / cl - 1.0).abs() < 3e-4 && (b / cl - 1.0).abs() < 3e-4);
    }
}
