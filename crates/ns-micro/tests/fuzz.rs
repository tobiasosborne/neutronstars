//! Random inputs, in and out of the domain: an answer is finite, positive and consistent,
//! or it is an error that names the offending value. Never a panic, never a NaN.
use ns_micro::*;
use proptest::prelude::*;
use std::sync::OnceLock;

/// Any double, with special values and the interesting decades favoured.
fn wild(lo: f64, hi: f64) -> impl Strategy<Value = f64> {
    prop_oneof![
        6 => (lo.log10() - 1.0..hi.log10() + 1.0).prop_map(|l| 10f64.powf(l)),
        1 => prop::num::f64::ANY,
        1 => prop::sample::select(vec![0.0, -1.0, f64::NAN, f64::INFINITY, lo, hi, lo * (1.0 - 1e-15), hi * (1.0 + 1e-15)]),
    ]
}
fn ionised() -> &'static [Micro; 3] {
    static M: OnceLock<[Micro; 3]> = OnceLock::new();
    M.get_or_init(|| [1e11, 1e13, 1e14].map(|b| Micro::new(Config { b, matter: Matter::Ionised, non_born: NonBorn::default() }).unwrap()))
}

proptest! {
    #![proptest_config(ProptestConfig { cases: 400, failure_persistence: None, ..Default::default() })]

    #[test]
    fn field(b in wild(1e11, 1e14)) {
        let r = Micro::new(Config { b, matter: Matter::Ionised, non_born: NonBorn::None });
        prop_assert_eq!(r.is_ok(), (1e11..=1e14).contains(&b), "B = {}", b);
        if let Err(e) = r {
            let text = b.to_string();
            prop_assert!(e.0.contains(&text), "{}", e.0);
        }
    }

    #[test]
    fn state(rho in wild(1e-9, 1e3), t in wild(5e4, 1e7), i in 0usize..3) {
        let inside = (1e-9..=1e3).contains(&rho) && (5e4..=1e7).contains(&t);
        match ionised()[i].point(rho, t) {
            Ok(p) => {
                prop_assert!(inside, "rho = {} T = {}", rho, t);
                let e = p.eos;
                prop_assert!(e.p.v > 0.0 && e.p.r > 0.0 && e.p.t > 0.0 && e.u.t > 0.0 && e.n_e.v > 0.0 && e.s.v.is_finite());
            }
            Err(e) => prop_assert!(!inside, "{}", e.0),
        }
    }

    #[test]
    fn opacity(lnu in 13.0f64..20.0, lrho in -9.0f64..3.0, lt in 0.0f64..1.0, mu in -1.0f64..=1.0, i in 0usize..3) {
        static L: OnceLock<Vec<Vec<Line>>> = OnceLock::new();
        // Lines are expensive: a fixed set, offset from round numbers.
        let lines = L.get_or_init(|| ionised().iter().map(|m| (0..8).map(|k| m.line(10f64.powf(13.0 + 0.9 * k as f64 + 0.013)).unwrap()).collect()).collect());
        let l = &lines[i][((lnu - 13.0) / 7.0 * 8.0) as usize % 8];
        let p = ionised()[i].point(10f64.powf(lrho), 5e4 * 200f64.powf(lt)).unwrap();
        let (o, d) = (l.eval(&p, mu), l.eval_d(&p, mu));
        for j in 0..2 {
            prop_assert!(o.kappa_abs[j] > 0.0 && o.kappa_abs[j].is_finite() && o.kappa_sca[j] > 0.0 && o.kappa_sca[j].is_finite());
            prop_assert!((o.e2[j].iter().sum::<f64>() - 1.0).abs() < 1e-12 && o.e2[j].iter().all(|x| (0.0..=1.0 + 1e-12).contains(x)));
            // The two instances of the same code, and the mirror image.
            prop_assert!((d.kappa_abs[j].v / o.kappa_abs[j] - 1.0).abs() < 1e-13);
            prop_assert!(d.kappa_abs[j].r.is_finite() && d.kappa_abs[j].t.is_finite());
            prop_assert_eq!(l.eval(&p, -mu).kappa_abs[j], o.kappa_abs[j]);
        }
    }
}

/// The parser of the table cache: any damage to the file is noticed and repaired.
#[test]
fn damaged_cache_is_rebuilt() {
    use ns_micro::atoms::{Atoms, Grid};
    let dir = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("damaged-{}", std::process::id()));
    let g = Grid { dk: 1.0, e_cut: 25.0, levels: 2, extra: 1, rc_max: 0.2, w_min: 10.0, ..Default::default() };
    let a = format!("{:?}", Atoms::cached(1e13, &g, &dir).unwrap());
    let file = std::fs::read_dir(&dir).unwrap().map(|f| f.unwrap().path()).find(|p| p.extension().is_some_and(|e| e == "bin")).unwrap();
    let good = std::fs::read(&file).unwrap();
    let n = good.len();
    for (name, bad) in [
        ("empty", vec![]),
        ("one byte short", good[..n - 1].to_vec()),
        ("one word short", good[..n - 8].to_vec()),
        ("bit flipped", { let mut b = good.clone(); b[n / 2] ^= 4; b }),
        ("other version", { let mut b = good.clone(); b[8] ^= 1; b }),
    ] {
        std::fs::write(&file, &bad).unwrap();
        let b = format!("{:?}", Atoms::cached(1e13, &g, &dir).unwrap());
        println!("{name}: rebuilt {}", if a == b { "identically" } else { "DIFFERENTLY" });
        assert!(a == b && std::fs::read(&file).unwrap() == good, "{name}");
    }
    std::fs::remove_dir_all(&dir).unwrap();
}
