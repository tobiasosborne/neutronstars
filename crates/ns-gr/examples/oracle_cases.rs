//! Random cases for `oracle/geodesic_oracle.py check`: hex inputs and the
//! kernel's f64 outputs over the whole domain. `oracle_cases <n> <seed>`.
use ns_gr::exact::*;

struct Rng(u64);
impl Rng {
    fn u(&mut self) -> f64 {
        // splitmix64
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }
    fn log(&mut self, a: f64, b: f64) -> f64 {
        10f64.powf(a + (b - a) * self.u())
    }
}
fn hex(x: f64) -> String {
    if x.is_infinite() {
        return "inf".into();
    }
    if x == 0.0 {
        return "0x0.0p+0".into();
    }
    let b = x.abs().to_bits();
    let (e, m) = ((b >> 52) as i64, b & ((1 << 52) - 1));
    assert!(e > 0, "subnormal output {x}");
    format!("{}0x1.{m:013x}p{:+}", if x < 0.0 { "-" } else { "" }, e - 1023)
}
fn main() {
    let a: Vec<u64> = std::env::args().skip(1).map(|s| s.parse().unwrap()).collect();
    let (n, mut r) = (a[0], Rng(a[1]));
    let hp = std::f64::consts::FRAC_PI_2;
    for i in 0..n {
        let kind = i % 20;
        let vr = 1.0 / (1.5 + if r.u() < 0.7 { r.log(-2.0, 1.0) } else { r.log(-6.0, 3.0) });
        let far = if kind >= 18 { 3.0 } else { 9.0 };
        let gap = r.log(-9.0, far);
        let rc = if kind < 18 && r.u() < 0.1 { f64::INFINITY } else { (1.0 / vr) * (1.0 + gap) };
        let al = match (r.u() * 4.0) as u32 {
            0 => r.log(-8.0, 0.0),
            1 => hp - r.log(-12.0, 0.0),
            2 => hp * (1.0 - r.u().powi(2)),
            _ => hp * r.u(),
        }
        .clamp(1e-12, hp);
        match kind {
            0..=11 => println!("psi {} {} {} = {}", hex(vr), hex(rc), hex(al), hex(psi_v(vr, rc, al))),
            12..=14 => {
                // the inverse map: any psi up to the grazing value
                let e = ends_v(vr, rc);
                let top = psi_v(vr, rc, hp);
                let p = top * (1.0 - 1e-15) * if r.u() < 0.5 { r.u() } else { 1.0 - r.log(-9.0, 0.0) };
                if p > 0.0 {
                    let x = emission_angle_dd(&e, ns_gr::real::Dd::new(p)).hi;
                    println!("alpha {} {} {} = {}", hex(vr), hex(rc), hex(p), hex(x));
                }
            }
            15..=17 => {
                let vc = 1.0 / rc.min(1e12);
                let vc = if r.u() < 0.3 { vr } else { vc };
                let crit = 2.0 / 27f64.sqrt() / vc / (1.0 - vc).sqrt();
                let sin_crit = vc * (1.0 - vc).sqrt() / (2.0 / 27f64.sqrt());
                assert!(crit > 1.0);
                let xc = sin_crit.asin();
                let pi = std::f64::consts::PI;
                // log distance from the critical ray, or uniform
                let xi = if r.u() < 0.5 { xc * (1.0 + r.log(-4.0, 0.0)) } else { xc + (pi - xc) * r.u() }.clamp(xc * 1.0001, pi - 1e-9);
                println!("sweep {} {} = {}", hex(vc), hex(xi), hex(sweep_v(vc, xi)));
            }
            _ => println!("time {} {} {} = {}", hex(vr), hex(rc), hex(al), hex(time_v(vr, rc, al))),
        }
    }
}
