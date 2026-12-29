use flyby::{shot::*, surface::*};
use ns_render::SurfaceRadiance;
fn cpu() -> f64 { let s = std::fs::read_to_string("/proc/self/schedstat").unwrap(); s.split(' ').next().unwrap().parse::<f64>().unwrap() * 1e-9 }
fn main() {
    let mut sh = Shot::read(&flyby::manifest::repo().join("shots/first_light.toml")).unwrap();
    for (name, m) in [("bb", MatterSpec::BlackBody), ("iron free", MatterSpec::CondensedIron { ions: IonSpec::Free, eta_rho: 1.0 }), ("iron fixed", MatterSpec::CondensedIron { ions: IonSpec::Fixed, eta_rho: 1.0 }), ("thin H", MatterSpec::ThinHydrogen { ions: IonSpec::Free, eta_rho: 1.0, y_g_cm2: 1.2 })] {
        sh.star.surface = SurfaceSpec::Magnetised { b_pole_g: 2e13, t_pole_k: 7e5, obliquity_deg: 25.0, map: MapSpec::FluxTube { depth: 0.004, chi: 1e-3 }, matter: m };
        let t = cpu();
        let s = Magnetised::new(&sh.star).unwrap();
        let setup = cpu() - t;
        for nb in [1usize, 16] {
            let nu: Vec<f64> = (0..nb).map(|i| 5e14 * (1.0 + 0.05 * i as f64)).collect();
            let mut o = vec![[0.0; 4]; nb];
            let t = cpu();
            for i in 0..200 { let a = i as f64 * 0.017; s.radiance([a.sin(), 0.0, a.cos()], ns_render::math::unit([a.sin() + 0.3, 0.2, a.cos()]), 0.0, &nu, &mut o); }
            println!("{name}: setup {setup:.3} s, {nb} bands: {:.1} us per point (thread CPU time)", (cpu() - t) / 200.0 * 1e6);
        }
    }
}
