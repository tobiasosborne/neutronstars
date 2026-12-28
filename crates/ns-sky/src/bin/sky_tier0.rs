//! Tier 0: Hipparcos, Gaia G < 8.5 and the Sun, moved to RX J1856.
//! usage: sky_tier0 <data dir (…/big/sky)> <out catalogue dir> [--sun]
//! `--sun` leaves the observer at the Sun (identity test); the Sun itself is then omitted.
use ns_sky::{astro::*, bright, catalogue::*, distance, hip, photometry::*, raw, sed::*, sedgrid::*, vec3::*};
use std::collections::BTreeMap;
use std::path::PathBuf;

/// Global DR3 parallax zero point, mas: "EDR3 is about $-17$~$\mu$as"
/// (refs/lindegren_2021_gaia_astrometry.tex:1303). Replaced by our own quasar
/// calibration in the deep tier.
const PLX_ZERO: f64 = -0.017;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    assert!(a.len() == 3 || (a.len() == 4 && a[3] == "--sun"), "usage: sky_tier0 <data> <out> [--sun]");
    let at_sun = a.len() == 4;
    let (data, out) = (PathBuf::from(&a[1]), PathBuf::from(&a[2]));
    let pb = Passbands::load(&data.join("calib")).unwrap();
    let w = BandWeights::new(&pb);
    let vega = |b, f: f32| pb.vega_mag(b, f as f64);

    let mut gaia = vec![];
    for k in 0..7 {
        let f = std::fs::File::open(data.join(format!("tier0/gaia_bright_{k}.csv"))).unwrap();
        raw::read_csv(std::io::BufReader::new(f), |r| { gaia.push(*r); Ok(()) }).unwrap();
    }
    let three = |r: &raw::RawSource| r.flux_g > 0.0 && r.flux_bp > 0.0 && r.flux_rp > 0.0;
    println!("Gaia G < 8.5: {} sources, {} without G+BP+RP, {} without parallax", gaia.len(),
        gaia.iter().filter(|r| !three(r)).count(), gaia.iter().filter(|r| r.parallax.is_nan()).count());

    // colour locus from Gaia's own unsaturated bright stars
    let pairs: Vec<(f64, f64)> = gaia.iter().filter(|r| three(r) && vega(Band::G, r.flux_g) > 6.0)
        .map(|r| { let b = vega(Band::Bp, r.flux_bp); (b - vega(Band::Rp, r.flux_rp), b - vega(Band::G, r.flux_g)) }).collect();
    let locus = Locus::measure(&pairs);
    println!("locus: {} stars, {} bins, BP-RP {:.2}..{:.2}", pairs.len(), locus.c.len(), locus.c[0], locus.c.last().unwrap());
    let grid = SedGrid::build(&w, &pb, locus, |c| planck_base(&w, &pb, c));
    println!("SED grid: {} shapes, {} unsolvable cells aliased", NC * ND, grid.unsolved);
    if !data.join("sed/shapes.bin").exists() { grid.save(&data.join("sed")).unwrap(); }

    // Hipparcos <-> Gaia
    let hips = hip::load(&data.join("tier0")).unwrap();
    let xm = hip::load_xmatch(&data.join("tier0")).unwrap();
    let mrg = bright::merge(&pb, &hips, &xm, &gaia);
    println!("Hp,V-I -> Gaia relation from {} common stars, V-I {:.2}..{:.2}; scatter G-Hp, BP-RP, BP-G {:.4?} mag",
        mrg.relation.n, mrg.relation.range().0, mrg.relation.range().1, mrg.relation.scatter);

    // Prior scale length per G magnitude bin, from the parallaxes themselves
    let bin = |g: f64| ((g - 3.0).floor().clamp(0.0, 5.0)) as usize;
    let mut samples: Vec<Vec<(f64, f64)>> = vec![vec![]; 6];
    for r in gaia.iter().filter(|r| !r.parallax.is_nan()) {
        samples[bin(vega(Band::G, r.flux_g))].push((r.parallax as f64 - PLX_ZERO, r.parallax_error as f64));
    }
    let scale_l: Vec<f64> = samples.iter().map(|s| distance::fit_scale(s, 0.3)).collect();
    println!("prior L (kpc) in G = 3..4 .. 8..8.5: {scale_l:.4?}");

    let cam = if at_sun { Vantage::sun() } else { Rxj1856::default().vantage() };
    let mut entries = vec![];
    let mut stat: BTreeMap<&str, usize> = BTreeMap::new();
    let mut push = |m: Motion, f_sun: f64, sed: u16, route: Route| {
        let s = cam.see(&m);
        entries.push(Entry { dir: s.dir, flux_g: f_sun * Vantage::flux_factor(norm(m.b0), &s), sed, distance_pc: s.dist, route });
    };

    for h in &mrg.stars {
        let d = 1e3 * distance::posterior(h.plx, h.e_plx, scale_l[bin(h.g)]).quantile(0.5);
        let m = Motion::new(h.ra, h.dec, d, h.pmra * MAS, h.pmdec * MAS, 0.0).at_epoch(bright::HIP_EPOCH_GAP);
        push(m, pb.catalogue_f_nu(Band::G, 10f64.powf(-0.4 * (h.g - pb.zp_vega[0]))), grid.assign(h.bp_rp, h.bp_g).0, Route::HipBV);
    }
    for (k, v) in &mrg.stat { stat.insert(k, *v); }
    for r in gaia.iter().filter(|r| !mrg.skip.contains(&r.source_id)) {
        let g = vega(Band::G, r.flux_g);
        let l = scale_l[bin(g)];
        let (d, pm) = if r.parallax.is_nan() {
            *stat.entry("Gaia source without parallax: prior median distance").or_default() += 1;
            (1e3 * distance::prior_quantile(0.5, l), (0.0, 0.0))
        } else {
            (1e3 * distance::posterior(r.parallax as f64 - PLX_ZERO, r.parallax_error as f64, l).quantile(0.5), (r.pmra as f64 * MAS, r.pmdec as f64 * MAS))
        };
        let vr = if r.radial_velocity.is_nan() { 0.0 } else { r.radial_velocity as f64 };
        let m = Motion::new(r.ra * DEG, r.dec * DEG, d, pm.0, pm.1, vr);
        let (sed, route) = if three(r) {
            let b = vega(Band::Bp, r.flux_bp);
            let (s, fit) = grid.assign(b - vega(Band::Rp, r.flux_rp), b - g);
            if fit == Fit::Clipped { *stat.entry("Gaia colours off the grid (nearest cell)").or_default() += 1; }
            (s, Route::Bands)
        } else {
            *stat.entry("Gaia source with G only").or_default() += 1;
            (grid.assign(0.8, grid.locus.at(0.8)).0, Route::GOnly)
        };
        push(m, pb.catalogue_f_nu(Band::G, r.flux_g as f64), sed, route);
    }

    // The Sun: CALSPEC spectrum at 1 au, seen from the camera
    let (x, y) = read_calspec(&data.join("calib/sun_reference_stis_002.fits")).unwrap();
    let f = from_f_lambda(&x, &y);
    let fg = w.mean(Band::G, &f);
    let mut shapes: Vec<f32> = f.iter().map(|v| (v / fg) as f32).collect();
    shapes.extend(&grid.shapes);
    let mut meta = BTreeMap::from([("name".to_string(), "tier0".to_string())]);
    if at_sun {
        meta.insert("vantage".into(), "Sun, J2016.0 (identity test)".into());
    } else {
        let s = cam.see(&Motion { b0: [0.0; 3], v: [0.0; 3] });
        let at_cam = fg * (AU_M / PC_M / s.dist).powi(2) * s.doppler;
        entries.push(Entry { dir: s.dir, flux_g: at_cam, sed: 0, distance_pc: s.dist, route: Route::SunMeasured });
        let mag = |b: Band, k: f64| pb.vega_mag(b, pb.electron_flux(b, w.mean(b, &f) * k));
        let k = at_cam / fg;
        println!("Sun at 1 au: G {:.4} BP {:.4} RP {:.4}; at the camera: G {:.4} BP {:.4} RP {:.4}, RA {:.5} Dec {:+.5} deg",
            mag(Band::G, 1.0), mag(Band::Bp, 1.0), mag(Band::Rp, 1.0), mag(Band::G, k), mag(Band::Bp, k), mag(Band::Rp, k),
            radec(s.dir).0 / DEG, radec(s.dir).1 / DEG);
        meta.insert("sun_dir".into(), format!("{:.17} {:.17} {:.17}", s.dir[0], s.dir[1], s.dir[2]));
        meta.insert("vantage".into(), "RX J1856.5-3754, d = 123 pc, v_r = 0 assumed, J2016.0 light cone, star rest frame".into());
    }

    for (k, v) in &stat { println!("{v:8}  {k}"); }
    let mut order: Vec<&Entry> = entries.iter().collect();
    order.sort_by(|a, b| b.flux_g.total_cmp(&a.flux_g));
    println!("brightest:");
    for e in order.iter().take(12) {
        let (ra, dec) = radec(e.dir);
        println!("  G {:6.2}  RA {:9.4} Dec {:+9.4}  {:8.2} pc  {:?}", pb.vega_mag(Band::G, pb.electron_flux(Band::G, e.flux_g)), ra / DEG, dec / DEG, e.distance_pc, e.route);
    }
    if let Some(rank) = order.iter().position(|e| e.route == Route::SunMeasured) {
        println!("the Sun is star number {} in brightness", rank + 1);
    }
    write(&out, &entries, &shapes, meta).unwrap();
    println!("{} stars written to {}", entries.len(), out.display());
}
