//! Tier 0: Hipparcos, Gaia G < 8.5 and the Sun, moved to RX J1856.
//! usage: sky_tier0 <data dir (…/big/sky)> <out catalogue dir> [--sun]
//! `--sun` leaves the observer at the Sun (identity test); the Sun itself is then omitted.
use ns_sky::{astro::*, catalogue::*, distance, hip, photometry::*, raw, sed::*, sedgrid::*, vec3::*};
use std::collections::{BTreeMap, HashMap};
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

    // Hipparcos <-> Gaia
    let hips = hip::load(&data.join("tier0")).unwrap();
    let xm = hip::load_xmatch(&data.join("tier0")).unwrap();
    let by_id: HashMap<u64, usize> = gaia.iter().enumerate().map(|(i, r)| (r.source_id, i)).collect();
    let rel_rows: Vec<[f64; 4]> = hips.iter().filter_map(|h| {
        let g = &gaia[*by_id.get(xm.get(&h.hip)?)?];
        let (gm, vi) = (vega(Band::G, g.flux_g), h.v_i?);
        (three(g) && gm > 5.0).then(|| { let b = vega(Band::Bp, g.flux_bp); [vi, gm - h.hp, b - vega(Band::Rp, g.flux_rp), b - gm] })
    }).collect();
    let rel = hip::ToGaia::measure(&rel_rows);
    println!("Hp,V-I -> Gaia relation from {} common stars, V-I {:.2}..{:.2}; scatter G-Hp {:.4}, BP-RP {:.4}, BP-G {:.4} mag",
        rel.n, rel.range().0, rel.range().1, rel.scatter[0], rel.scatter[1], rel.scatter[2]);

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

    // Which catalogue supplies a star seen by both: Gaia, unless it is brighter than
    // G = 4 or lacks parallax or a band (saturation; obs.gaia-magnitude-range-and-bright-end).
    let good = |r: &raw::RawSource| three(r) && !r.parallax.is_nan() && vega(Band::G, r.flux_g) >= 4.0;
    let mut gaia_taken_by_hip = vec![false; gaia.len()];
    let mut index: HashMap<u64, Vec<usize>> = HashMap::new();
    let gdir: Vec<V3> = gaia.iter().map(|r| triad(r.ra * DEG, r.dec * DEG).2).collect();
    for (i, u) in gdir.iter().enumerate() {
        index.entry(ns_sky::healpix::vec2pix(12, *u)).or_default().push(i);
    }
    let mut hip_no_colour = 0;
    for h in &hips {
        let vi = h.v_i.unwrap_or_else(|| { hip_no_colour += 1; 0.6 });
        let t = rel.eval(vi);
        let g_pred = h.hp + t[0];
        let l = scale_l[bin(g_pred)];
        let d = 1e3 * distance::posterior(h.plx, h.e_plx, l).quantile(0.5);
        let m = Motion::new(h.ra, h.dec, d, h.pmra * MAS, h.pmdec * MAS, 0.0).at_epoch(2016.0 - 1991.25);
        // Gaia counterpart: archive cross-match, else within 3" and 1.5 mag at J2016
        let u = unit(m.b0);
        let mut hit = xm.get(&h.hip).and_then(|s| by_id.get(s)).copied();
        if hit.is_none() {
            let r = 3000.0 * MAS;
            let (e1, e2) = { let e = unit(cross([0.0, 0.0, 1.0], u)); (e, cross(u, e)) };
            let mut near = vec![];
            for k in 0..9 {
                let p = unit(add(u, add(scale(e1, (k % 3) as f64 * r - r), scale(e2, (k / 3) as f64 * r - r))));
                near.extend(index.get(&ns_sky::healpix::vec2pix(12, p)).into_iter().flatten().copied());
            }
            hit = near.into_iter().filter(|i| angle(gdir[*i], u) < r && (vega(Band::G, gaia[*i].flux_g) - g_pred).abs() < 1.5)
                .min_by(|a, b| angle(gdir[*a], u).total_cmp(&angle(gdir[*b], u)));
            if hit.is_some() { *stat.entry("hip matched to Gaia by position only").or_default() += 1; }
        }
        match hit {
            Some(i) if good(&gaia[i]) => { *stat.entry("hip star taken from Gaia").or_default() += 1; continue; }
            Some(i) => { gaia_taken_by_hip[i] = true; *stat.entry("Gaia source replaced by hip").or_default() += 1; }
            None => *stat.entry("hip star without Gaia G<8.5 counterpart").or_default() += 1,
        }
        let f = pb.catalogue_f_nu(Band::G, 10f64.powf(-0.4 * (g_pred - pb.zp_vega[0])));
        push(m, f, grid.assign(t[1], t[2]).0, Route::HipBV);
    }
    println!("hip stars without V-I: {hip_no_colour}");
    for (r, _) in gaia.iter().zip(&gaia_taken_by_hip).filter(|(_, t)| !**t) {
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
