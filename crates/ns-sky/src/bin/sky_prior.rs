//! Pass 0: priors, zero point, source counts, Hipparcos neighbours.
//! usage: sky_prior <data dir> [max files]
use ns_sky::{astro::*, healpix, hip, photometry::*, prior::*, raw::*, vec3::*};
use rayon::prelude::*;
use std::collections::HashSet;
use std::sync::Mutex;

/// Galactic pole in ICRS (IAU 1958 system as used by Gaia/Hipparcos): 192.85948, +27.12825 deg.
/// Only used to label |b| < 10 deg in a printed table.
const NGP: [f64; 2] = [192.85948, 27.12825];

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let data = std::path::PathBuf::from(a.get(1).expect("usage: sky_prior <data> [max files]"));
    let max: usize = a.get(2).map_or(usize::MAX, |s| s.parse().unwrap());
    let pb = Passbands::load(&data.join("calib")).unwrap();
    let mut files: Vec<_> = std::fs::read_dir(data.join("raw")).unwrap().map(|e| e.unwrap().path()).filter(|p| p.extension().is_some_and(|x| x == "raw")).collect();
    files.sort();
    files.truncate(max);
    let pole = triad(NGP[0] * DEG, NGP[1] * DEG).2;

    // Level-12 pixels around every Hipparcos star at J2016: candidates for matching.
    let hips = hip::load(&data.join("tier0")).unwrap();
    let ids: HashSet<u64> = hip::load_xmatch(&data.join("tier0")).unwrap().values().copied().collect();
    let mut pix = HashSet::new();
    for h in &hips {
        let m = Motion::new(h.ra, h.dec, 100.0, h.pmra * MAS, h.pmdec * MAS, 0.0).at_epoch(24.75);
        pix.extend(hip::pixels_around(unit(m.b0), 3000.0 * MAS));
    }

    struct Acc { s: Samples, c: Counts, q: [Vec<Vec<(f32, f32)>>; 2], near: Vec<RawSource>, n: [u64; 4] }
    let acc = Mutex::new(Acc { s: Samples::default(), c: Counts::default(), q: [vec![vec![]; N_BIN], vec![vec![]; N_BIN]], near: vec![], n: [0; 4] });
    files.par_iter().for_each(|p| {
        let b = std::fs::read(p).unwrap_or_else(|e| panic!("{}: {e}", p.display()));
        let recs: Vec<RawSource> = bytemuck::pod_collect_to_vec(&b);
        let (mut c, mut near, mut n) = (Counts::default(), vec![], [0u64; 4]);
        let mut rows = Vec::with_capacity(recs.len());
        for r in &recs {
            n[0] += 1;
            let hp = r.source_id >> 35;
            if ids.contains(&r.source_id) || pix.contains(&hp) { near.push(*r); }
            if !(r.flux_g > 0.0) { n[1] += 1; continue; }
            let g = pb.vega_mag(Band::G, r.flux_g as f64);
            let colour = if r.flux_bp > 0.0 && r.flux_rp > 0.0 && r.err_bp < 0.2 * r.flux_bp && r.err_rp < 0.2 * r.flux_rp {
                pb.vega_mag(Band::Bp, r.flux_bp as f64) - pb.vega_mag(Band::Rp, r.flux_rp as f64)
            } else { f64::NAN };
            // latitude from the pixel centre is enough for a two-class label
            let u = healpix::pix2vec(12, hp);
            c.add(g, r.flux_g as f64, dot(u, pole).abs() > (10.0 * DEG).sin());
            rows.push((g, colour, *r));
        }
        let mut a = acc.lock().unwrap();
        for (g, colour, r) in &rows {
            if is_extragalactic(r) {
                n[2] += 1;
                // Zero-point sample: away from the plane and with no proper motion at the
                // 3 sigma level (pm errors are close to the parallax error), because the
                // candidate list alone is about half stars.
                if !r.parallax.is_nan() && r.flags & flag::QSO_CANDIDATE != 0 && r.pmra.hypot(r.pmdec) < 3.0 * r.parallax_error
                    && dot(healpix::pix2vec(12, r.source_id >> 35), pole).abs() > 0.342 {
                    a.q[(r.flags & flag::SIX_PARAM != 0) as usize][g_bin(*g)].push((r.parallax, r.parallax_error));
                }
            } else { a.s.add(r, *g, *colour); }
        }
        a.c.merge(&c);
        a.near.extend(near);
        (0..4).for_each(|i| a.n[i] += n[i]);
    });
    let a = acc.into_inner().unwrap();
    println!("{} files, {} sources, {} without G flux, {} placed at infinity", files.len(), a.n[0], a.n[1], a.n[2]);
    let zero = Prior::zero_point(&a.q);
    println!("quasar parallax zero point, uas, by G bin (<9, 9.. 21+):");
    for t in 0..2 {
        println!("  {}-parameter: {}", 5 + t, (0..N_BIN).map(|b| format!("{:.1}({})", zero[t][b] * 1e3, a.q[t][b].len())).collect::<Vec<_>>().join(" "));
    }
    let t0 = std::time::Instant::now();
    let p = Prior::fit(&a.s, zero);
    println!("EM prior for {} (cell, G) bins in {:.1} s", N_CELL * N_BIN, t0.elapsed().as_secs_f64());
    for b in 0..N_BIN {
        let mut l: Vec<f32> = (0..N_CELL).map(|c| p.scale[c * N_BIN + b]).collect();
        l.sort_by(f32::total_cmp);
        let mut c: Vec<f32> = (0..N_CELL).map(|c| p.colour[c * N_BIN + b][0]).collect();
        c.sort_by(f32::total_cmp);
        println!("  G {:>2}: L 5/50/95 % over cells {:.3} {:.3} {:.3} kpc; median BP-RP {:.2} {:.2} {:.2}", b + 8, l[N_CELL / 20], l[N_CELL / 2], l[N_CELL * 19 / 20], c[N_CELL / 20], c[N_CELL / 2], c[N_CELL * 19 / 20]);
    }
    p.save(&data.join("prior.bin")).unwrap();
    std::fs::write(data.join("near_hip.raw"), bytemuck::cast_slice(&a.near)).unwrap();
    println!("{} Gaia sources near Hipparcos stars", a.near.len());

    // Cut table: pixel noise left by sources fainter than the cut, for a 1 arcmin^2 pixel.
    let omega = [4.0 * std::f64::consts::PI * (10.0 * DEG).sin(), 4.0 * std::f64::consts::PI * (1.0 - (10.0 * DEG).sin())];
    let px = (DEG / 60.0).powi(2);
    println!("cut G | N brighter | plane: diffuse share of light, rms/total per arcmin^2 | |b|>10: same");
    for cut in (48..=84).step_by(2) {
        let n: f64 = a.c.n[..cut].iter().map(|x| x[0] + x[1]).sum();
        let cols: Vec<String> = (0..2).map(|h| {
            let tot: f64 = a.c.f.iter().map(|x| x[h]).sum();
            let (f, f2) = (a.c.f[cut..].iter().map(|x| x[h]).sum::<f64>(), a.c.f2[cut..].iter().map(|x| x[h]).sum::<f64>());
            // Poisson: var(sum f) = sum f^2 * (pixel / region); background = the unresolved total
            // of sources fainter than G = 12, i.e. what one sees between the visible stars
            let bg: f64 = a.c.f[48..].iter().map(|x| x[h]).sum::<f64>() * px / omega[h];
            format!("{:6.2}% {:7.3}%", 100.0 * f / tot, 100.0 * (f2 * px / omega[h]).sqrt() / bg)
        }).collect();
        println!("{:5.1} {:12.0}  {}  {}", cut as f64 / 4.0, n, cols[0], cols[1]);
    }
}
