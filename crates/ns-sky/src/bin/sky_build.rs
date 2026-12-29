//! The deep sky: every source of the reduced Gaia archive, re-projected one by
//! one. Sources brighter than the cut at the camera become point records, all
//! others add their light to a HEALPix map of spectral coefficients.
//!
//! usage: sky_build <data> <out> [--cut G] [--seed n] [--sun] [--ns-distance pc]
//!                  [--dlevel l] [--files n] [--name s]
//!        sky_build <data> <root> --build name[:sun][:seed=n][:d=pc] [--build ...] [--cut G] ...
//! The second form writes several skies to <root>/<name> in one pass over the archive;
//! each needs about 0.7 GB of memory. Skies with the same seed share their distances, so
//! list them one after the other.
use ns_sky::{astro::*, basis::Basis, bright, catalogue::*, distance, healpix, hip, photometry::*, prior::*, raw::*, sed::*, sedgrid::*, vec3::*};
use rayon::prelude::*;
use std::collections::BTreeMap;
use std::io::{Read, Write};
use std::path::PathBuf;
use std::sync::Mutex;

const K: usize = DIFFUSE_K;
/// Intrinsic scatter of BP-G about the colour locus, mag (measured on tier 0).
const LOCUS_SCATTER: f64 = 0.03;

struct Spec { name: String, out: PathBuf, sun: bool, seed: Option<u64>, ns_d: f64 }
impl Spec {
    fn parse(s: &str, root: &std::path::Path) -> Self {
        let mut it = s.split(':');
        let name = it.next().unwrap().to_string();
        assert!(!name.is_empty(), "--build {s}: no name");
        let mut v = Self { out: root.join(&name), name, sun: false, seed: None, ns_d: 123.0 };
        for o in it {
            match o.split_once('=') {
                None if o == "sun" => v.sun = true,
                Some(("seed", n)) => v.seed = Some(n.parse().unwrap()),
                Some(("d", d)) => v.ns_d = d.parse().unwrap(),
                _ => panic!("--build {s}: unknown option {o}"),
            }
        }
        v
    }
}

/// One sky under construction.
struct Target { spec: Spec, cam: Vantage, spill: Vec<Mutex<std::io::BufWriter<std::fs::File>>>, maps: Vec<Mutex<Vec<f32>>>, total: Mutex<Tot> }

#[derive(Default, Clone, Copy)]
struct Tot { n: [u64; 6], flux: [f64; 6], clipped: u64, no_g: u64, skipped: u64, rv: u64, far: u64, noplx: u64 }
impl Tot {
    fn add(&mut self, o: &Self) {
        for i in 0..6 { self.n[i] += o.n[i]; self.flux[i] += o.flux[i]; }
        self.clipped += o.clipped; self.no_g += o.no_g; self.skipped += o.skipped; self.rv += o.rv; self.far += o.far; self.noplx += o.noplx;
    }
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    assert!(a.len() >= 2, "usage: sky_build <data> <out> [options]");
    let (data, root) = (PathBuf::from(&a[0]), PathBuf::from(&a[1]));
    let (mut cut, mut dlevel, mut max) = (17.0f64, 10u32, usize::MAX);
    let mut one = Spec { name: "full".into(), out: root.clone(), sun: false, seed: None, ns_d: 123.0 };
    let mut specs = vec![];
    let mut it = a[2..].iter();
    while let Some(o) = it.next() {
        let mut v = || it.next().unwrap_or_else(|| panic!("{o} needs a value"));
        match o.as_str() {
            "--cut" => cut = v().parse().unwrap(),
            "--seed" => one.seed = Some(v().parse().unwrap()),
            "--sun" => one.sun = true,
            "--ns-distance" => one.ns_d = v().parse().unwrap(),
            "--dlevel" => dlevel = v().parse().unwrap(),
            "--files" => max = v().parse().unwrap(),
            "--name" => one.name = v().clone(),
            "--build" => specs.push(Spec::parse(v(), &root)),
            _ => panic!("unknown option {o}"),
        }
    }
    if specs.is_empty() { specs.push(one); }
    for (i, s) in specs.iter().enumerate() { assert!(specs[..i].iter().all(|x| x.out != s.out), "two skies in {}", s.out.display()); }
    let t0 = std::time::Instant::now();
    let pb = Passbands::load(&data.join("calib")).unwrap();
    let w = BandWeights::new(&pb);
    let grid = SedGrid::load(&data.join("sed")).unwrap();
    let prior = Prior::load(&data.join("prior.bin")).unwrap();
    let quant = |id: u64, seed: Option<u64>| seed.map_or(0.5, |s| uniform(id, s));

    // Shape table: Sun, grid
    let (sx, sy) = read_calspec(&data.join("calib/sun_reference_stis_002.fits")).unwrap();
    let sf = from_f_lambda(&sx, &sy);
    let sg = w.mean(Band::G, &sf);
    let mut shapes: Vec<f32> = sf.iter().map(|v| (v / sg) as f32).collect();
    shapes.extend(&grid.shapes);
    let n_sed = shapes.len() / N_NU;
    let basis = Basis::new(&grid, &w);
    let coef: Vec<[f32; K]> = shapes.par_chunks(N_NU).map(|s| {
        let m = |b: Band| w.w[b as usize].iter().zip(s).map(|(a, x)| a * *x as f64).sum::<f64>();
        // cells without a spectrum of their own are never assigned
        if m(Band::G) > 0.0 { basis.split(m(Band::Bp), m(Band::Rp)).map(|x| x as f32) } else { [0.0; K] }
    }).collect();

    let near: Vec<RawSource> = bytemuck::pod_collect_to_vec(&std::fs::read(data.join("near_hip.raw")).unwrap());
    let hips = hip::load(&data.join("tier0")).unwrap();
    let mrg = bright::merge(&pb, &hips, &hip::load_xmatch(&data.join("tier0")).unwrap(), &near);
    println!("Hipparcos merge: {:?}; relation from {} stars, scatter {:.4?}", mrg.stat, mrg.relation.n, mrg.relation.scatter);

    let mut files: Vec<PathBuf> = std::fs::read_dir(data.join("raw")).unwrap().map(|e| e.unwrap().path()).filter(|p| p.extension().is_some_and(|x| x == "raw")).collect();
    files.sort();
    files.truncate(max);

    let g_flux = |g: f64| pb.catalogue_f_nu(Band::G, 10f64.powf(-0.4 * (g - pb.zp_vega[0])));
    let cut_flux = g_flux(cut);
    let kg = pb.catalogue_f_nu(Band::G, 1.0);
    let enc = Encoder::new();
    const NB: usize = 48;
    let per = healpix::npix(LEVEL) / NB;
    let npd = healpix::npix(dlevel);
    const STRIPE: usize = 4096;
    let targets: Vec<Target> = specs.into_iter().map(|spec| {
        std::fs::create_dir_all(&spec.out).unwrap();
        // a finished catalogue is marked by meta.txt; do not leave an old one next to new data
        if spec.out.join("meta.txt").exists() { std::fs::remove_file(spec.out.join("meta.txt")).unwrap(); }
        let cam = if spec.sun { Vantage::sun() } else { Rxj1856 { distance: spec.ns_d, vr: 0.0 }.vantage() };
        let spill = (0..NB).map(|b| Mutex::new(std::io::BufWriter::with_capacity(1 << 18, std::fs::File::create(spec.out.join(format!("spill{b}.tmp"))).unwrap()))).collect();
        let maps = (0..npd.div_ceil(STRIPE)).map(|_| Mutex::new(vec![0f32; STRIPE * K])).collect();
        Target { spec, cam, spill, maps, total: Mutex::new(Tot::default()) }
    }).collect();
    let omega = healpix::pixel_area(dlevel);

    // Common last step for a source: project, then point or diffuse.
    struct Sink<'a> { pts: Vec<Vec<(u32, Record)>>, dif: Vec<(u32, u16, f32)>, t: Tot, cam: &'a Vantage, enc: &'a Encoder, cut_flux: f64, dlevel: u32, per: usize }
    impl Sink<'_> {
        fn put(&mut self, m: &Motion, f_sun: f64, sed: u16, route: Route) {
            let b0 = norm(m.b0);
            let s = self.cam.see(m);
            let f = f_sun * Vantage::flux_factor(b0, &s);
            if f >= self.cut_flux {
                let (c, r) = self.enc.encode(&Entry { dir: s.dir, flux_g: f, sed, distance_pc: s.dist, route });
                self.pts[c as usize / self.per].push((c, r));
                self.t.n[route as usize] += 1;
                self.t.flux[route as usize] += f;
            } else {
                self.dif.push((healpix::vec2pix(self.dlevel, s.dir) as u32, sed, f as f32));
                self.t.n[5] += 1;
                self.t.flux[5] += f;
            }
        }
    }
    let sinks = || -> Vec<Sink> { targets.iter().map(|t| Sink { pts: vec![vec![]; NB], dif: vec![], t: Tot::default(), cam: &t.cam, enc: &enc, cut_flux, dlevel, per }).collect() };
    // Counts that do not depend on the camera.
    let common = Mutex::new(Tot::default());
    let flush = |tg: &Target, mut s: Sink| {
        for (b, v) in s.pts.iter().enumerate().filter(|(_, v)| !v.is_empty()) {
            let raw: Vec<u8> = v.iter().flat_map(|(c, r)| { let mut x = [0u8; 20]; x[..4].copy_from_slice(&c.to_le_bytes()); x[4..].copy_from_slice(bytemuck::bytes_of(r)); x }).collect();
            tg.spill[b].lock().unwrap().write_all(&raw).unwrap();
        }
        s.dif.sort_unstable_by_key(|x| x.0);
        for g in s.dif.chunk_by(|a, b| a.0 as usize / STRIPE == b.0 as usize / STRIPE) {
            let mut m = tg.maps[g[0].0 as usize / STRIPE].lock().unwrap();
            for (p, sed, f) in g {
                let o = (*p as usize % STRIPE) * K;
                for (d, c) in m[o..o + K].iter_mut().zip(&coef[*sed as usize]) { *d += f * c; }
            }
        }
        tg.total.lock().unwrap().add(&s.t);
    };

    files.par_iter().for_each(|p| {
        let recs: Vec<RawSource> = bytemuck::pod_collect_to_vec(&std::fs::read(p).unwrap_or_else(|e| panic!("{}: {e}", p.display())));
        let (mut s, mut n) = (sinks(), Tot::default());
        for r in &recs {
            if !(r.flux_g > 0.0) { n.no_g += 1; continue; }
            if !mrg.skip.is_empty() && r.flux_g > 1e4 && mrg.skip.contains(&r.source_id) { n.skipped += 1; continue; }
            let g = pb.vega_mag(Band::G, r.flux_g as f64);
            let know = prior.knowledge(r, g);
            let far = is_extragalactic(r);
            n.far += far as u64;
            n.noplx += r.parallax.is_nan() as u64;
            let (pa, pd, vr) = if r.parallax.is_nan() || far { (0.0, 0.0, 0.0) } else { (r.pmra as f64, r.pmdec as f64, bright::vr_or_zero(r)) };
            n.rv += (vr != 0.0) as u64;
            let [cm, cs] = prior.colour[cell_of(r.source_id) * N_BIN + g_bin(g)].map(|x| x as f64);
            let (c, off, route) = if r.flux_bp > 0.0 && r.flux_rp > 0.0 {
                let (b, rp) = (pb.vega_mag(Band::Bp, r.flux_bp as f64), pb.vega_mag(Band::Rp, r.flux_rp as f64));
                let (eb, er) = (1.0857 * (r.err_bp / r.flux_bp) as f64, 1.0857 * (r.err_rp / r.flux_rp) as f64);
                // Gaussian prior (cell, G) times Gaussian measurement
                let (v, s2) = (eb * eb + er * er, cs * cs);
                let c = cm + (b - rp - cm) * s2 / (s2 + v);
                let l2 = LOCUS_SCATTER * LOCUS_SCATTER;
                (c, (b - g - grid.locus.at(b - rp)) * l2 / (l2 + v), Route::Bands)
            } else { (cm, 0.0, Route::GOnly) };
            let (sed, fit) = grid.assign(c, grid.locus.at(c) + off);
            n.clipped += (fit == Fit::Clipped) as u64;
            let mut last: Option<(Option<u64>, Motion)> = None;
            for (tg, s) in targets.iter().zip(&mut s) {
                let seed = tg.spec.seed;
                if last.as_ref().is_none_or(|(l, _)| *l != seed) {
                    let d = 1e3 * know.quantile(quant(r.source_id, seed));
                    last = Some((seed, Motion::new(r.ra * DEG, r.dec * DEG, d, pa * MAS, pd * MAS, vr)));
                }
                s.put(&last.as_ref().unwrap().1, kg * r.flux_g as f64, sed, route);
            }
        }
        common.lock().unwrap().add(&n);
        targets.iter().zip(s).for_each(|(t, s)| flush(t, s));
    });
    println!("projected {} files in {:.1} s", files.len(), t0.elapsed().as_secs_f64());
    let common = *common.lock().unwrap();

    for (tg, mut s) in targets.iter().zip(sinks()) {
        let Spec { name, out, sun, seed, ns_d } = &tg.spec;
        println!("--- {name}");
        for h in &mrg.stars {
            // nearest filled magnitude bin of the Gaia prior; bright stars dominate by likelihood
            let l = prior.scale[cell_of(healpix::vec2pix(12, triad(h.ra, h.dec).2) << 35) * N_BIN + g_bin(h.g)] as f64;
            let d = 1e3 * distance::posterior(h.plx, h.e_plx, l).quantile(quant(h.hip as u64, *seed));
            let m = Motion::new(h.ra, h.dec, d, h.pmra * MAS, h.pmdec * MAS, 0.0).at_epoch(bright::HIP_EPOCH_GAP);
            s.put(&m, g_flux(h.g), grid.assign(h.bp_rp, h.bp_g).0, Route::HipBV);
        }
        let mut meta = BTreeMap::from([("name".to_string(), name.clone())]);
        if !*sun {
            let m = Motion { b0: [0.0; 3], v: [0.0; 3] };
            let seen = tg.cam.see(&m);
            let f = sg * (AU_M / PC_M / seen.dist).powi(2) * seen.doppler;
            let (c, r) = enc.encode(&Entry { dir: seen.dir, flux_g: f, sed: 0, distance_pc: seen.dist, route: Route::SunMeasured });
            s.pts[c as usize / per].push((c, r));
            s.t.n[4] += 1;
            s.t.flux[4] += f;
            println!("Sun: G {:.4} at RA {:.5} Dec {:+.5}", pb.vega_mag(Band::G, pb.electron_flux(Band::G, f)), radec(seen.dir).0 / DEG, radec(seen.dir).1 / DEG);
            meta.insert("sun_dir".into(), format!("{:.17} {:.17} {:.17}", seen.dir[0], seen.dir[1], seen.dir[2]));
        }
        flush(tg, s);

        // Points: sort each spill bucket by cell, then flux.
        tg.spill.iter().for_each(|m| m.lock().unwrap().flush().unwrap());
        let mut stars = std::io::BufWriter::new(std::fs::File::create(out.join("stars.bin")).unwrap());
        let mut off = vec![0u64; healpix::npix(LEVEL) + 1];
        let (mut n_pts, mut f_pts) = (0u64, 0.0f64);
        for b in 0..NB {
            let p = out.join(format!("spill{b}.tmp"));
            let mut raw = vec![];
            std::fs::File::open(&p).unwrap().read_to_end(&mut raw).unwrap();
            let mut v: Vec<(u32, Record)> = raw.chunks_exact(20).map(|x| (u32::from_le_bytes(x[..4].try_into().unwrap()), bytemuck::pod_read_unaligned(&x[4..]))).collect();
            drop(raw);
            v.par_sort_unstable_by(|a, b| a.0.cmp(&b.0).then(b.1.flux.total_cmp(&a.1.flux)).then(a.1.x.cmp(&b.1.x)).then(a.1.y.cmp(&b.1.y)));
            for (c, r) in &v {
                off[*c as usize + 1] += 1;
                f_pts += r.flux as f64;
                stars.write_all(bytemuck::bytes_of(r)).unwrap();
            }
            n_pts += v.len() as u64;
            std::fs::remove_file(&p).unwrap();
        }
        stars.flush().unwrap();
        for i in 0..off.len() - 1 { off[i + 1] += off[i]; }
        std::fs::write(out.join("cells.bin"), bytemuck::cast_slice(&off)).unwrap();
        std::fs::write(out.join("sed.bin"), bytemuck::cast_slice(&shapes)).unwrap();

        // Diffuse: surface brightness = flux / pixel area
        let mut dif = std::io::BufWriter::with_capacity(1 << 20, std::fs::File::create(out.join("diffuse.bin")).unwrap());
        let gk: Vec<f64> = (0..K).map(|k| (0..N_NU).map(|i| w.w[0][i] * basis.rows[k * N_NU + i]).sum()).collect();
        let mut f_dif = 0.0;
        for (i, m) in tg.maps.iter().enumerate() {
            let mut m = std::mem::take(&mut *m.lock().unwrap());
            m.truncate((npd - i * STRIPE).min(STRIPE) * K);
            f_dif += m.chunks(K).map(|c| c.iter().zip(&gk).map(|(a, b)| *a as f64 * b).sum::<f64>()).sum::<f64>();
            m.iter_mut().for_each(|v| *v = (*v as f64 / omega) as f32);
            dif.write_all(bytemuck::cast_slice(&m)).unwrap();
        }
        dif.flush().unwrap();
        std::fs::write(out.join("basis.bin"), bytemuck::cast_slice(&basis.rows.iter().map(|x| *x as f32).collect::<Vec<_>>())).unwrap();

        let mut t = *tg.total.lock().unwrap();
        t.add(&common);
        println!("tier                    sources        <F_nu>_G sum (erg/s/cm2/Hz)");
        for (i, n) in ["XpOwn", "Bands", "HipBV", "GOnly", "Sun", "diffuse"].iter().enumerate() { println!("  {n:10} {:18} {:.6e}", t.n[i], t.flux[i]); }
        println!("  colours off the grid {}, no G flux (dropped) {}, replaced by hip {}, with radial velocity {}, at infinity {}, without parallax {}", t.clipped, t.no_g, t.skipped, t.rv, t.far, t.noplx);
        let (want_p, want_d): (f64, f64) = (t.flux[..5].iter().sum(), t.flux[5]);
        println!("light budget: points on disk {f_pts:.8e} vs {want_p:.8e} ({:+.1e}); diffuse map {f_dif:.8e} vs {want_d:.8e} ({:+.1e}), tolerance 1e-3", f_pts / want_p - 1.0, f_dif / want_d - 1.0);
        assert_eq!(n_pts, t.n[..5].iter().sum::<u64>());
        assert!((f_pts / want_p - 1.0).abs() < 1e-3 && (f_dif / want_d - 1.0).abs() < 1e-3, "light budget does not close");

        meta.extend([
            ("version".to_string(), VERSION.to_string()), ("n_stars".into(), n_pts.to_string()), ("n_sed".into(), n_sed.to_string()),
            ("extent".into(), format!("{:e}", cell_extent(LEVEL))), ("diffuse_level".into(), dlevel.to_string()), ("point_cut_g".into(), cut.to_string()),
            ("sources_total".into(), (n_pts + t.n[5]).to_string()), ("files".into(), files.len().to_string()),
            ("distance_seed".into(), seed.map_or("median".into(), |s| s.to_string())),
            ("vantage".into(), if *sun { "Sun, J2016.0 (identity test)".into() } else { format!("RX J1856.5-3754, d = {ns_d} pc, v_r = 0 assumed, J2016.0 light cone, star rest frame") }),
        ]);
        write_meta(out, &meta).unwrap();
        println!("done in {:.1} s: {n_pts} points, {} in the diffuse map", t0.elapsed().as_secs_f64(), t.n[5]);
    }
}
