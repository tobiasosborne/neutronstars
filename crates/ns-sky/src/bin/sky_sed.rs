//! The SED grid: Gaia's own colour locus, HST spectra as bases, every cell
//! solved for its exact G, BP, RP. usage: sky_sed <data dir (.../big/sky)>
use ns_sky::{photometry::*, raw, sed::*, sedgrid::*, template::*};

fn main() {
    let data = std::path::PathBuf::from(std::env::args().nth(1).expect("usage: sky_sed <data>"));
    let pb = Passbands::load(&data.join("calib")).unwrap();
    let w = BandWeights::new(&pb);
    let vega = |b, f: f32| pb.vega_mag(b, f as f64);
    // colour locus from Gaia's own unsaturated bright stars
    let mut pairs = vec![];
    for k in 0..7 {
        let f = std::fs::File::open(data.join(format!("tier0/gaia_bright_{k}.csv"))).unwrap();
        raw::read_csv(std::io::BufReader::new(f), |r| {
            if r.flux_g > 0.0 && r.flux_bp > 0.0 && r.flux_rp > 0.0 && vega(Band::G, r.flux_g) > 6.0 {
                let b = vega(Band::Bp, r.flux_bp);
                pairs.push((b - vega(Band::Rp, r.flux_rp), b - vega(Band::G, r.flux_g)));
            }
            Ok(())
        }).unwrap();
    }
    let locus = Locus::measure(&pairs);
    println!("locus: {} stars, {} bins, BP-RP {:.2}..{:.2}", pairs.len(), locus.c.len(), locus.c[0], locus.c.last().unwrap());
    let lib = Library::load(&data.join("calib"), &w, &pb).unwrap();
    println!("library: {} HST spectra, BP-RP {:.2}..{:.2}; {} files without the full passband range; {} samples <= 0 left out",
        lib.spectra.len(), lib.spectra[0].c, lib.spectra.last().unwrap().c, lib.partial, lib.dropped);
    let off = |s: &Spectrum| s.bp_g - locus.at(s.c);
    let mut d: Vec<f64> = lib.spectra.iter().map(off).collect();
    d.sort_by(f64::total_cmp);
    println!("library BP-G minus Gaia locus, mag: 5/50/95 % {:+.4} {:+.4} {:+.4}", d[d.len() / 20], d[d.len() / 2], d[d.len() * 19 / 20]);
    let t = std::time::Instant::now();
    let grid = SedGrid::build(&w, &pb, locus, (lib.spectra[0].c, lib.spectra.last().unwrap().c), |c, o| lib.base(c, o, None));
    println!("SED grid: {} shapes, {} unsolvable cells aliased, {:.1} s", NC * ND, grid.unsolved, t.elapsed().as_secs_f64());
    grid.save(&data.join("sed")).unwrap();
}
