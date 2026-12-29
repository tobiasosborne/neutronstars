//! The glare operator: f32 code against its f64 elements, and those against the exact kernel.

use std::path::Path;
use std::sync::LazyLock;

use ns_display::observer::planck_over_t;
use ns_display::{Camera, Glare, Projector, SpectralFrame};

static PROJ: LazyLock<Projector> =
    LazyLock::new(|| Projector::standard(Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/../../refs"))).unwrap());

fn build(w: usize, h: usize) -> Glare {
    // The pixel of a 3840-wide frame, whatever the size.
    Glare::build(&Camera::standard(3840), &PROJ, w, h).unwrap()
}

/// An impulse anywhere, the frame's corners included, returns the operator's elements.
#[test]
fn impulses_return_the_elements() {
    let (w, h) = (411usize, 233usize);
    let g = build(w, h);
    let mut ws = g.workspace();
    let mut out = ns_display::XyzFrame::new(w, h);
    let mut worst = 0.0f64;
    for (sx, sy, p) in [(0usize, 0usize, 0usize), (410, 232, 1), (200, 97, 2), (383, 101, 3), (384, 96, 0), (17, 230, 1)] {
        let mut f = SpectralFrame::new(w, h, PROJ.nodes_hz()).unwrap();
        f.plane_mut(p)[sy * w + sx] = 3.0;
        g.apply_into(&f, &mut ws, &mut out).unwrap();
        for y in (0..h).step_by(3).chain([h - 1]) {
            for x in (0..w).step_by(5).chain([w - 1, sx]) {
                let e = g.element(sx as i64, sy as i64, x as i64 - sx as i64, y as i64 - sy as i64);
                // Single planes can be negative; compare with the size of the element of the brightest plane.
                for c in 0..3 {
                    let scale = 3.0 * e[c].iter().fold(0.0f64, |a, b| a.max(b.abs()));
                    let d = (out.planes[c][y * w + x] as f64 - 3.0 * e[c][p]).abs() / scale;
                    assert!(d < 2e-4, "source ({sx},{sy}) plane {p} at ({x},{y}) component {c}: off by {d:e}");
                    worst = worst.max(d);
                }
            }
        }
    }
    println!("largest f32 error against the f64 element: {worst:.1e}");
}

/// Two blackbodies 15 decades apart in one frame, compared with direct summation.
#[test]
fn fifteen_decades_side_by_side() {
    let (w, h) = (320usize, 200usize);
    let g = build(w, h);
    let cert = g.certify();
    println!("{cert:?} total {:.2e}; fit residual {:?}", cert.total(), g.fit_residual());
    assert!(cert.total() < 8e-3);
    let src = [(40i64, 60i64, 1.0, 1.0 / 5e5), (41, 60, 0.7, 1.0 / 5e5), (290, 150, 1e-15, 1.0 / 3500.0)];
    let mut f = SpectralFrame::new(w, h, PROJ.nodes_hz()).unwrap();
    for (x, y, a, u) in src {
        for p in 0..4 {
            f.plane_mut(p)[y as usize * w + x as usize] = (a * planck_over_t(PROJ.nodes_hz()[p], u)) as f32;
        }
    }
    let out = g.apply(&f).unwrap();
    out.check().unwrap();
    let mut worst = 0.0f64;
    for at in [(40, 60), (42, 60), (40, 63), (55, 70), (120, 10), (289, 150), (290, 150), (0, 0), (319, 199), (0, 199)] {
        let want = g.exact(&src, at);
        let got = out.at(at.0 as usize, at.1 as usize);
        let e: Vec<f64> = (0..3).map(|c| got[c] as f64 / want[c] - 1.0).collect();
        println!("{at:?}: Y = {:.4e} exact {:.4e}; errors {:+.1e} {:+.1e} {:+.1e}", got[1], want[1], e[0], e[1], e[2]);
        worst = e.iter().fold(worst, |a, b| a.max(b.abs()));
    }
    println!("worst {worst:.2e}, certificate {:.2e}", cert.total());
    assert!(worst <= cert.total());
}

#[test]
fn bad_input_is_refused() {
    let g = build(64, 48);
    let mut f = SpectralFrame::new(64, 48, PROJ.nodes_hz()).unwrap();
    f.plane_mut(2)[5 * 64 + 7] = f32::NAN;
    let e = g.apply(&f).unwrap_err().to_string();
    println!("{e}");
    assert!(e.contains("plane 2") && e.contains("(7, 5)"));
    f.plane_mut(2)[5 * 64 + 7] = -1.0;
    assert!(g.apply(&f).is_err());
    let f = SpectralFrame::new(64, 48, &[1e14, 2e14, 3e14, 4e14]).unwrap();
    assert!(g.apply(&f).is_err());
    assert!(g.apply(&SpectralFrame::new(48, 64, PROJ.nodes_hz()).unwrap()).is_err());
}
