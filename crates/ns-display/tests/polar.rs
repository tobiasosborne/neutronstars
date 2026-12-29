//! Stokes parameters read back from the colours, and the orientation of everything drawn.
mod common;
use common::*;
use ns_display::polar::*;
use ns_display::tone::mask;
use ns_display::{SpectralFrame, StokesFrame};
use proptest::prelude::*;

proptest! {
    #[test]
    fn linear_colour_reads_back(p in 0.0f64..0.5, chi in -1.57f64..1.57) {
        let (q, u) = (p * (2.0 * chi).cos(), p * (2.0 * chi).sin());
        let (c, cut) = linear_colour(q, u, 0.5);
        let b = linear_value(c, 0.5);
        prop_assert!(!cut && (b[0] - q).abs() < 3e-5 && (b[1] - u).abs() < 3e-5, "{q} {u} -> {c:?} -> {b:?}");
    }
    #[test]
    fn circular_colour_reads_back(v in -0.3f64..0.3) {
        let (c, cut) = circular_colour(v, 0.3);
        prop_assert!(!cut && (circular_value(c, 0.3) - v).abs() < 1e-5);
    }
}

#[test]
fn anchors_of_the_code() {
    // Electric vector up, up-left (counter-clockwise by 45 degrees), across, up-right.
    let f = 65535;
    let half = 32768;
    assert_eq!(linear_colour(1.0, 0.0, 1.0).0, [f, 0, 0]);
    assert_eq!(linear_colour(0.0, 1.0, 1.0).0, [half, f, 0]);
    assert_eq!(linear_colour(-1.0, 0.0, 1.0).0, [0, f, f]);
    assert_eq!(linear_colour(0.0, -1.0, 1.0).0, [half, 0, f]);
    assert_eq!(linear_colour(0.0, 0.0, 1.0).0, [f; 3]);
    assert_eq!(circular_colour(0.2, 0.2).0, [f, 0, 0]);
    assert_eq!(circular_colour(-0.2, 0.2).0, [0, 0, f]);
    assert!(linear_colour(0.3, 0.0, 0.2).1 && circular_colour(-0.3, 0.2).1);
}

/// A radially polarised disc: `chi` is the direction from the centre.
fn disc(n: usize) -> (SpectralFrame, StokesFrame) {
    let p = projector();
    let new = || SpectralFrame::new(n, n, p.nodes_hz()).unwrap();
    let (mut i, mut s) = (new(), StokesFrame { q: new(), u: new(), v: new() });
    let c = n as f64 / 2.0;
    for y in 0..n {
        for x in 0..n {
            let (dx, up) = (x as f64 + 0.5 - c, c - y as f64 - 0.5);
            let r = dx.hypot(up) / c;
            if r < 0.9 {
                let chi = (-dx).atan2(up);
                for k in 0..4 {
                    let b = 1e-3 * (k + 1) as f64;
                    let at = y * n + x;
                    i.plane_mut(k)[at] = b as f32;
                    s.q.plane_mut(k)[at] = (b * 0.4 * r * (2.0 * chi).cos()) as f32;
                    s.u.plane_mut(k)[at] = (b * 0.4 * r * (2.0 * chi).sin()) as f32;
                    s.v.plane_mut(k)[at] = (b * 0.1 * dx / c) as f32;
                }
            }
        }
    }
    (i, s)
}

/// Every pixel of the panels gives back `Q/I`, `U/I`, `V/I`, and the panel of a radial field looks like the legend.
#[test]
fn panels_and_legend_agree() {
    let n = 120;
    let (i, s) = disc(n);
    let img = StokesImage::luminous(&projector(), &i, &s).unwrap();
    let lin = linear_panel(&img, 0.4, 0.0).unwrap();
    let cir = circular_panel(&img, 0.1, 0.0).unwrap();
    let mut worst = 0.0f64;
    for k in 0..n * n {
        let v = img.s[k].map(|v| v as f64);
        if v[0] == 0.0 {
            assert_eq!((lin.code[k], lin.mask[k]), ([0; 3], mask::CLIPPED_LOW));
            continue;
        }
        let l = linear_value(lin.code[k], 0.4);
        let c = circular_value(cir.code[k], 0.1);
        worst = worst.max((l[0] - v[1] / v[0]).abs()).max((l[1] - v[2] / v[0]).abs()).max((c - v[3] / v[0]).abs());
    }
    println!("largest error of Q/I, U/I, V/I read from the colours: {worst:.1e}");
    assert!(worst < 3e-5);
    // Legend: same field drawn by the wheel, p_max at the rim.
    let mut wheel = linear_panel(&img, 0.4, 1e30).unwrap().into_image();
    linear_legend(&mut wheel, 60, 50, 48, 1, 0.4);
    let mut out = 0.0f64;
    for (dx, dy) in [(0i32, -30i32), (0, 30), (30, 0), (-30, 0), (-20, -20), (20, -20), (5, -11)] {
        let a = linear_value(wheel.code[((50 + dy) * 120 + 60 + dx) as usize], 0.4);
        let (chi, p) = ((-dx as f64).atan2(-dy as f64), (dx as f64).hypot(dy as f64) / 48.0 * 0.4);
        out = out.max((a[0] - p * (2.0 * chi).cos()).abs()).max((a[1] - p * (2.0 * chi).sin()).abs());
    }
    println!("legend against its own definition: {out:.1e}");
    assert!(out < 3e-5);
}

#[test]
fn ticks_lie_along_the_electric_vector() {
    let n = 120;
    let (i, s) = disc(n);
    let img = StokesImage::luminous(&projector(), &i, &s).unwrap();
    let mut pic = linear_panel(&img, 0.4, 1e30).unwrap().into_image();
    ticks(&mut pic, &img, 40, 0.4, 0.0).unwrap();
    let lit = |x: usize, y: usize| pic.code[y * n + x][0] > 40000;
    // Block above the centre: vertical tick. Block to the right: horizontal. Upper left: a diagonal towards it.
    assert!(lit(60, 14) && lit(60, 26) && !lit(50, 20));
    assert!(lit(94, 60) && lit(106, 60) && !lit(100, 50));
    assert!(lit(16, 16) && lit(24, 24) && !lit(16, 24));
    assert!(pic.mask[20 * n + 60] == mask::OVERLAY);
}

#[test]
fn more_polarised_light_than_light_is_refused() {
    let (i, mut s) = disc(20);
    s.q.plane_mut(0)[10 * 20 + 10] = 1.0;
    let e = StokesImage::luminous(&projector(), &i, &s).unwrap_err().to_string();
    println!("{e}");
    assert!(e.contains("(10, 10)"));
}
