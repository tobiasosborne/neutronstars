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
    assert!(!linear_colour(1.0, 0.0, 1.0).1 && !circular_colour(0.2, 0.2).1 && !circular_colour(-0.2, 0.2).1);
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

/// Fully polarised light passes, with the rounding of f32; a hundredth of a percent more does not.
#[test]
fn full_polarisation_is_the_limit() {
    let n = 4;
    let p = projector();
    let build = |light: f64, q: f64, u: f64, v: f64| {
        let new = |a: f64| {
            let mut f = SpectralFrame::new(n, n, p.nodes_hz()).unwrap();
            (0..4).for_each(|k| f.plane_mut(k).fill((a * light) as f32));
            f
        };
        StokesImage::luminous(&p, &new(1.0), &StokesFrame { q: new(q), u: new(u), v: new(v) })
    };
    let third = 1.0 / 3f64.sqrt();
    for dir in [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, -1.0], [third, -third, third]] {
        for light in [1e-3, 1e-30] {
            let at = |s: f64| build(light, s * dir[0], s * dir[1], s * dir[2]);
            assert!(at(1.0).is_ok() && at(1.0001).is_err(), "{dir:?} at {light:e}");
        }
    }
}

#[test]
fn mismatched_input_is_refused() {
    let p = projector();
    let (i, s) = disc(20);
    let small = SpectralFrame::new(20, 19, p.nodes_hz()).unwrap();
    let other = SpectralFrame::new(20, 20, &[1e14, 2e14, 3e14, 4e14]).unwrap();
    for f in [small, other] {
        let bad = [
            StokesFrame { q: f.clone(), ..s.clone() },
            StokesFrame { u: f.clone(), ..s.clone() },
            StokesFrame { v: f.clone(), ..s.clone() },
        ];
        for (b, name) in bad.iter().zip(["Q", "U", "V"]) {
            let e = StokesImage::luminous(&p, &i, b).unwrap_err().to_string();
            assert!(e.contains(&format!("{name}: 20 x")), "{e}");
        }
    }
    let img = StokesImage::luminous(&p, &i, &s).unwrap();
    for bad in [0.0, -0.1, 1.01, f64::NAN] {
        assert!(linear_panel(&img, bad, 0.0).is_err() && circular_panel(&img, bad, 0.0).is_err());
    }
    let mut pic = linear_panel(&img, 1.0, 0.0).unwrap().into_image();
    ticks(&mut pic, &img, 4, 1.0, 0.0).unwrap();
    assert!(ticks(&mut pic, &img, 3, 1.0, 0.0).is_err() && ticks(&mut pic, &img, 4, 0.0, 0.0).is_err());
    let mut wide = linear_panel(&StokesImage::luminous(&p, &disc(24).0, &disc(24).1).unwrap(), 1.0, 0.0).unwrap().into_image();
    assert!(ticks(&mut wide, &img, 4, 1.0, 0.0).is_err());
}

/// Rows and columns touched by a legend: `[left, right, top, bottom]`, inclusive.
fn marked(img: &ns_display::tone::Encoded, rows: std::ops::Range<usize>) -> [usize; 4] {
    let mut b = [usize::MAX, 0, usize::MAX, 0];
    for y in rows {
        for x in (0..img.width).filter(|x| img.mask[y * img.width + x] == mask::OVERLAY) {
            b = [b[0].min(x), b[1].max(x), b[2].min(y), b[3].max(y)];
        }
    }
    b
}

/// The bar of the circular legend runs linearly from `-v_max` to `v_max`; labels stand below both legends.
#[test]
fn legends_stand_where_they_should() {
    let (i, s) = disc(400);
    let img = StokesImage::luminous(&projector(), &i, &s).unwrap();
    let blank = || circular_panel(&img, 0.3, 1e30).unwrap().into_image();
    let mut a = blank();
    circular_legend(&mut a, 50, 100, 201, 2, 0.3);
    // The bar: 201 wide, 8 x 2 high.
    assert_eq!(marked(&a, 0..118), [50, 250, 100, 115]);
    let mut worst = 0.0f64;
    for k in 0..201 {
        for y in [100, 115] {
            worst = worst.max((circular_value(a.code[y * 400 + 50 + k], 0.3) - 0.3 * (k as f64 / 100.0 - 1.0)).abs());
        }
    }
    println!("circular legend against a linear scale: {worst:.1e}");
    assert!(worst < 1e-5);
    // The label starts 12 x 2 below the top of the bar; its dark rim is one pixel wide.
    let label = marked(&a, 118..400);
    println!("label of the bar: {label:?}");
    assert!(label[0] == 49 && (123..=125).contains(&label[2]) && label[3] <= 124 + 16 + 1);
    let mut a = blank();
    linear_legend(&mut a, 120, 90, 60, 2, 0.3);
    assert_eq!(marked(&a, 0..151), [60, 180, 30, 150]);
    let label = marked(&a, 151..400);
    println!("label of the wheel: {label:?}");
    assert!(label[0] == 59 && (157..=159).contains(&label[2]) && label[3] <= 158 + 16 + 1);
}

/// Length, width and centre of a tick, and the blocks that stay empty.
#[test]
fn tick_length_is_the_degree_of_polarisation() {
    let n = 40;
    let block = |i: f32, q: f32, u: f32| StokesImage { width: n, height: n, s: vec![[i, q, u, 0.0]; n * n] };
    let draw = |s: &StokesImage, floor: f64| {
        let mut pic = linear_panel(s, 1.0, 1e30).unwrap().into_image();
        ticks(&mut pic, s, n, 0.4, floor).unwrap();
        let bright = (0..n * n).filter(|k| pic.code[*k][0] > 40000).count();
        (marked(&pic, 0..n), bright)
    };
    // p = 0.2 of 0.4: half length 0.45 x 40 / 2 = 9 pixels, two wide, with a dark rim of one pixel.
    assert_eq!(draw(&block(8.0, 1.6, 0.0), 0.0), ([18, 21, 10, 29], 2 * 18));
    assert_eq!(draw(&block(8.0, -1.6, 0.0), 0.0), ([10, 29, 18, 21], 2 * 18));
    // A diagonal is as long: |along| <= 9.9 and |across| <= 1.6 reach 7.5 pixels to each side.
    for u in [1.6, -1.6] {
        assert_eq!(draw(&block(8.0, 0.0, u), 0.0).0, [12, 27, 12, 27]);
    }
    // Beyond full scale the tick keeps its full length, 18 to either side.
    assert_eq!(draw(&block(8.0, 7.0, 0.0), 0.0), ([18, 21, 1, 38], 2 * 36));
    let empty = ([usize::MAX, 0, usize::MAX, 0], 0);
    assert_eq!(draw(&block(8.0, 0.0, 0.0), 0.0), empty, "unpolarised");
    assert_eq!(draw(&block(0.0, 0.0, 0.0), 0.0), empty, "dark");
    assert_eq!(draw(&block(8.0, 1.6, 0.0), 8.0), empty, "at the floor");
    assert_ne!(draw(&block(8.0, 1.6, 0.0), 7.9), empty, "just above the floor");
}
