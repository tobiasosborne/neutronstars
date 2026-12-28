use ns_sky::{basis::*, sed::*};
#[test]
fn jacobi_diagonalises() {
    let n = 24;
    let a: Vec<f64> = (0..n * n).map(|k| { let (i, j) = ((k / n) as f64, (k % n) as f64); 1.0 / (1.0 + i + j) + if k / n == k % n { i } else { 0.0 } }).collect();
    let (l, v) = jacobi(a.clone(), n);
    let mut worst = 0.0f64;
    for (e, x) in l.iter().zip(&v) {
        for i in 0..n {
            let ax: f64 = (0..n).map(|j| a[i * n + j] * x[j]).sum();
            worst = worst.max((ax - e * x[i]).abs());
        }
        worst = worst.max((x.iter().map(|t| t * t).sum::<f64>() - 1.0).abs());
    }
    println!("max |A x - l x| = {worst:.2e}, tolerance 1e-12; trace {:.12} vs {:.12}", l.iter().sum::<f64>(), (0..n).map(|i| a[i * n + i]).sum::<f64>());
    assert!(worst < 1e-12 && l.windows(2).all(|w| w[0] >= w[1]));
}
#[test]
fn a_few_basis_spectra_carry_all_planck_shapes() {
    let shapes: Vec<f32> = (0..80).flat_map(|i| { let s = planck_shape(2500.0 * 1.03f64.powi(i)); let m = s[N_NU / 2]; s.into_iter().map(move |x| (x / m) as f32) }).collect();
    let b = Basis::new(&shapes, &[1.0; 80], 10);
    // Inside the passbands (330..1050 nm): relative to the shape itself. In the
    // tails, where a cool star is 1e-7 of a hot one: relative to the mean shape.
    let mean: Vec<f64> = (0..N_NU).map(|i| shapes.iter().skip(i).step_by(N_NU).map(|x| *x as f64).sum::<f64>() / 80.0).collect();
    let (mut inside, mut tails) = (0.0f64, 0.0f64);
    for s in shapes.chunks(N_NU) {
        for (i, (a, e)) in b.expand(&b.project(s)).iter().zip(s).enumerate() {
            let e = *e as f64;
            if (330.0..=1050.0).contains(&lambda_node(i)) { inside = inside.max((a / e - 1.0).abs()) } else { tails = tails.max((a - e).abs() / mean[i]) }
        }
    }
    println!("10 basis spectra: worst error 330..1050 nm {inside:.2e} of the shape, tolerance 2e-2; tails {tails:.2e} of the mean shape, tolerance 1e-2");
    assert!(inside < 2e-2 && tails < 1e-2);
}
