//! Small fixed-size vector helpers, over `f64` or double-double.
use crate::real::Real;

pub type V3 = [f64; 3];

#[inline]
pub fn dot<T: Real>(a: [T; 3], b: [T; 3]) -> T {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
#[inline]
pub fn cross<T: Real>(a: [T; 3], b: [T; 3]) -> [T; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
#[inline]
pub fn scale<T: Real>(a: [T; 3], k: T) -> [T; 3] {
    [a[0] * k, a[1] * k, a[2] * k]
}
#[inline]
pub fn add<T: Real>(a: [T; 3], b: [T; 3]) -> [T; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
/// `x a + y b + z c`
#[inline]
pub fn combine<T: Real>(x: T, a: [T; 3], y: T, b: [T; 3], z: T, c: [T; 3]) -> [T; 3] {
    [0, 1, 2].map(|i| x * a[i] + y * b[i] + z * c[i])
}
pub fn norm<T: Real>(a: [T; 3]) -> T {
    dot(a, a).sqrt()
}
/// Unit vector; the input must be a finite non-zero vector.
pub fn unit<T: Real>(a: [T; 3], what: &str) -> [T; 3] {
    let n = norm(a);
    assert!(n.val().is_finite() && n.val() > 1e-150, "{what} = {a:?} is not a direction");
    scale(a, T::of(1.0) / n)
}
/// Component of `a` orthogonal to the unit vector `u`, normalised.
pub fn unit_orthogonal<T: Real>(a: [T; 3], u: [T; 3], what: &str) -> [T; 3] {
    let a = unit(a, what);
    let k = dot(a, u);
    let p = add(a, scale(u, -k));
    assert!(norm(p).val() > 1e-6, "{what} = {a:?} is parallel to {u:?}");
    let p = unit(p, what);
    // second pass removes the rounding left by a nearly parallel input
    unit(add(p, scale(u, -dot(p, u))), what)
}
