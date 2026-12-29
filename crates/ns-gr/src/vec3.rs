//! Small fixed-size vector helpers.
pub type V3 = [f64; 3];

#[inline]
pub fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
#[inline]
pub fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
#[inline]
pub fn scale(a: V3, k: f64) -> V3 {
    [a[0] * k, a[1] * k, a[2] * k]
}
#[inline]
pub fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
/// `x a + y b + z c`
#[inline]
pub fn combine(x: f64, a: V3, y: f64, b: V3, z: f64, c: V3) -> V3 {
    [0, 1, 2].map(|i| x * a[i] + y * b[i] + z * c[i])
}
pub fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}
/// Unit vector; the input must be a finite non-zero vector.
pub fn unit(a: V3, what: &str) -> V3 {
    let n = norm(a);
    assert!(n.is_finite() && n > 1e-150, "{what} = {a:?} is not a direction");
    scale(a, 1.0 / n)
}
/// Component of `a` orthogonal to the unit vector `u`, normalised.
pub fn unit_orthogonal(a: V3, u: V3, what: &str) -> V3 {
    let a = unit(a, what);
    let k = dot(a, u);
    let p = add(a, scale(u, -k));
    assert!(norm(p) > 1e-6, "{what} = {a:?} is parallel to {u:?}");
    let p = unit(p, what);
    // second pass removes the rounding left by a nearly parallel input
    unit(add(p, scale(u, -dot(p, u))), what)
}
