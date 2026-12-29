# ns-gr — derivation

Every step from the source equations in `truth/` to the code. Source equations
are named by their `truth/` id, where the byte-exact quote lives. What is not in
a source is proven here. The displayed identities are checked numerically at 40
digits by `oracle/derivation_check.py` (35 identities), which shares nothing
with the Rust code.

| Statement | Proof | Machine check |
|---|---|---|
| closed forms are the geodesics | theorems 1, 2, 3, 5, 6, 7 | `derivation_check.py`; ODE oracles at 62, 55 and 36 digits |
| the maps converge for every star and camera | theorems 4, 8 | tests `bound::tests::proof_*` |
| rounding, coefficients, everything per frame | "The certificate" | `Frame::certificate`, tests `certificate`, `fast_path` |

## 0. Units and sources

`r_g = 2GM/c^2` (gr.schwarzschild-radius). `v = r_g/r`, `beta = b/r_g`. Star:
`v_R = r_g/R`; camera: `v_c = r_g/r_cam`. `x(v) = v sqrt(1 - v)`, `x_R = x(v_R)`,
`x_c = x(v_c)`, `kappa = x_c/x_R`, `delta^2 = 1 - kappa^2`.

- (0.1) Orbit: `(dv/dphi)^2 = Q(v) = v^3 - v^2 + 1/beta^2`. This is
  gr.orbit-equation-u with `u = v/2`, `u_b = 1/(2 beta)`.
- (0.2) Local angle to the radial: `sin chi = beta x(v)`
  (gr.emission-angle-impact-parameter at the star, gr.observer-sky-angle at the
  camera; the same formula holds at any radius).
- (0.3) `x(v)` has its maximum `X_CRIT = 2/(3 sqrt 3)` at `v = 2/3`
  (gr.photon-sphere). All radii here have `v < 2/3`.
- (0.4) Light time: `c dt/(r_g dphi) = 1/(beta v^2 (1 - v))`, the quotient of
  `dt/dlambda` and `dphi/dlambda` in gr.null-geodesic-components.

`alpha`: emission angle at the star. `xi`: angle of the sight line from the
inward radial at the camera. `sin alpha = beta x_R`, `sin xi = beta x_c`, so
`sin xi = kappa sin alpha`. The limb is `sin xi = kappa` (gr.impact-parameter-max).

## 1. The local angle as variable

`V(x)` is the inverse of `x(v)` on `v < 2/3`. Differentiate (0.2) along the ray:
`cos chi dchi = beta x'(v) dv`, and by (0.1), (0.2) `|dv/dphi| = cos chi/beta`. So

    (1.1)  dphi = V'(sin chi/beta) dchi,     V'(x(v)) = sqrt(1 - v)/(1 - 3v/2).

Lagrange inversion of `v = x (1 - v)^(-1/2)` gives

    (1.2)  V'(x) = sum_m binom((3m - 1)/2, m) x^m = 1 + x + 15/8 x^2 + 4 x^3 + ...
    (1.3)  V''   = (2 - 3v/2)/(2 (1 - 3v/2)^3).

**All coefficients are positive.** (`(3m-1)/2 - j > 0` for `j < m`.) The whole
error analysis rests on this. Define

    (1.4)  A(eta; x) = int_0^eta V'(x sin c/sin eta) dc.

Then a ray from the star to the camera sweeps `psi = A(alpha; x_R) - A(xi; x_c)`,
and a sight line that misses the star sweeps, from the camera to infinity,

    (1.5)  Phi = int_xi^pi V'(sin chi/beta) dchi = A(pi - xi; x_c),

through the turning point without any case distinction.

## 2. Closed forms

Take any cubic `Q(v) = v^3 - v^2 + a v + C` and an orbit `v'^2 = Q(v)`,
`v'' = Q'(v)/2`. Null rays have `a = 0`, `C = 1/beta^2`; timelike ones follow in
section 4. Let the ends of an arc of azimuth `h` be `(v1, v1')`, `(v2, v2')`.

**Lemma 1.** `S = (v1' + v2')/(v1 - v2)` changes by `dS/dphi = (v1 - v2)/2` when the
arc slides along the orbit, and `V(h) = S^2 + 1 - v1 - v2` does not change.
*Proof.* `dS/dphi = [(v1'' + v2'')(v1 - v2) - (Q(v1) - Q(v2))]/(v1 - v2)^2`. With
`v'' = (3v^2 - 2v + a)/2` the bracket is `(v1 - v2)^3/2`. Then
`dV/dphi = 2 S (v1 - v2)/2 - (v1' + v2') = 0`. ∎

So `V` depends on `h` alone. Slide `v1` to the pole of the solution, `v1 -> inf`:
`S^2 -> v1 - 1 + 2 v2`, hence `V(h) -> v2`. **`V(h)` is the solution of the same
equation with its pole at `h = 0`,** `V ~ 4/h^2`, `(dV/dh)^2 = Q(V)`. We call it the
*arc coordinate*. (`V = 1/3 + 4 P` with the Weierstrass function; not needed.)

    (2.1)  h = int_V^inf dv/sqrt(Q(v))       while h is below the half period.

The points `(v1, v1')`, `(v2, -v2')`, `(V, dV/dh)` lie on one line of slope `S`:

    (2.2)  S = (dV/dh - v1')/(V - v1),       -v2' = v1' + S (v2 - v1).

**Theorem 1 (star to camera).** Both ends move outward, `v' = -cos chi/beta`:

    V(psi) = ((cos alpha + cos xi)/(beta (v_R - v_c)))^2 + 1 - v_R - v_c.

No square root of a difference, no turning-point case, exact limits at the
centre and at the limb. Code: `exact::psi`.

**Theorem 2 (camera to infinity).** The sight line leaves the camera with
`v' = +cos xi/beta` and arrives at `v2 = 0` with `v' = -1/beta`. With
`beta = sin xi/x_c`,

    V(Phi) = 2 (1 - v_c)/(1 + cos xi),
    (2.3)  -dV/dh = sqrt(1 - v_c)/sin xi (2 (1 - v_c) tan^2(xi/2) - v_c),

the second line from `dV/dphi2 = 2 S dS/dphi2 - v2'` with only that end moving. Its
sign says on which side of the half period `Phi` lies. Code: `exact::sweep`.

**Halving.** Let `e1, e2, e3` be the roots, sum 1, and `X, Y, Z = V(h) - e_i`. Then

    (2.4)  V(h/2) = V + sqrt(XY) + sqrt(YZ) + sqrt(ZX),
           sqrt(Q(V(h/2))) = (sqrt X + sqrt Y)(sqrt Y + sqrt Z)(sqrt Z + sqrt X).

*Proof.* Put `u = V(h/2)` as above; `u - e1 = (sqrt X + sqrt Y)(sqrt X + sqrt Z)` and
so on. Lemma 1 with both ends at `u` is `V(h) = (Q'(u)/(2 sqrt Q(u)))^2 + 1 - 2u`.
With `p, q, s` the three sums, `Q'(u) = pqs (p + q + s)` and `sqrt Q(u) = pqs`, so the
first term is `(sqrt X + sqrt Y + sqrt Z)^2`, and the right side is `3V - 1 + 1 - 2V`. ∎
One real root `r` is enough: `YZ = (V + r - 1)V + (r - 1)r + a`,
`(sqrt Y + sqrt Z)^2 = 2V + r - 1 + 2 sqrt(YZ)`. Past the half period `sqrt X` is
negative. For null rays `r = -y`, `y^2 (1 + y) = 1/beta^2`; rays with a turning point
use the largest root,

    (2.5)  e1 = ((1 + y) + sqrt((1 + y)(1 - 3y)))/2.

**Second and third kind.** Let `Z(h) = 4/h + ...` with `dZ/dh = -(V - 1/3)`, and
`J0(h) = int_0^h dh'/(V(h') - p)`, `q0^2 = Q(p)`. For any arc

    (2.6)  int v dphi       = h/3 - Z(h) - 2 S,
    (2.7)  int dphi/(v - p) = J0(h) + (2/q0) artanh(q0/l(p)),   l(p) = v1' + S (p - v1).

*Proof.* Slide the arc. (2.6): the left side changes by `v2 - v1`, the right by
`-2 dS`. (2.7): `l(v)` is the line of (2.2), so
`l(v)^2 - Q(v) = -(v - v1)(v - v2)(v - V)`. Differentiate at fixed `v`: `dl/dphi` is
linear in `v`, vanishes at `V` and has slope `dS/dphi`, so it is
`(v1 - v2)(v - V)/2`. Then `d artanh(q0/l) = -q0 dl/(l^2 - q0^2)
= (q0/2)(v1 - v2)/((p - v1)(p - v2))`, which is `q0/2` times the change
`1/(v2 - p) - 1/(v1 - p)` of the left side. The constants follow from `v1 -> inf`. ∎
Taking `v1 = V(h/2)` and an arc of `h/2`:

    (2.8)  Z(h) = 2 Z(h/2) - 2 (sqrt X + sqrt Y + sqrt Z),
           J0(h) = 2 J0(h/2) + (2/q0) artanh(q0/((sum)(u - p) - sqrt Q(u))).

**Series at the pole.** With `w = V - 1/3`, `a2 = 1/3 - a`, `a3 = 2/27 - a/3 - C`:
`Q = w^3 (1 - a2/w^2 - a3/w^3)`, `(1 - a2/w^2 - a3/w^3)^(-1/2) = sum c_k w^(-k)`,

    (2.9)  c_0 = 1, c_1 = 0,  k c_k = a2 (k - 1) c_{k-2} + a3 (k - 3/2) c_{k-3},
           h = sum c_k w^(-k-1/2)/(k + 1/2),
           Z = 2 w^(1/2) - sum_{k>=2} c_k w^(1/2-k)/(k - 1/2).

`size >= max(|a2|^(1/2), |a3|^(1/3))` gives `|c_k| <= size^k C_k`, `C_k` the coefficients
for `a2 = a3 = 1`. The code halves until `size/w <= 4e-4` (double-double) or
`2e-2` (`f64`) and keeps `k <= 10`: the first omitted term is below `3 (4e-4)^11 =
1.3e-37`, or `6e-19`. For null rays `size = max(y + 1/3, 3^(-1/2))`, since
`1/beta^2 = y^2 (1 + y) <= (y + 1/3)^3`.

Between halving steps nothing cancels: each `sqrt X, sqrt Y, sqrt Z` is positive on
the short side, and one signed term decides the long side.

## 3. Light time

    (3.1)  radial ray: c t/r_g = (v_R - v_c)/(v_R v_c) + ln(v_R (1 - v_c)/(v_c (1 - v_R))).

**Theorem 3.** The time after the radial ray, in `r_g/c`, is

    T = (1 - cos alpha)/v_R - beta^2 v_c (1 - v_c)/(1 + cos xi)
        + ln[ (1 + cos xi)/(1 + cos alpha) ((1 - v_R)/(1 - v_c))^(3/2) ]
        + (beta/2) int v dphi - (3/(2 beta)) int dphi/(v - 1).

*Proof.* `1/(v^2(1-v)) = 1/v^2 + 1/v + 1/(1-v)`. First,
`d(v'/v)/dphi = v/2 - a/(2v) - C/v^2` turns `int dphi/v^2` into `int v dphi` (here
`a = 0`). Second, with `q = 1/beta`,

    (3.2)  d/dphi ln((v' - q)/(v' + q)) = q (2/v + 1/(v - 1)),

because `v'^2 - q^2 = v^2 (v - 1)` and `v'' = v (3v - 2)/2`; on the outward ray the
quotient is `-(1 + cos chi)/(1 - cos chi)`. This removes `int dphi/v`: its pole at
infinite radius and the pole at `v = 1` differ by a logarithm. Collect the terms and
subtract (3.1), with `1 - cos xi = sin^2 xi/(1 + cos xi)`. ∎
Every term stays finite for `v_c -> 0`; nothing grows with the camera distance, so
nothing is lost for a camera at 1e10 cm. Code: `exact::late_rg`.

**The arc is enough.** `T = int dv/(x^2 sqrt(1 - beta^2 x^2))` and
`psi = int beta dv/sqrt(1 - beta^2 x^2)` at fixed ends have

    (3.4)  dT/dbeta = beta int dv/(1 - beta^2 x^2)^(3/2) = beta dpsi/dbeta,

so with `beta = sin alpha/x_R`, `w = cos alpha`,

    (3.5)  T = beta psi - (1/x_R) int_w^1 w' (psi/sin alpha)(w') dw'.

The fast path integrates its own interpolant of `psi/sin alpha` and never touches
a third-kind integral. Code: `frame::star_map`.

## 4. Camera worldline

Units `r_g`, `c = 1` for lengths and times. `l = L/(c r_g)`, `e2 = E^2 - 1`.

**Theorem 5.** Divide gr.timelike-radial-equation-schwarzschild by
`(dphi/dtau)^2` (gr.timelike-dphi-dtau-schwarzschild):

    (dv/dphi)^2 = v^3 - v^2 + a v + C,    a = 1/l^2,  C = e2 a.

`Q(v_p) = 0` gives `a = v_p^2 (1 - v_p)/(e2 + v_p)`
(gr.timelike-angular-momentum-from-periastron). The orbit comes from infinity, so
`Q > 0` on `(0, v_p)` and `-Q'(v_p) = 2 v_p - 3 v_p^2 - a > 0`; `Orbit::new` refuses
anything else as captured. `E = (1 - v_inf^2)^(-1/2)` (gr.timelike-speed-at-infinity).
From `dtau/dphi = sqrt(a)/v^2` and the identity for `v'/v` above, on the outbound arc
from periastron:

    tau = (sqrt a/C) [ sqrt(Q(v))/v + (1/2) int v dphi - (a/2) int dphi/v ].

**Theorem 6.** gr.timelike-dt-dtau-schwarzschild:
`t = E ( tau + sqrt a int (1/v + 1/(1 - v)) dphi )`.

Poles at `v = 0` and `v = 1` have `q0^2 = C` and `a + C`. All arcs start at the root
`v_p`, so `S` in lemma 1 loses no digits; `s = sqrt(r - r_p)` is the variable, and
`tau(s)` is increasing and convex, so Newton from the right of the root converges
monotonically (`Orbit::at_proper_time`).

**Theorem 7 (gyroscope).** On the static tetrad `(e_t, e_r, e_phi)`
(gr.static-tetrad) the camera has `u = (gamma, u_r, p)`, `p = l v = v/sqrt a`. With
`n = sqrt(1 + p^2)`,

    w1 = (u_r, gamma, 0)/n,     w3 = (gamma p, u_r p, n^2)/n

complete `u` to an orthonormal frame of the orbit plane. A gyroscope turns
against it by

    dPsi/dphi = E/(1 + v^2/a),      G1 = cos Psi w1 - sin Psi w3.

*Proof.* Write `gamma = n cosh eta`, `u_r = n sinh eta`. The static tetrad transports
as `D e_t = gamma k e_r`, `D e_r = gamma k e_t + (p N/r) e_phi`, `D e_phi = -(p N/r) e_r`
with `N = sqrt(1 - v)` and `k` the acceleration of the static frame. Then
`Dw1 . w3 = -p (eta' + gamma k) + p gamma N/r`. The geodesic equation `Du . w1 = 0`
gives `eta' + gamma k = p^2 gamma N/(n^2 r)`. With `gamma N = E` and
`dphi/dtau = p/r`: `Dw1 . w3 = E/n^2` per unit of `phi`. ∎
Flat space: `E = 1`, `p = 0` at infinity, `Psi = phi`; the excess is the geodetic
precession. `int dphi/(1 + v^2/a)` is (2.7) with the pole `p = i sqrt a`, for which
`Q(i sqrt a) = a + C` is real.

The camera axes are the static ones carried by the pure boost
`b(n) = (u_n, n + u_n u/(1 + gamma))` (gr.tetrad-lorentz-transformation,
gr.camera-four-velocity-static-frame). Between the two frames
`b(e_r) = cos d w1 + sin d w3`, `cos d = (gamma - u_r^2/(1 + gamma))/n`,
`sin d = u_r p/((1 + gamma) n)`. `Pointing::Inertial` carries the triad from `tau_ref`
to `tau` by `Psi`; `Pointing::TrackStar` rebuilds it at every event.

## 5. The pixel kernel

**One projection.** `n = (n_right, n_up, n_fwd)` is the unnormalised camera sight
vector, `|n|` the photon energy in the camera frame. The photon is
`p = |n| u - sum n_j b(l_j)`. Its static energy `E` and sight vector `K = -p` are
*linear* in `(n_right, n_up, n_fwd, |n|)`; `|K| = E`. That is aberration
(gr.camera-aberration) and Doppler shift (gr.doppler-factor-sr) in one, and
`nu_cam/nu_static = |n|/E`.

Axes: `r_hat` to the camera; `e2 = unit(axis x r_hat)`; `e1 = e2 x r_hat`. Then
`axis = cos T r_hat - sin T e1`. The forms are `K_in = -K.r_hat`,
`q = (K.e1, K.e2)/kappa`, and `E`. So `sin alpha = |q|/E`, hit when `|q| < E` and
`K_in > 0`, and

    (5.1)  E^2 cos^2 alpha = E^2 - q^2                            (far camera)
                           = K_in^2/kappa^2 - (delta^2/kappa^2) E^2   (kappa^2 > 1/2).

The two are equal; each is used where it does not cancel.

**Star.** With `C = cos psi`, `s = sin psi/sin alpha` from the map, the emitting point
is `n = C r_hat + (s/E)(q1 e1 + q2 e2)`, regular at the centre. Photon energy at the
surface, static frame: `E_R = e E`, `e = sqrt((1 - v_c)/(1 - v_R))`. Angular momentum per
`R`: `l = n x p = e (q2 e1 - q1 e2)`, the same at both ends. The surface moves with
`beta_s = s_0 (axis x n)`, `s_0 = omega R/(c sqrt(1 - v_R))`. By
gr.frequency-ratio-general,

    (5.2)  E_em = gamma_s G,   G = E_R + s_0 e sin T q2,
    (5.3)  g = |n| sqrt(1 - beta_s^2)/G,     cos a' = E_R cos alpha sqrt(1 - beta_s^2)/G,

the last because a tangential boost leaves the normal momentum alone. The body
longitude is `atan2(y, x) + lon_0 + omega T`: the retarded phase is the light time
of theorem 3.

**Polarisation.** `e_perp` is normal to `n` and `k'` in the co-rotating frame, so as a
four-vector `e_perp . A ~ det(u_s, n, p, A)`. For static `A` that is
`A . (n x (p - E_R beta_s))`. On the plane normal `l` and on `l x K`:

    (5.4)  ce = e (q1^2 + q2^2) + E q2 (e s_0 sin T),
           sn = E_R cos alpha s_0 (q1 x + q2 y cos T)      (common factor e dropped),

`x, y` the point on the axes `(x' = sin T r_hat + cos T e1, y' = e2)`. `l` and `l x K`
(modulo `p`) are parallel along the ray, because the orbit plane is totally geodesic,
so (5.4) are also the components at the camera. There `l` has the components
`(az, bz)` on image right (made normal to the sight line) and up. `cos 2 chi` and
`sin 2 chi` follow from the product of the two pairs, rationally. Lengths used by
the certificate: `|(az, bz)| = |q| |n|^2 sqrt(1 - n_right^2/|n|^2)` and
`|(ce, sn)| = |q| G sin a'` (test `norms_of_the_polarisation_factors`).

**Sky.** `Y = 1 - cos xi`, inward side `Y = kappa^2 q^2/(E (E + K_in))`. The map gives
`cos Phi` and `kappa sin Phi/sin xi`; the source direction is
`cos Phi r_hat + (kappa sin Phi/sin xi)(q1 e1 + q2 e2)/E` and
`g = |n|/(E sqrt(1 - v_c))` (gr.camera-blueshift-celestial).

**Short format.** In `f32` the forms are evaluated in `f64` at the middle of each run
of 128 pixels; pixels add differences. With `l = |n|` there, `u = n_right/l` and
`s` the offset over `l`, `|n|/l = sqrt(1 + 2us + s^2) = 1 + sum_n t_n s^n` with
`|t_n| = |P_{n-2}(u) - P_n(u)|/(2n - 1) = (1 - u^2)|P'_{n-1}(u)|/(n (n - 1))`, which is at
most `1/n` since `|P'_{n-1}| sqrt(1 - u^2) <= n - 1` (Bernstein's inequality for
`P_{n-1}(cos a)`, a cosine polynomial of degree `n - 1` bounded by 1). Degree 6 is kept: the
remainder is below `(s^7/7)/(1 - s) <= 1.11 s^7/7` for `s <= 0.092`, that is 9e-9.

**Arc tangents.** `atan(sqrt z)/sqrt z = int_0^1 ds/(1 + z s^2)` on
`[0, tan^2(pi/8)]` has its nearest singularity at `z = -1`. On the ellipse of
parameter 22 it is at most 1.77 (value at the leftmost point), so theorem 4 bounds
the interpolant with 12 coefficients by 5.8e-16 and with 7 by 3.0e-9; the code
claims 2.4e-15 and 4e-9. Next to a pixel with known angles the kernel adds
`atan t`, `|t| <= 0.05` (0.15 in `f32`), by its Taylor series; the first omitted
term is in the audit.

## 6. Truncation of the maps

**Theorem 4 (Chebyshev interpolation).** Let `f` be analytic with `|f| <= M` inside
the ellipse with foci +-1 and half axes `(r +- 1/r)/2`, `r > 1`. The polynomial of
degree `n` that interpolates `f` at the `n + 1` zeros of `T_{n+1}` differs from `f` on
`[-1, 1]` by at most `4 M r^(-n)/(r - 1)`.
*Proof.* `F(z) = f((z + 1/z)/2)` is analytic in `1/r < |z| < r` and `F(z) = F(1/z)`. Its
Laurent coefficients are half the Chebyshev coefficients `a_k` of `f`, so
`|a_k| <= 2 M r^(-k)`. At the nodes `T_k` with `k > n` equals `+-T_j` with some `j <= n`,
or 0. So interpolation replaces each such `a_k T_k` by a term no larger, and the
error is at most `2 sum_{k>n} |a_k| <= 4 M r^(-n)/(r - 1)`. ∎

The argument reaches a little beyond 1. The middle of a piece is rounded to the format
of the map, by at most `2^-24` of a distance that is at most 65 half lengths, so
`|t| <= 1 + 4e-6`. There `T_k(t) <= cosh(k arcosh |t|) <= cosh(2.83e-3 k)`, and the sum
of `r^-k (1 + T_k)` over `k >= n` grows by a factor below 1.0006 for `r >= 1.2`,
`n <= 10`. `bound::chebyshev` carries the factor and asserts the two conditions.

**Where the maps are singular.** `cos psi`, `sin psi/sin alpha` and `T` are functions of
`w = cos alpha` (even in `alpha`); `cos Phi`, `sin Phi/sin xi` of `Y`. By (1.4) they are
analytic as long as `|x sin c/sin eta| < X_CRIT` on some path. What stops them is the
critical ray, at `w = -w_c`, `w_c = sqrt(1 - (x_R/X_CRIT)^2)`, that is on the second
sheet behind the limb, or at `Y_c = 1 - sqrt(1 - (x_c/X_CRIT)^2)`; and for the star the
branch points `w = +-i delta/kappa` of `cos xi = sqrt(delta^2 + kappa^2 w^2)`.

**Pieces.** Star: `u = w + u0`, `u0` the largest power of two below
`min(delta/kappa, w_c, 1/2)`. Sky: `u = Y - Y_limb + g0`, `g0` the largest power of two
below `Y_limb - Y_c`. Then `u` is at most the distance to the critical ray. `2^m`
equal pieces per octave of `u` (the leading bits of the number, so the lookup is a
shift) give every piece with centre `d` a half length of at most `d/k`,
`k = 2^(m+1) + 1`, **in every frame**. The points `+-i y`, `y >= u0`, are outside an
ellipse with major axis below `2 sqrt(c^2 + u0^2)`, and `2 sqrt(c^2 + u0^2) >=
sqrt 2 (c + u0)`: that caps the parameter at `(s + sqrt(s^2 - 1))` with `s = k/sqrt 2`.

**Bound on the ellipse.** Let `eta = a + i b`, integrate (1.4) along `c = t eta`, and
let `z = x sin(t eta)/sin eta`, `g = V' - 1`. Because all coefficients are positive,
`|V'(z) - 1| <= g(|z|)` and `|Im V'(z)| <= |Im z| V''(|z|)`. So

    (6.1)  |Im A| <= |b| + min( |b| int g dt + a int |Im z| V'' dt,  |eta| int g dt ),

and `|cos psi| <= cosh Im psi`, `|sin psi/sin alpha| <= cosh(Im psi)/|sin alpha|`. The
error of the unit vector is then at most (theorem 4) with
`M = cosh(Im psi) sqrt(1 + s_max^2/|sin alpha|^2)`, `s_max` the largest `sin alpha` on the
real piece. The delay is bounded term by term from

    (6.2)  x_R T = (1 - w) - (1 - cos xi)/kappa + x_R ln((1 + cos xi)/(1 + w))
                   + (x_R^2/sin alpha)(D(alpha; x_R) - D(xi; x_c)) - x_R int_{x_c}^{x_R} h dy,
           D(eta; x) = int_0^eta h(x sin c/sin eta) dc,   h(y) = (V'(y) - 1 - y)/y^2,

which is (0.4) in the variable `chi`, `T = int beta V' dchi/sin^2 chi`, with the first
two terms of (1.2) integrated.

**Theorem 8 (whole domain).** For every star with `R >= 1.599 r_g`, every camera radius
from the surface to infinity and every sight line, the maps with the pieces of
`bound::ROWS` have a truncation error of at most 2e-14 rad (10 coefficients, `f64`)
and 1e-7 rad (7 coefficients, `f32`), and the delay the same in units of `b_max/c`.
*Proof, by machine.* Star: at a fixed ellipse every bound grows with `x_R`
(coefficients positive) and with `kappa` (`z = cos^2 xi` runs on a segment from 1 to
`w^2`; the smallest `Re sqrt z` and the largest `|Im xi|` are at its ends), so
`x_R` at the top of a row and `kappa = 1` stand for all. One parameter is left, the centre `c in
[0, 1]`; `star_sup` covers it with intervals. Sky: with `sigma = x_c/X_CRIT` and a
centre at `Y_c + sigma^2 P`,

    (6.3)  sin^2 xi = sigma^2 (1 + 2 sqrt(1 - sigma^2) P - sigma^2 P^2),

so `x_c/sin xi` hardly depends on the camera. `sky_sup` covers the
`(sigma^2, P)` plane with boxes, `sigma = 0` included, and `far_max` the rest
`sigma^2 <= 1e-3, P >= 200`. On each box the ellipse is covered by discs, and all
quantities are bounded over disc and box together. Twelve tests `proof_*` repeat it
and check that the boxes leave no centre and no camera out. ∎

*How the bounds themselves are tested.* `bound::tests` evaluates the maps at complex
arguments straight from (1.4), (1.5) and (6.2), by quadrature with `V'` from Newton's
iteration, on random ellipses. On the real axis the quadrature agrees with the closed
forms of section 2 and 3 to 6e-11. The largest value on an ellipse over its bound was
0.64 (star), 0.34 (delay), 0.95 (sky) and 0.92 (far sky): never above 1, and not so
small that a wrong factor could hide.

*What the machine part is:* the sweeps run in `f64`, and each inequality is
widened by a relative 1e-9. It is not interval arithmetic with directed rounding.
The expressions are short sums of positive terms, whose rounding is near 1e-15.

## 7. The certificate

Theorem 8 covers interpolation of the exact functions. What is left differs from
frame to frame, so each frame proves it for itself: `Frame::certificate()`.

**Statement.** For every pixel there is a sight line, at most `shift` away on the
camera sky, for which every output is exact up to the listed errors. The shift
cannot be folded into the errors: `dpsi/dxi` is infinite at the limb.

**(a) Coefficients.** The compiled polynomial `p` and the interpolant `p*` of the exact
function are both of degree `n`. `|p - p*| <= L max_j |p(t_j) - f(t_j)|` with `L` the
Lebesgue constant. The differences at the nodes are computed in double-double
against section 2 and 3. `L` is the maximum of a sum over a grid of 2000 angles;
in `cos a` each summand has degree `n`, so between grid points the sum changes by
at most `n` times its maximum per radian, and `L <= grid max/(1 - n step/2)`.

**(b) Rounding.** Two properties of the scalar matter where intervals
cancel: a square is never negative, and a fused product is widened by its own rounding
before the sum is taken. Literals that are not short binary fractions count half a unit
of `f64`; a value beyond the range of the format is refused. The kernel is generic over its scalar. `audit::Iv` is a scalar that
carries an interval for the exact value and a bound for the distance of the
computed one, and applies `fl(x op y) = (x op y)(1 + d)`, `|d| <= u`, at each operation.
The audit runs *the kernel's own functions* on boxes that cover all pixels: 8 x 8
boxes of the image for the forms, boxes in `(sin alpha, azimuth)` per map piece for
the rest. The bounds are computed in `f64` and widened by 4e-16 relative at each
step. Errors of the forms do not depend on where the star is, so they are taken
as absolute errors `e_q, e_E, e_K` over the smallest `E = gamma (1 - v)`.

**(c) Which sight line.** The errors of the forms are explained as a displacement of
the sight line. With `sin xi = kappa |q|/E`, a radial step `d` in `|q|/E` is a step of
`kappa d/cos xi` in `xi`, and a step `d` across the plane of the ray turns the sight line
by at most `kappa d`. `cos xi` is taken at the smallest value it has in the box and
after the step.
- `cos alpha >= 1/2`: take the line with the computed `q/E`, `e = e_q + e_E` away in
  `q/E`. `cos alpha` from (5.1) then differs from the exact one of that line by rounding
  only.
- `cos alpha < 1/2`: take the line with the computed `cos alpha` and the azimuth of
  `q`. No square root of an error appears, so the limb costs nothing.
  Far from the star (`kappa^2 <= 1/2`), if `nu` is the error of (5.1) over `E^2`, the
  step is `nu/(2 sin alpha - nu)` radially *plus* `e` (radial and azimuthal errors come from
  the same `q`, so they are added, not combined as a hypotenuse).
  Near the star `cos alpha` follows from `K_in/E = cos xi` alone. An error `dk` of `cos xi`
  is `dk/(kappa sin alpha - dk)` in `xi`, and independent of `q`, so here the
  hypotenuse with `kappa e` is right. `dk` contains 3.1 roundings for the products in
  between.
- Sky, `Y < 1.6`: the line with the computed `Y`. If `Y` is off by `y`, `xi` is off by the
  `h` with `y >= h (sin xi - h)`, that is `h <= (y/sin xi)(1 + 1.4 z)` for
  `z = y/sin^2 xi <= 1/8`, and for larger `z`, where `xi < pi/2`, by `y = 1 - cos h`,
  `h <= 1.12 sqrt(2 y)`. For `Y >= 1` the step `kappa slip` of `q` across the plane adds
  as a hypotenuse.
- Sky, `Y > 1.6`: the line with the computed `q`, since `Y` loses its meaning as a
  coordinate at the antipode.
- Near the centre and the antipode boxes are geometric down to `sin = 1e-9`. Closer
  in, the only error that grows, that of `sin psi/sin alpha`, meets the factor `q`.
- The camera sky is the static sky aberrated: a small angle grows by at most
  `gamma (1 + beta)`, and `E` changes by at most `gamma^2 beta (1 + beta)` per radian.

*Sight lines.* The rows of the image are audited as the rows compute them. In `f64`
the audit also covers unit vectors in **every** direction of the sky, at the rounding
that `trace_sights` (3.5 units) and `trace_points` (10.5 units, counted as 11) can have,
and equidistant positions in the whole disc of field angle `pi`. So the certificate of
`f64` holds for any sight line, inside the image or not. The certificate of `f32` holds for
the rows of the image, which is all that `trace_run32` accepts.

**(d) Errors that pass a rotation.** The position on the body is an isometric image
of `(cos psi, sin alpha (sin psi/sin alpha))`, so the map error enters its length
once, not once per component. `k'` is linear in the position with norm at most
`(1 + s_0 + s_0^2)/(1 - s_0)`.

**(e) Angles.** `colat` and `lon` add up to 15 (`f64`) or 3 (`f32`) short steps to one
full arc tangent; `angle_errors` audits both. The same bound holds in all frames.
The short step is taken only where all its tangents exist and are small: at the spin
axis itself there is no azimuth to start from, and the full arc tangent decides.
The certificate is for `lon` times `sin(colat)`: a position that is off by `p`
at a distance `rho` from the axis changes the longitude by `asin(p/rho)`, or by up to `pi`
when `p > rho`; both are at most `pi p/rho`, and that is what is certified.

**(e') Polarisation at the centre of the disc.** `(cos 2 chi, sin 2 chi)` divides by
`|(a, b)|^2`, which falls like the sixth power of the distance from the centre. The
error is certified relative to `sqrt(1 - cos_em^2) sqrt(1 - n_right^2)`, the size
that a finite displacement leaves it. The floor that keeps the division finite is
1e-200 in `f64`: a floor of 1e-37 replaced the direction by zero within 7e-10 limb
radii of the centre.

**(f) Homogeneity.** All outputs are homogeneous of degree 0 in `(q, K_in, E, |n|)`, so
the boxes are audited at `E = 1`.

**Range of the `f32` rows.** Single precision has no exponent to spare and its
displacement grows like `gamma^3`. Frames with a field angle beyond 86 degrees,
`gamma > 2`, `r > 1e12 R` or a focal length below 696 px are traced in `f64` and
rounded; `certificate32` then is the `f64` one plus one `f32` rounding.

**What it costs to be fast.** The shift on the sky is a few `1e-14` rad in slow
frames and grows like `gamma^3` (1.1e-4 rad at `gamma = 1e3`). Near `gamma = 1e7` the forms
have lost all digits and the certificate refuses instead of returning a number.

A test feeds random programs to `Iv` and checks enclosure; `fast_path.rs` compares
the kernels pixel by pixel with a double-double reference and allows exactly the
certificate, nothing more.

## 8. Images, disc, Jacobians

**Images** of a source at angle `Theta` from `r_hat`: `Phi(xi) = Theta + n pi` for even
order `n` on the near side, `(n + 1) pi - Theta` for odd `n`. `Phi` falls monotonically from
infinity at the critical ray, so each order has one solution, found by Newton on
theorem 2. Signed magnification in the static frame `sin xi/(sin Phi dPhi/dxi)`; the
boost multiplies solid angles by `D^(-2)`, `D = nu_cam/nu_static`.

**Disc.** `int I dOmega` over the star in the static frame. With `w = cos alpha =
(delta/kappa) sinh t`, `cos xi = delta cosh t` and `|sin xi dxi| = delta sinh t dt`: the
square root at the limb is gone and the integrand is analytic there.
Gauss-Legendre in `t`, trapezoid in azimuth. Node weight on the camera sky: static solid angle over
`D^2`. At infinity `b db dphi` replaces the solid angle.

**Surface Jacobian.** From `psi(alpha)`, `sin xi = kappa sin alpha` and (3.4):
`dOmega_cam/dA = (sin xi/sin psi) kappa cos alpha/(cos xi psi'(alpha))/(D^2 R^2 W)`,
`W = 1 - (omega R (1 + z)/c) sin alpha t.(axis x n)`: neighbouring pixels see the body
at different emission times, which stretches the image of the moving surface.
In the static limit at infinity it is gr.observed-flux-element-abs-jacobian.

## 9. What is neglected

**Frame dragging.** gr.kerr-line-element-bl to first order in `a_J = J/(Mc)`: static
observers are dragged by `dphi/dt = r_g a_J c/r^3`. With `J = I omega` and `I <= M R^2`,
`a_J <= omega R^2/c = 43 cm` for `R = 12 km` and the period of obs.rxj1856-spin-period.
`oracle/metric_check.py` follows equatorial photons of that metric with the impact
parameter held fixed (`max` over both senses, `|b| <= 0.95 b_max`, and the limb):

| R/r_g | longitude of the emitting point | displacement on the sky | nu_cam/nu_em |
|---|---|---|---|
| 1.6 | 2.3e-4 rad | 3.6e-5 disc radii | 3.6e-5 |
| 2.0 | 1.1e-4 | 2.5e-5 | 2.5e-5 |
| 2.7 | 5.7e-5 | 1.7e-5 | 1.7e-5 |
| 4.0 | 3.1e-5 | 1.0e-5 | 1.0e-5 |

So a disc of 1000 pixels radius moves by 0.01 to 0.04 pixel. In the frequency ratio the
kept Doppler term is `omega b_max/c = (omega R/c)/sqrt(1 - r_g/R) >= 3.6e-5`, and
dragging lowers it by the fraction `r_g a_J c/(omega R^3) = (r_g/R)(I/M R^2)`: at most 63%
at `R = 1.6 r_g`, 37% at `2.7 r_g`. The rotation term in the frequency ratio is
therefore good to one digit only, and its whole size is 4e-5. `I` is below `M R^2`
for any star whose density does not rise outwards (`2/5 M R^2` for a uniform sphere
in Newtonian gravity), so these are upper limits.

**Oblateness.** `omega^2 R^3/(GM) = 8e-9` relative.
