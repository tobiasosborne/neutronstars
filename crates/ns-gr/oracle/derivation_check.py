"""Checks every displayed identity of DERIVATION.md numerically with mpmath.

Integrals are done by quadrature of the source equations; nothing here is
shared with the Rust code. `python3 crates/ns-gr/oracle/derivation_check.py`
prints the largest relative error of each identity. Exit code 1 on failure.
"""
import sys
from mpmath import mp, mpf, mpc, sqrt, sin, cos, tan, asin, acos, atan, atanh, log, pi, quad, diff, binomial, findroot, cosh, sinh, taylor

mp.dps = 40
TOL = mpf(10) ** -25
worst = {}


def check(name, a, b, tol=TOL):
    s = max(abs(a), abs(b), mpf(10) ** -30)
    e = abs(a - b) / s
    old = worst.get(name, (mpf(0), tol))
    worst[name] = (max(old[0], e), tol)


x = lambda v: v * sqrt(1 - v)
dV = lambda v: sqrt(1 - v) / (1 - 3 * v / 2)  # V'(x(v))
XC = 2 / (3 * sqrt(mpf(3)))


def V(y):
    t = 2 * asin(y / XC)
    return mpf(1) / 3 + mpf(2) / 3 * cos((t + 4 * pi) / 3)


def V1(y):
    return dV(V(y))


def arc(f, v0, v1, beta):
    """int f(v) dphi from v0 down to v1 on an outward null ray, regular at grazing"""
    # chi substitution of section 1 is what is being tested elsewhere, so use v = v0 - s^2
    g = lambda s: 2 * s * f(v0 - s * s) / sqrt(1 / beta**2 - x(v0 - s * s) ** 2) if s else mpf(0)
    return quad(g, [0, sqrt(v0 - v1) / 2, sqrt(v0 - v1)])


# --- section 1
for m in range(8):
    check("1.3 coefficients of V'", taylor(V1, 0, 8)[m], binomial((3 * mpf(m) - 1) / 2, m), mpf(10) ** -15)
for y in (mpf("0.01"), mpf("0.2"), mpf("0.35")):
    check("1.2 V inverts v sqrt(1-v)", x(V(y)), y)
    v = V(y)
    check("1.3 V''", diff(V1, y), (2 - 3 * v / 2) / (2 * (1 - 3 * v / 2) ** 3), mpf(10) ** -15)

cases = [(mpf(1) / mpf("1.62"), mpf("0.13"), mpf("1.2")), (mpf(1) / 3, mpf("0.3"), mpf("0.4")), (mpf("0.2"), mpf("1e-3"), mpf("1.5"))]
for vR, vc, al in cases:
    be = sin(al) / x(vR)
    xi = asin(be * x(vc))
    psi = arc(lambda v: 1, vR, vc, be)
    check("1.1 psi = int V' dchi", psi, quad(lambda c: V1(sin(c) / be), [xi, al]))
    A = lambda eta, X: quad(lambda c: V1(X * sin(c) / sin(eta)), [0, eta])
    check("1.4 psi = A(alpha) - A(xi)", psi, A(al, x(vR)) - A(xi, x(vc)))
    # theorem 1
    Vh = ((cos(al) + cos(xi)) / (be * (vR - vc))) ** 2 + 1 - vR - vc
    y = findroot(lambda y: y * y * (1 + y) - 1 / be**2, 1 / be)
    Q = lambda v, b=be: v**3 - v**2 + 1 / b**2
    tail = lambda V0, b=be: quad(lambda s: 2 / sqrt(1 - s**2 + s**6 / b**2), [0, 1 / sqrt(V0)])  # v = 1/s^2
    if be < 1 / XC:
        check("T1 arc coordinate", tail(Vh), psi)
    # halving with the real root r = -y
    X = Vh + y
    YZ = Vh**2 - (y + 1) * Vh + y * (1 + y)
    S = sqrt(2 * Vh - y - 1 + 2 * sqrt(YZ))
    u = Vh + sqrt(X) * S + sqrt(YZ)
    if be < 1 / XC:
        check("2.4 halving", tail(u), psi / 2)
    check("2.4 sqrt Q at the half arc", sqrt(Q(u)), S * (X + sqrt(X) * S + sqrt(YZ)))
    # theorem 3
    T = arc(lambda v: 1 / (be * v**2 * (1 - v)), vR, vc, be)
    rad = (vR - vc) / (vR * vc) + log(vR * (1 - vc) / (vc * (1 - vR)))
    check("3.1 radial time", rad, quad(lambda v: 1 / (v * v * (1 - v)), [vc, vR]))
    Iv = arc(lambda v: v, vR, vc, be)
    J = arc(lambda v: 1 / (v - 1), vR, vc, be)
    late = ((1 - cos(al)) / vR - be**2 * vc * (1 - vc) / (1 + cos(xi))
            + log((1 + cos(xi)) / (1 + cos(al)) * ((1 - vR) / (1 - vc)) ** mpf("1.5")) + be * Iv / 2 - 3 * J / (2 * be))
    check("T3 light time after the radial ray", T - rad, late, mpf(10) ** -20)
    P = lambda b: arc(lambda v: 1, vR, vc, b)
    Tb = lambda b: arc(lambda v: 1 / (b * v**2 * (1 - v)), vR, vc, b)
    b0 = be * mpf("0.9")
    check("3.4 dT = beta dpsi", diff(Tb, b0, h=mpf(10) ** -12), b0 * diff(P, b0, h=mpf(10) ** -12), mpf(10) ** -9)
    w = cos(al)
    ratio = lambda q: P(sqrt(1 - q * q) / x(vR)) / sqrt(1 - q * q) if q < 1 else (vR - vc) / x(vR)
    mp.dps = 25
    check("3.5 T from the arc alone", T - rad, be * psi - quad(lambda q: q * ratio(q), [w, (w + 1) / 2, 1]) / x(vR), mpf(10) ** -12)
    mp.dps = 40
    # series form used for the truncation bound of the delay
    h = lambda q: (V1(q) - 1 - q) / q**2 if q > mpf(10) ** -10 else mpf(15) / 8
    D2 = quad(lambda c: h(sin(c) / be), [xi, al])
    check("4.6 series form of the delay", T - rad, (1 - cos(al)) / x(vR) - (1 - cos(xi)) / x(vc) + log((1 + cos(xi)) / (1 + cos(al)))
          + D2 / be - quad(h, [x(vc), x(vR)]), mpf(10) ** -20)

# --- theorem 2, through the turning point
for vc, xi in ((mpf("0.2"), mpf("1.1")), (mpf("0.01"), mpf("0.2")), (mpf("0.3"), mpf("1.3"))):
    be = sin(xi) / x(vc)
    if be <= 1 / XC * mpf("1.0001"):
        raise SystemExit("case hits the photon sphere")
    Phi = quad(lambda c: V1(sin(c) / be), [xi, pi / 2, pi])
    y = findroot(lambda y: y * y * (1 + y) - 1 / be**2, 1 / be)
    v1 = (1 + y + sqrt((1 + y) * (1 - 3 * y))) / 2
    v2 = (1 + y - sqrt((1 + y) * (1 - 3 * y))) / 2
    check("2.5 outer roots", v1**3 - v1**2 + 1 / be**2 + 1, mpf(1))
    # the same sweep from the source equation: in to v2, then out to 0
    leg = lambda va: quad(lambda s: 2 / sqrt((v2 - s * s + y) * (v1 - v2 + s * s)), [0, sqrt(v2 - va)])
    check("1.5 sweep = int V' dchi", Phi, leg(vc) + leg(0))
    Vh = 2 * (1 - vc) / (1 + cos(xi))
    # pole solution v(h): from infinity to v1 at the half period, and up again
    half = quad(lambda s: 2 / sqrt((s * s + v1 - v2) * (s * s + v1 + y)), [0, 1, mp.inf])
    m = sqrt(1 - vc) / sin(xi) * (2 * (1 - vc) * tan(xi / 2) ** 2 - vc)
    part = quad(lambda s: 2 / sqrt((s * s + v1 - v2) * (s * s + v1 + y)), [0, sqrt(Vh - v1)])
    check("T2 sweep to infinity", Phi, half - part if m > 0 else half + part)
    check("T2 slope squared is Q", m**2, Vh**3 - Vh**2 + 1 / be**2)

# --- section 2: segments on a generic cubic (timelike), both poles
a, C = mpf("0.21"), mpf("0.033")
Q = lambda v: v**3 - v**2 + a * v + C
rr = findroot(Q, mpf("-0.1"))
half_ok = lambda V0: quad(lambda s: 2 / sqrt(1 - s**2 + a * s**4 + C * s**6), [0, 1 / sqrt(V0)])
va, vb = mpf("0.29"), mpf("0.08")
d1, d2 = -sqrt(Q(va)), -sqrt(Q(vb))
S = (d1 + d2) / (va - vb)
Vh = S**2 + 1 - va - vb
H = lambda f: quad(lambda v: f(v) / sqrt(Q(v)), [vb, va])
h = H(lambda v: 1)
check("T1 for a timelike cubic", half_ok(Vh), h)
dVh = -sqrt(Q(Vh))
check("2.2 chord", (dVh - d1) / (Vh - va), S)
check("2.2 next point", -d2, d1 + S * (vb - va))
Z = lambda V0: 2 * sqrt(V0) + quad(lambda s: 2 / s**2 * (1 / sqrt(1 - s**2 + a * s**4 + C * s**6) - 1) if s > mpf(10) ** -15 else mpf(1), [0, 1 / sqrt(V0)]) * -1
# Z(h) = 4/h + ..., dZ/dh = -(V - 1/3)
Zq = lambda V0: Z(V0) + half_ok(V0) / 3
check("2.6 int v", H(lambda v: v), h / 3 - Zq(Vh) - 2 * S, mpf(10) ** -20)
for p in (mpc(1), mpc(0), mpc(0, sqrt(a))):
    q0 = sqrt(p**3 - p**2 + a * p + C)
    J0 = quad(lambda s: 2 * s**2 / (1 - p * s * s) / sqrt(1 - s**2 + a * s**4 + C * s**6), [0, 1 / sqrt(Vh)])
    ell = d1 + S * (p - va)
    check("2.7 third kind", H(lambda v: 1 / (v - p)), J0 + 2 / q0 * atanh(q0 / ell), mpf(10) ** -20)
sg = lambda V0: (sqrt(V0 - rr), (V0 + rr - 1) * V0 + (rr - 1) * rr + a)
rx, yz = sg(Vh)
s3 = rx + sqrt(2 * Vh + rr - 1 + 2 * sqrt(yz))
u = Vh + rx * (s3 - rx) + sqrt(yz)
check("2.8 halving of Z", Zq(Vh), 2 * Zq(u) - 2 * s3, mpf(10) ** -20)
J0 = lambda V0, p: quad(lambda s: 2 * s**2 / (1 - p * s * s) / sqrt(1 - s**2 + a * s**4 + C * s**6), [0, 1 / sqrt(V0)])
q0 = sqrt(a + C)
check("2.8 halving of J0", J0(Vh, 1), 2 * J0(u, 1) + 2 / q0 * atanh(q0 / (s3 * (u - 1) - sqrt(Q(u)))), mpf(10) ** -20)
# pole series
a2, a3 = mpf(1) / 3 - a, mpf(2) / 27 - a / 3 - C
c = [mpf(1), mpf(0)]
for k in range(2, 40):
    c.append((a2 * (k - 1) * c[k - 2] + (a3 * (k - mpf(3) / 2) * c[k - 3] if k > 2 else 0)) / k)
w = mpf(9)
check("2.9 pole series", half_ok(w + mpf(1) / 3), sum(ck * w ** (-k - mpf(1) / 2) / (k + mpf(1) / 2) for k, ck in enumerate(c)))
check("2.9 series of Z", Zq(w + mpf(1) / 3), 2 * sqrt(w) - sum(ck * w ** (mpf(1) / 2 - k) / (k - mpf(1) / 2) for k, ck in enumerate(c) if k > 1), mpf(10) ** -20)

# --- theorems 5 to 7
for vp, vinf, v in ((mpf("0.3"), mpf("0.4"), mpf("0.05")), (mpf("0.04"), mpf("0.01"), mpf("0.02"))):
    e2 = vinf**2 / (1 - vinf**2)
    E = sqrt(1 + e2)
    a = vp**2 * (1 - vp) / (e2 + vp)
    C = e2 * a
    ell2 = 1 / a
    Q = lambda q: q**3 - q**2 + a * q + C
    check("T5 radial equation", (E**2 - (1 - v) * (1 + ell2 * v * v)) / ell2, Q(v))
    check("T5 slope at periastron", -diff(Q, vp), 2 * vp - 3 * vp**2 - a, mpf(10) ** -15)
    H = lambda f: quad(lambda s: 2 * s * f(vp - s * s) / sqrt(Q(vp - s * s)) if s else mpf(0), [0, sqrt(vp - v)])
    tau = quad(lambda s: 2 * s / (vp - s * s) ** 2 / sqrt(E**2 - s * 0 - (1 - vp + s * s) * (1 + ell2 * (vp - s * s) ** 2)) if s else mpf(0), [0, sqrt(vp - v)])
    check("T5 proper time", tau, sqrt(a) / C * (sqrt(Q(v)) / v + H(lambda q: q) / 2 - a / 2 * H(lambda q: 1 / q)), mpf(10) ** -18)
    t = quad(lambda s: 2 * s * E / (1 - vp + s * s) / (vp - s * s) ** 2 / sqrt(E**2 - (1 - vp + s * s) * (1 + ell2 * (vp - s * s) ** 2)) if s else mpf(0), [0, sqrt(vp - v)])
    check("T6 coordinate time", t, E * (tau + sqrt(a) * H(lambda q: 1 / q + 1 / (1 - q))), mpf(10) ** -18)
    check("T7 pole", (1j * sqrt(a)) ** 3 - (1j * sqrt(a)) ** 2 + a * 1j * sqrt(a) + C, a + C)
    # frame of theorem 7 on the static tetrad (t, r, phi)
    ur, p, g = sqrt(Q(v) / a / (1 - v)), v / sqrt(a), E / sqrt(1 - v)
    n = sqrt(1 + p * p)
    dot = lambda A, B: -A[0] * B[0] + A[1] * B[1] + A[2] * B[2]
    U, w1, w3 = (g, ur, p), (ur / n, g / n, 0), (g * p / n, ur * p / n, n)
    for A, B, z in ((U, U, -1), (U, w1, 0), (U, w3, 0), (w1, w1, 1), (w3, w3, 1), (w1, w3, 0)):
        check("T7 frame is orthonormal", 3 + dot(A, B), mpf(3 + z))
    br = (ur, 1 + ur**2 / (1 + g), ur * p / (1 + g))
    check("T7 cos delta", dot(br, w1), (g - ur**2 / (1 + g)) / n)
    check("T7 sin delta", dot(br, w3), ur * p / ((1 + g) * n))
    # parallel transport of w1 with the connection of the static tetrad, against w3
    N = lambda q: sqrt(1 - q)
    def frame(q):
        ur, p, g = sqrt(Q(q) / a) / N(q), q / sqrt(a), E / N(q)
        n = sqrt(1 + p * p)
        return ur / n, g / n
    dvdphi = -sqrt(Q(v))
    dw = [diff(lambda q: frame(q)[i], v) * dvdphi for i in (0, 1)]
    # d phi = p v dtau (r_g = c = 1); acceleration of the static frame v^2/(2 N)
    kap = v * v / (2 * N(v)) * g / (p * v)
    Dw = (dw[0] + kap * w1[1], dw[1] + kap * w1[0], N(v) * w1[1])
    check("T7 precession per azimuth", dot(Dw, w3), E / (1 + v * v / a), mpf(10) ** -14)

# --- interpolation constants
top = tan(pi / 8) ** 2
r = mpf(22)
zmin = top / 2 * ((r + 1 / r) / 2 - 1)
M = atanh(sqrt(zmin)) / sqrt(zmin)
for nn, claim in ((12, mpf("2.4e-15")), (7, mpf("4e-9"))):
    b = 4 * M * r ** (1 - nn) / (r - 1)
    print(f"atan polynomial, {nn} coefficients: bound {float(b):.2e}, claimed {float(claim):.1e}")
    if b > claim: sys.exit("atan bound")

# --- critical cosines of the limb (gr.visible-mu-exact-values), gr.max-deflection-integral
# with v = u (1 - s^2); quoted by tests/published.rs
for R, claim in ((mpf(2), "-0.887573189003"), (mpf("2.5"), "-0.635279430961"), (mpf(3), "-0.485939427623")):
    psi = quad(lambda s: 2 / sqrt((1 - 1 / R) * (2 - s * s) - (1 - s * s) ** 2 / R), [0, 0.5, 1])
    print("critical mu_v at", R, "r_g:", mp.nstr(cos(psi), 12))
    check("critical mu_v of tests/published.rs", cos(psi), mpf(claim), mpf(10) ** -11)

bad = 0
for k, (e, tol) in worst.items():
    bad += e > tol
    print(f"{'ok ' if e <= tol else 'BAD'} {k:42s} max rel err {mp.nstr(e, 3):>10s}  tol {mp.nstr(tol, 2)}")
print(f"{len(worst)} identities, {bad} failed")
sys.exit(bad > 0)
