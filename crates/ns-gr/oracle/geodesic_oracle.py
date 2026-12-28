#!/usr/bin/env python3
"""Independent high-precision oracle for ns-gr.

Integrates the Schwarzschild geodesic equations with an adaptive Taylor method
of order 64 in 62-digit fixed point. No elliptic function, no closed form and
no code from the Rust crate appears here.

Null rays, r_g = 1, affine parameter with E = 1 (gr.null-geodesic-components,
gr.orbit-equation-u, differentiated once so that turning points are regular):
  azimuth form   v = 1/r:  v'' = -v + (3/2) v^2          (' = d/dphi)
  affine form    r'' = b^2/r^3 - (3/2) b^2/r^4, phi' = b/r^2, t' = 1/(1-1/r)

Usage: geodesic_oracle.py check <cases.txt> [nproc]   compare Rust output
       geodesic_oracle.py fixture <inputs.txt>        print reference values
A case line is:  kind  hex-inputs...  = hex-output
  psi    vR rc_over_rg alpha      swept angle R -> r_c (rc = inf allowed)
  alpha  vR rc_over_rg psi        inverse of psi
  sweep  vc xi                    camera -> infinity, xi from inward radial
  time   vR rc_over_rg alpha      c t / r_g from R to r_c
"""
import sys
from operator import mul
from mpmath import mp, mpf, sin, cos, sqrt, pi

mp.dps = 62
BITS = 210
ONE = 1 << BITS
ORDER = 64
EVENT_TOL = 1 << 52  # 2^-158 = 3e-48 rad: above the rounding noise 2^-210 / (dv/dphi) for v down to 1e-15


def fx(x):
    return int(mp.floor(mp.ldexp(mpf(x), BITS)))


def fl(n):
    return mp.ldexp(mpf(n), -BITS)


def conv(a, b, k):
    return sum(map(mul, a[: k + 1], b[k::-1])) >> BITS


def taylor_v(v0, d0):
    """Taylor coefficients (fixed point) of v'' = -v + 1.5 v^2."""
    a = [v0, d0]
    for k in range(ORDER - 1):
        sq = conv(a, a, k)
        a.append((-a[k] + (3 * sq >> 1)) // ((k + 1) * (k + 2)))
    return a


def horner(a, h):
    s = 0
    for c in reversed(a):
        s = (s * h >> BITS) + c
    return s


def horner_d(a, h):
    s = 0
    for k in range(len(a) - 1, 0, -1):
        s = (s * h >> BITS) + k * a[k]
    return s


def step_size(a, frac=8):
    """Root-test radius from the last coefficients, divided by frac."""
    r = None
    for k in (ORDER, ORDER - 1, ORDER - 2):
        c = abs(a[k])
        if c:
            q = mp.power(fl(c), mpf(-1) / k)
            r = q if r is None else min(r, q)
    return (r if r is not None else mpf(8)) / frac


def march_phi(v0, dv0, target, dphi_max=mpf(200)):
    """Angle at which v falls to `target` on a decreasing arc."""
    v, d, phi = fx(v0), fx(dv0), mpf(0)
    tgt = fx(target)
    while True:
        a = taylor_v(v, d)
        h = min(step_size(a), mpf(1) / 2)
        H = fx(h)
        ve, de = horner(a, H), horner_d(a, H)
        if ve <= tgt and de < 0:
            # Newton on the Taylor polynomial, from the secant guess
            x = H * (v - tgt) // (v - ve) if v != ve else H
            if x < 0 or x > H:
                x = H // 2
            for _ in range(60):
                f = horner(a, x) - tgt
                g = horner_d(a, x)
                if g == 0:
                    raise ArithmeticError("flat target")
                dx = -(f << BITS) // g
                x += dx
                if abs(dx) < EVENT_TOL:
                    break
            else:
                raise ArithmeticError("event Newton failed")
            return phi + fl(x)
        v, d, phi = ve, de, phi + fl(H)
        if phi > dphi_max:
            raise ArithmeticError("no event")


def psi_ref(vR, vc, alpha, sa=None, ca=None):
    sa = sin(alpha) if sa is None else sa
    ca = cos(alpha) if ca is None else ca
    if sa == 0:
        return mpf(0)
    invb = vR * sqrt(1 - vR) / sa            # 1/beta
    # beta-scaled angle for nearly radial rays is handled by a rescaled ODE
    if invb > 64:
        return radial_like(vR, vc, 1 / invb)
    return march_phi(vR, -invb * ca, vc)


def radial_like(vR, vc, beta):
    """dphi = beta dv / sqrt(1 - beta^2 v^2(1-v)): Taylor in v of the affine
    system is avoided; Gauss-Legendre at 62 digits on an integrand that is
    analytic with radius > 8 around [vc, vR]."""
    f = lambda v: beta / sqrt(1 - beta ** 2 * v * v * (1 - v))
    return mp.quad(f, [vc, vR])


def sweep_ref(vc, xi):
    s, c = sin(xi), cos(xi)
    invb = vc * sqrt(1 - vc) / s
    if invb > 64 and c < 0:
        return radial_like(vc, mpf(0), 1 / invb)
    if c < 0 or c == 0:
        return march_phi(vc, invb * c, mpf(0))
    return march_phi(vc, invb * c, mpf(0))


def time_ref(vR, rc, alpha):
    """Affine integration of (r, t) from r = 1/vR to rc; Taylor recursions."""
    sa, ca = sin(alpha), cos(alpha)
    b2 = (sa / (vR * sqrt(1 - vR))) ** 2
    # state in units where r is O(1): rescale each step by the current r
    r, rd, t = 1 / vR, ca, mpf(0)
    rc = mpf(rc)
    guard = 0
    while True:
        # local scaling: r = s*x, lambda = s*l; x'' = B/x^3 - (3/2)(B/s)/x^4, B=b2/s^2
        s = r
        B = fx(b2 / s ** 2)
        eps = fx(1 / s)
        x = [ONE, fx(rd)]
        # w = 1/x, w2 = w^2, w4 = w2^2, w3 = w2*w ; g = 1/(1 - eps*w)
        w, w2, w3, w4, g = [], [], [], [], []
        ew = []
        for k in range(ORDER + 1):
            if k >= len(x):
                break
            if k == 0:
                w.append(ONE)
            else:
                w.append(-(sum(map(mul, x[1 : k + 1], w[k - 1 :: -1])) >> BITS))
            w2.append(conv(w, w, k))
            w3.append(conv(w2, w, k))
            w4.append(conv(w2, w2, k))
            ew.append(eps * w[k] >> BITS)
            if k == 0:
                g.append((ONE << BITS) // (ONE - ew[0]))
            else:
                g.append((sum(map(mul, ew[1 : k + 1], g[k - 1 :: -1])) * g[0]) >> (2 * BITS))
            if k + 2 <= ORDER:
                acc = (B * (w3[k] - ((3 * (eps * w4[k] >> BITS)) >> 1))) >> BITS
                x.append(acc // ((k + 1) * (k + 2)))
        tc = [0] + [g[k] // (k + 1) for k in range(len(g))]
        h = mpf(1) / 8
        for c in (x, tc):
            for k in (len(c) - 1, len(c) - 2):
                if c[k]:
                    h = min(h, mp.power(fl(abs(c[k])), mpf(-1) / k) / 8)
        H = fx(h)
        xe = horner(x, H)
        if fl(xe) * s >= rc and horner_d(x, H) > 0:
            tgt = fx(rc / s)
            y = H * (tgt - ONE) // (xe - ONE) if xe != ONE else H
            for _ in range(60):
                dx = -((horner(x, y) - tgt) << BITS) // horner_d(x, y)
                y += dx
                if abs(dx) < EVENT_TOL:
                    break
            else:
                raise ArithmeticError("time event failed")
            return t + s * fl(horner(tc, y))
        t += s * fl(horner(tc, H))
        r = s * fl(xe)
        rd = fl(horner_d(x, H))
        guard += 1
        if guard > 5000:
            raise ArithmeticError("time march too long")


def reference(kind, a):
    if kind == "psi":
        return psi_ref(a[0], 1 / a[1] if mp.isfinite(a[1]) else mpf(0), a[2])
    if kind == "sweep":
        return sweep_ref(a[0], a[1])
    if kind == "time":
        return time_ref(a[0], a[1], a[2])
    raise ValueError(kind)


def rel_error(kind, a, out):
    """Relative error of the Rust value against the ODE."""
    if kind == "alpha":
        # The claimed alpha must sweep the requested psi: convert the residual
        # in psi to an error in alpha with a finite-difference slope.
        vc = 1 / a[1] if mp.isfinite(a[1]) else mpf(0)
        f0 = psi_ref(a[0], vc, out)
        d = out * mpf(10) ** -20
        slope = (psi_ref(a[0], vc, out + d) - f0) / d
        return abs((f0 - a[2]) / slope / out)
    ref = reference(kind, a)
    return abs(out / ref - 1)


def work(line):
    kind, rest = line.split(None, 1)
    lhs, rhs = rest.split("=")
    a = [mpf(float.fromhex(t)) if "inf" not in t else mp.inf for t in lhs.split()]
    out = mpf(float.fromhex(rhs.strip()))
    try:
        return kind, float(rel_error(kind, a, out)), line.strip()
    except ArithmeticError as e:
        return kind, float("nan"), line.strip() + "  # " + str(e)


def main():
    if sys.argv[1] == "check":
        import multiprocessing as mpc
        lines = [l for l in open(sys.argv[2]) if l.strip()]
        n = int(sys.argv[3]) if len(sys.argv) > 3 else 4
        worst, count, bad, hist = {}, {}, 0, {}
        with mpc.Pool(n) as pool:
            for kind, err, line in pool.imap_unordered(work, lines, chunksize=50):
                count[kind] = count.get(kind, 0) + 1
                if err != err:
                    bad += 1
                    print("ORACLE FAILED", line)
                    continue
                if err > 1e-14:
                    hist[kind] = hist.get(kind, 0) + 1
                if err > worst.get(kind, (-1, ""))[0]:
                    worst[kind] = (err, line)
        for k in sorted(count):
            e, l = worst.get(k, (float("nan"), ""))
            print(f"{k:6s} n={count[k]:7d} max rel err={e:.3e} tol=1.0e-14 over={hist.get(k,0)}  worst: {l}")
        print("total", sum(count.values()), "oracle failures", bad)
        sys.exit(1 if bad or hist else 0)
    if sys.argv[1] == "fixture":
        for l in open(sys.argv[2]):
            if not l.strip() or l.startswith("#"):
                continue
            kind, *t = l.split()
            a = [mpf(float.fromhex(x)) if "inf" not in x else mp.inf for x in t]
            print(kind, *t, "=", mp.nstr(reference(kind, a), 40))


if __name__ == "__main__":
    main()
