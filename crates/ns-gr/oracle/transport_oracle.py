#!/usr/bin/env python3
"""Second independent oracle: geodesics and parallel transport in 3-D.

Coordinates X = r n (Schwarzschild r, n a unit vector), r_g = c = 1. From
gr.schwarzschild-line-element, with f = 1 - 1/r:
  g_tt = -f,  g_ij = delta_ij + (1/f - 1) n_i n_j,  g^ij = delta_ij - n_i n_j / r.
Geodesics: Hamilton's equations of H = g^{mu nu} p_mu p_nu / 2.
Transport of a vector F along u: dF^mu = -Gamma^mu_{ab} u^a F^b with
  Gamma^t_ti = f' n_i / 2f,  Gamma^i_tt = f f' n_i / 2,
  Gamma^i_jk = n_i [ (1/r^2)(delta_jk - n_j n_k) - (f'/2f) n_j n_k ].
(1/r^2 = (1/r) h/(1+h) with h = 1/f - 1.)
Taylor integration, order 40, with lazily evaluated power series over mpf.
No closed form, no orbit plane, no conserved impact parameter is used.
"""
import sys
from mpmath import mp, mpf, sqrt, matrix

mp.dps = 55
N = 40


class S:
    """Power series whose k-th coefficient is computed on demand."""
    __slots__ = ("c", "f")

    def __init__(self, f=None, c=None):
        self.c = c if c is not None else []
        self.f = f

    def __getitem__(self, k):
        while len(self.c) <= k:
            self.c.append(self.f(len(self.c)))
        return self.c[k]

    def __add__(a, b):
        if not isinstance(b, S):
            b = const(b)
        return S(lambda k: a[k] + b[k])
    __radd__ = __add__

    def __neg__(a):
        return S(lambda k: -a[k])

    def __sub__(a, b):
        if not isinstance(b, S):
            b = const(b)
        return S(lambda k: a[k] - b[k])

    def __rsub__(a, b):
        return const(b) - a

    def __mul__(a, b):
        if not isinstance(b, S):
            return S(lambda k: a[k] * b)

        def f(k):
            a[k]; b[k]
            return mp.fdot(zip(a.c[: k + 1], b.c[k::-1]))
        return S(f)
    __rmul__ = __mul__


def const(x):
    return S(lambda k: mpf(x) if k == 0 else mpf(0))


def inv(a):
    s = S()

    def f(k):
        if k == 0:
            return 1 / a[0]
        a[k]
        return -mp.fdot(zip(a.c[1: k + 1], s.c[k - 1:: -1] if k > 1 else s.c[0:1])) / a[0]
    s.f = f
    return s


def sqrt_s(a):
    s = S()

    def f(k):
        if k == 0:
            return sqrt(a[0])
        t = a[k]
        if k > 1:
            t = t - mp.fdot(zip(s.c[1:k], s.c[k - 1: 0: -1]))
        return t / (2 * s.c[0])
    s.f = f
    return s


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def rhs(y, energy, nvec):
    """y = X(3), p(3), t, tau-like, then nvec blocks (F^t, F^x, F^y, F^z)."""
    X, p = y[0:3], y[3:6]
    r = sqrt_s(dot(X, X))
    w = inv(r)
    n = [x * w for x in X]
    f = 1 - w
    fi = inv(f)
    pn = dot(p, n)
    ut = energy * fi
    ux = [p[i] - w * pn * n[i] for i in range(3)]
    w2 = w * w
    # H = -E^2/(2f) + p^2/2 - (p.n)^2/(2r);  f' = 1/r^2
    A = energy ** 2 * 0.5 * (fi * fi) * w2          # d(-E^2/2f)/dr = +E^2 f'/(2 f^2)
    # d/dX_i of (p.n)^2/(2r) = (p.n)(p_i - pn n_i)/r^2 - pn^2 n_i/(2 r^2)
    dp = [-(A * n[i]) + w2 * pn * (p[i] - pn * n[i]) - w2 * pn * pn * n[i] * mpf(0.5) for i in range(3)]
    out = ux + dp + [ut]
    half = w2 * fi * mpf(0.5)
    un = dot(ux, n)
    for b in range(nvec):
        F = y[7 + 4 * b: 11 + 4 * b]
        Fn = dot(F[1:], n)
        dt = -(half * (ut * Fn + un * F[0]))
        rad = f * w2 * mpf(0.5) * ut * F[0] + w2 * (dot(ux, F[1:]) - un * Fn) - half * un * Fn
        out += [dt] + [-(rad * n[i]) for i in range(3)]
    return out


def series(y0, energy, nvec):
    y = [S(None, [mpf(v)]) for v in y0]
    d = rhs(y, energy, nvec)
    for i, s in enumerate(y):
        s.f = (lambda dd: (lambda k: dd[k - 1] / k))(d[i])
    for k in range(1, N + 1):
        for s in y:
            s[k]
    return [s.c for s in y]


def ev(c, h):
    return mp.polyval(c[::-1], h)


def ev_d(c, h):
    return mp.polyval([k * c[k] for k in range(len(c) - 1, 0, -1)], h)


def step(cs):
    h = mp.inf
    for c in cs[:7]:
        for k in (N, N - 1):
            if c[k] != 0:
                h = min(h, abs(c[k]) ** (mpf(-1) / k))
    # scale-free: the positions are O(r), use relative size of coefficients
    r = sqrt(sum(c[0] ** 2 for c in cs[:3]))
    for c in cs[:3]:
        for k in (N, N - 1):
            if c[k] != 0:
                h = min(h, abs(c[k] / r) ** (mpf(-1) / k))
    return h * mpf(10) ** (mpf(-50) / N) if False else h / 18


def rad2(cs, h):
    return sum(ev(c, h) ** 2 for c in cs[:3])


def integrate(y0, energy, nvec, *, length=None, radius=None, outward=None, rmax=None):
    """March to a parameter length, or to a radius crossed in a given sense.
    Returns (state, parameter, 'stop reason')."""
    y, s = [mpf(v) for v in y0], mpf(0)
    for _ in range(20000):
        cs = series(y, energy, nvec)
        h = step(cs)
        r0 = sqrt(rad2(cs, 0))
        if length is not None and s + h >= length:
            h = length - s
            return [ev(c, h) for c in cs], length, "length"
        if radius is not None:
            r1 = sqrt(rad2(cs, h))
            crossed = (r0 > radius >= r1) if not outward else (r0 < radius <= r1)
            if crossed:
                x = h * (radius - r0) / (r1 - r0)
                for _ in range(80):
                    g = rad2(cs, x) - radius ** 2
                    dg = 2 * sum(ev(c, x) * ev_d(c, x) for c in cs[:3])
                    dx = -g / dg
                    x += dx
                    if abs(dx) < mpf(10) ** -48 * (1 + abs(x)):
                        break
                else:
                    raise ArithmeticError("radius event")
                return [ev(c, x) for c in cs], s + x, "radius"
        y = [ev(c, h) for c in cs]
        s += h
        if rmax is not None and sqrt(sum(v * v for v in y[:3])) > rmax:
            return y, s, "rmax"
    raise ArithmeticError("too many steps")


def orbit_state(vp, vinf, tau, ref_vecs=()):
    """Unbound orbit, periastron 1/vp on the x axis, motion toward +y.
    Returns the state after proper time tau (units r_g/c), either sign."""
    vp, vinf = mpf(vp), mpf(vinf)
    E = 1 / sqrt(1 - vinf ** 2)
    f = 1 - vp
    # tangential at periastron: gamma^2 = E^2/f, local momentum sqrt(gamma^2 - 1)
    pt = sqrt(E ** 2 / f - 1)
    sg = 1 if tau >= 0 else -1
    y = [1 / vp, 0, 0, 0, sg * pt, 0, 0]
    k = 0
    for F in ref_vecs:
        # time reversal for tau < 0: run the reversed orbit; vectors F^t flips
        y += [sg * mpf(F[0])] + [mpf(x) for x in F[1:]]
        k += 1
    st, _, _ = integrate(y, E, k, length=abs(mpf(tau)))
    st = list(st)
    for i in range(3, 7):
        st[i] = sg * st[i]
    for b in range(k):
        st[7 + 4 * b] = sg * st[7 + 4 * b]
    return st, E


def orbit_line(a):
    vp, vinf, tau = a
    st, E = orbit_state(vp, vinf, tau, [(0, sqrt(1 - mpf(vp)), 0, 0)])
    r = sqrt(sum(v * v for v in st[:3]))
    phi = mp.atan2(st[1], st[0])
    return " ".join([repr(vp), repr(vinf), repr(tau), "="] + [mp.nstr(v, 34) for v in (r, phi, st[6], st[7], st[8], st[9])])


def orbit_fixture():
    import multiprocessing as mpc
    print("# vp vinf tau -> r phi t  gyro(x-direction at periastron): F^t F^x F^y ; units r_g, r_g/c")
    cases = [(vp, vinf, tau) for vp, vinf in ((0.03125, 0.1), (0.3, 0.5), (0.03125, 0.0009765625), (0.25, 0.9))
             for tau in (0.5, 40.0, -300.0, 3000.0)]
    with mpc.Pool(4) as pool:
        for l in pool.imap(orbit_line, cases, chunksize=1):
            print(l, flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "orbit":
        orbit_fixture()
