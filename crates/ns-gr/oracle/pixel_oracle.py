#!/usr/bin/env python3
"""Third independent oracle: one whole pixel, from the camera to the emitter.

Cartesian Kerr-Schild coordinates, r_g = c = 1:
  g_ab = eta_ab + l_a l_b / r,  l_a = (1, n),  t_KS = t + ln(r - 1).
Null geodesic by Hamilton's equations of H = g^ab p_a p_b / 2, traced backward
from the camera; two polarisation vectors transported along it by
  dY_a/dlambda = Y^d k^b (d_a h_db + d_b h_da - d_d h_ab) / 2,  h = l l / r.
Frames come from Gram-Schmidt and boosts with this metric. Nothing here knows
an orbit plane, an impact parameter, a deflection integral or the Schwarzschild
radial coordinate's tetrad; only r = |x| and the shift of t are shared.
The one exception: a ray that misses the star is followed numerically to
r = 4 max(r_cam, 3) and its last bit of deflection is a quadrature.

usage: pixel_oracle.py SEED COUNT   prints one line per pixel (see `emit`)
"""
import random
import sys
from mpmath import mp, mpf, sqrt, log, cos, sin, atan2, acos, quad

mp.dps = 36
C = mpf(29979245800)
TOL = mpf(10) ** -27


def dot3(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross3(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def unit3(a):
    s = sqrt(dot3(a, a))
    return [x / s for x in a]


class Point:
    """Metric at spatial position x."""

    def __init__(self, x):
        self.r = sqrt(dot3(x, x))
        self.n = [v / self.r for v in x]

    def dot(self, a, b):
        la, lb = a[0] + dot3(self.n, a[1:]), b[0] + dot3(self.n, b[1:])
        return dot3(a[1:], b[1:]) - a[0] * b[0] + la * lb / self.r

    def lower(self, a):
        s = (a[0] + dot3(self.n, a[1:])) / self.r
        return [-a[0] + s] + [a[i + 1] + s * self.n[i] for i in range(3)]

    def raise_(self, a):
        s = (-a[0] + dot3(self.n, a[1:])) / self.r  # l^a = (-1, n)
        return [-a[0] + s] + [a[i + 1] - s * self.n[i] for i in range(3)]

    def static(self):
        """Static observer and the unit radial leg, by Gram-Schmidt."""
        t = [mpf(1), mpf(0), mpf(0), mpf(0)]
        s = 1 / sqrt(-self.dot(t, t))
        u = [s * x for x in t]
        e = [mpf(0)] + self.n
        k = self.dot(e, u)
        e = [a + k * b for a, b in zip(e, u)]
        s = 1 / sqrt(self.dot(e, e))
        return u, [s * x for x in e]

    def of_w(self, v):
        """Four-vector of a static-frame direction v given on the W axes."""
        _, er = self.static()
        a = dot3(v, self.n)
        return [a * er[0]] + [a * er[i + 1] + v[i] - a * self.n[i] for i in range(3)]

    def boost(self, u, v):
        """Pure boost static -> u of the static spatial vector v."""
        us, _ = self.static()
        k = self.dot(u, v) / (1 - self.dot(u, us))
        return [v[i] + k * (u[i] + us[i]) for i in range(4)]


def rhs(y):
    """y = (t, x, p_i, Y_a, Z_a); p_t = y[-1] is constant."""
    x, p, pt = y[1:4], y[4:7], y[15]
    r = sqrt(dot3(x, x))
    ir = 1 / r
    n = [v * ir for v in x]
    pn = dot3(n, p)
    L = -pt + pn
    Lr = L * ir
    k = [-pt + Lr, p[0] - Lr * n[0], p[1] - Lr * n[1], p[2] - Lr * n[2]]
    dp = [Lr * ir * ((p[i] - n[i] * pn) - L * n[i] / 2) for i in range(3)]
    kn = dot3(n, k[1:])
    lk = k[0] + kn
    dkl = [(k[i + 1] - n[i] * kn) * ir for i in range(3)]  # (k.d) l_i
    out = k + dp
    for o in (7, 11):
        Y = y[o:o + 4]
        s = (-Y[0] + dot3(n, Y[1:])) * ir
        Yt, Ys = -Y[0] + s, [Y[i + 1] - s * n[i] for i in range(3)]  # contravariant
        Yn = dot3(n, Ys)
        lY = Yt + Yn
        dYl = [(Ys[i] - n[i] * Yn) * ir for i in range(3)]  # (Y.d) l_i
        dk_lY = dot3(dkl, Ys)  # (k.d) l_b at fixed Y; equals (Y.d) l_b k^b
        # T2 - T3 with l_a = (1, n), d(1/r) = -n/r^2 per direction
        a = ir * dk_lY - kn * ir * ir * lY  # coefficient of l_a in T2
        b = ir * dk_lY - Yn * ir * ir * lk  # in T3
        out.append((a - b) / 2)
        for i in range(3):
            t1 = -n[i] * ir * ir * lY * lk + ir * (dYl[i] * lk + lY * dkl[i])
            t2 = a * n[i] + ir * dkl[i] * lY
            t3 = b * n[i] + ir * dYl[i] * lk
            out.append((t1 + t2 - t3) / 2)
    out.append(mpf(0))
    return out


SEQ = [2 * i for i in range(1, 15)]


def gbs(y, h):
    """One Gragg-Bulirsch-Stoer step, extrapolated until it stops moving."""
    f0 = rhs(y)
    table = []
    for j, m in enumerate(SEQ):
        d = h / m
        a, b = y, [u + d * v for u, v in zip(y, f0)]
        for _ in range(m - 1):
            f = rhs(b)
            a, b = b, [u + 2 * d * v for u, v in zip(a, f)]
        f = rhs(b)
        row = [[(u + v + d * w) / 2 for u, v, w in zip(a, b, f)]]
        for q in range(1, j + 1):
            c = mpf(1) / ((mpf(m) / SEQ[j - q]) ** 2 - 1)
            row.append([u + c * (u - v) for u, v in zip(row[q - 1], table[-1][q - 1])])
        if table:
            err = max(abs(u - v) / (1 + abs(u)) for u, v in zip(row[-1], table[-1][-1]))
            if err < TOL:
                return row[-1]
        table.append(row)
    return None


def advance(y, h):
    """GBS step with halving."""
    z = gbs(y, h)
    if z is not None:
        return z
    m = advance(y, h / 2)
    return advance(m, h / 2)


def dips(y, h, z, big_r):
    """Does a ray that is outside r = big_r at y and at z, a step h later, go
    below it in between? Secant steps to the turning point r dr/dlambda = 0."""
    slope = lambda w: dot3(w[1:4], rhs(w)[1:4])
    (a, fa), (b, fb) = (mpf(0), slope(y)), (h, slope(z))
    if not fa < 0 < fb:
        return False
    for _ in range(60):
        m = a - fa * (b - a) / (fb - fa)
        w = advance(y, m)
        r, fm = sqrt(dot3(w[1:4], w[1:4])), slope(w)
        # the distance to the minimum of r is of second order in the slope
        if r < big_r or abs(fm) < mpf(10) ** -14:
            return r < big_r
        (a, fa), (b, fb) = (b, fb), (m, fm)
    raise ArithmeticError("no turning point")


def trace(y, big_r):
    """Backward ray to the sphere r = big_r (hit) or outward past r = far."""
    far = 4 * max(sqrt(dot3(y[1:4], y[1:4])), mpf(3))
    speed = lambda y: sqrt(dot3(rhs(y)[1:4], rhs(y)[1:4]))
    for _ in range(400):
        r = sqrt(dot3(y[1:4], y[1:4]))
        k = rhs(y)[1:4]
        rdot = dot3(y[1:4], k) / r
        if r > far and rdot > 0:
            return False, y
        h = r / 3 / speed(y)
        z = advance(y, h)
        rz = sqrt(dot3(z[1:4], z[1:4]))
        if rz < big_r or dips(y, h, z, big_r):
            # Newton for the landing point from the start of the step
            w = y
            for _ in range(60):
                rw = sqrt(dot3(w[1:4], w[1:4]))
                d = rw - big_r
                if abs(d) < mpf(10) ** -26:
                    return True, w
                kw = rhs(w)[1:4]
                rd = dot3(w[1:4], kw) / rw
                step = -d / rd
                lim = rw / 3 / speed(w)
                step = max(-lim, min(lim, step))
                w = advance(w, step)
            raise ArithmeticError("no landing")
        y = z
    raise ArithmeticError("ray does not end")


def emit(c):
    """c: dict of f64 inputs. Prints inputs, then the outputs."""
    gm, rs, om = mpf(c["gm"]), mpf(c["radius"]), mpf(c["omega"])
    rg = 2 * gm / C ** 2
    unit_t = rg / C
    axis = unit3([mpf(v) for v in c["axis"]])
    mer = [mpf(v) for v in c["meridian"]]
    a = dot3(mer, axis)
    mer = unit3([m - a * x for m, x in zip(mer, axis)])
    big_r, rc = rs / rg, mpf(c["r"]) / rg
    pos = unit3([mpf(v) for v in c["position"]])
    vel = [mpf(v) for v in c["velocity"]]
    right = unit3([mpf(v) for v in c["right"]])
    up = [mpf(v) for v in c["up"]]
    a = dot3(up, right)
    up = unit3([m - a * x for m, x in zip(up, right)])
    fwd = cross3(up, right)  # right x up = -forward
    n = unit3([mpf(v) for v in c["sight"]])

    x = [rc * v for v in pos]
    P = Point(x)
    us, _ = P.static()
    gam = 1 / sqrt(1 - dot3(vel, vel))
    bv = P.of_w(vel)
    u = [gam * (us[i] + bv[i]) for i in range(4)]
    legs = [P.boost(u, P.of_w(v)) for v in (right, up, fwd)]
    comb = lambda w: [sum(w[j] * legs[j][i] for j in range(3)) for i in range(4)]
    N = comb(n)
    p = [u[i] - N[i] for i in range(4)]  # unit camera energy, along -n
    # sky basis: image right made orthogonal to n, and its companion with the
    # orientation of (right, up, forward)
    ex = unit3([(1 if i == 0 else 0) - n[0] * n[i] for i in range(3)])
    ey = cross3(n, ex)
    # static-frame angle of the sight line from the inward radial
    e_s = -P.dot(p, us)
    _, er = P.static()
    cos_xi = P.dot(p, er) / e_s
    back = [-v for v in P.lower(p)]
    y = [log(rc - 1) + mpf(c["t"]) / unit_t] + x + back[1:] + P.lower(comb(ex)) + P.lower(comb(ey)) + [back[0]]
    hit, z = trace(y, big_r)
    e_inf = z[15]  # -p_t of the forward photon (z holds the backward one)
    if not hit:
        X = z[1:4]
        r = sqrt(dot3(X, X))
        nn = [v / r for v in X]
        L = cross3(X, z[4:7])
        b = sqrt(dot3(L, L)) / e_inf
        rest = quad(lambda w: b / sqrt(1 - b * b * w * w * (1 - w)), [0, 1 / r])
        tau = unit3(cross3(cross3(nn, z[4:7]), nn))
        d = [cos(rest) * nn[i] + sin(rest) * tau[i] for i in range(3)]
        out = [0] + d + [1 / e_inf] + [mpf(0)] * 9 + [cos_xi, mpf(0)]
    else:
        X = z[1:4]
        S = Point(X)
        k = S.raise_([-z[15]] + [-v for v in z[4:7]])
        us, er = S.static()
        # emitter on the rigidly rotating surface
        v = cross3(axis, X)
        w = om * unit_t
        ue = [mpf(1)] + [w * q for q in v]
        s = 1 / sqrt(-S.dot(ue, ue))
        ue = [s * q for q in ue]
        e_em = -S.dot(k, ue)
        tri = [S.boost(ue, S.of_w([mpf(i == j) for j in range(3)])) for i in range(3)]
        kem = [S.dot(k, q) / e_em for q in tri]
        cos_em = dot3(kem, S.n)
        t_em = z[0] - log(big_r - 1)
        ph = w * t_em
        m2 = cross3(axis, mer)
        bx = [cos(ph) * mer[i] + sin(ph) * m2[i] for i in range(3)]
        by = [-sin(ph) * mer[i] + cos(ph) * m2[i] for i in range(3)]
        body = lambda q: [dot3(q, bx), dot3(q, by), dot3(q, axis)]
        nb = body(S.n)
        ep = unit3(cross3(S.n, kem))
        e4 = [sum(ep[j] * tri[j][i] for j in range(3)) for i in range(4)]
        cx = sum(e4[i] * z[7 + i] for i in range(4))
        cy = sum(e4[i] * z[11 + i] for i in range(4))
        assert abs(cx * cx + cy * cy - 1) < mpf(10) ** -22, "transport lost the norm"
        # static emission cosine, for the sensitivity of the comparison
        ca = S.dot(k, er) / -S.dot(k, us)
        delay = (mpf(c["t"]) / unit_t - t_em) * unit_t
        out = ([1] + nb + [1 / e_em, acos(nb[2]), atan2(nb[1], nb[0]), cos_em] + body(kem)
               + [delay, cx * cx - cy * cy, 2 * cx * cy, cos_xi, ca])
    flat = []
    for key in KEYS:
        flat += c[key] if isinstance(c[key], list) else [c[key]]
    print(" ".join(repr(float(v)) for v in flat), "|", " ".join(mp.nstr(v, 20) for v in out), flush=True)


KEYS = ["gm", "radius", "axis", "meridian", "omega", "r", "position", "velocity", "t", "right", "up", "sight"]


def case(rng):
    def direction():
        z, p = rng.uniform(-1, 1), rng.uniform(0, 6.283185307179586)
        s = (1 - z * z) ** 0.5
        return [float(s * cos(p)), float(s * sin(p)), z]

    gm = 1.3271244e26 * rng.uniform(1.0, 2.1)
    rg = 2 * gm / float(C) ** 2
    comp = rng.choice([rng.uniform(1.6, 2.2), rng.uniform(2.2, 4.0), rng.uniform(2.2, 4.0), rng.uniform(4, 40)])
    radius = rg * comp
    surface = rng.choice([1e-4, 1e-4, rng.uniform(0.0, 0.5)])  # v/c of the equator, static frame
    omega = surface * float(C) / radius * (1 - 1 / comp) ** 0.5
    r = radius * (1 + 10 ** rng.uniform(-3, 2.0))
    # a direction on the star's disc in the static frame (or just off it), then
    # the matching sight line in the camera
    pos, right, up = direction(), direction(), direction()
    vel = [v * rng.choice([0.0, rng.uniform(0, 0.3), rng.uniform(0, 0.9)]) for v in direction()]
    kappa = (radius / r) * ((1 - rg / r) / (1 - rg / radius)) ** 0.5
    star = rng.random() < 0.7
    if star:
        sx = kappa * rng.uniform(0, 1) ** 0.5 * 0.9999
        cx = (1 - sx * sx) ** 0.5
    else:
        xi = rng.uniform(1.02 * float(mp.asin(kappa)) if kappa < 0.98 else 1.6, 3.14)
        sx, cx = float(sin(xi)), float(cos(xi))
    t = unit3(cross3([mpf(v) for v in pos], [mpf(v) for v in direction()]))
    kd = [-cx * mpf(pos[i]) + sx * t[i] for i in range(3)]
    # aberration of the arrival direction, special relativity in the static frame
    rt = unit3([mpf(v) for v in right])
    a = dot3([mpf(v) for v in up], rt)
    ut = unit3([mpf(up[i]) - a * rt[i] for i in range(3)])
    ft = cross3(ut, rt)
    g = 1 / sqrt(1 - dot3(vel, vel))
    e = g * (1 + dot3(vel, kd))
    q = [g * vel[i] for i in range(3)]
    s = 1 + dot3(q, kd) / (1 + g)
    kc = [(kd[i] + q[i] * s) / e for i in range(3)]
    sight = [float(dot3(kc, w)) for w in (rt, ut, ft)]
    m = sum(v * v for v in sight) ** 0.5
    return dict(gm=gm, radius=radius, axis=direction(), meridian=direction(), omega=omega, r=r, position=pos,
                velocity=vel, t=rng.uniform(-0.01, 0.01), right=right, up=up, sight=[v / m for v in sight])


if __name__ == "__main__":
    rng = random.Random(int(sys.argv[1]))
    for _ in range(int(sys.argv[2])):
        emit(case(rng))
