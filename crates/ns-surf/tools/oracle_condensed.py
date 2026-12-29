"""Independent oracle for the condensed-surface boundary problem.

Different route from the Rust kernel, at 40 digits: the 3x3 wave equation's
determinant is expanded to the quartic in q, its roots found by mpmath, each
nullvector taken from cofactors, and tangential continuity solved with mpmath
LU. Writes tests/data/condensed_oracle.csv. Run with mpmath in a venv.
"""
import random
import sys

from mpmath import mp, mpc, mpf, matrix, lu_solve, polyroots, sqrt, sin, cos

mp.dps = 40


def tensor(ep, em, el, b):
    perp, g = (ep + em) / 2, (ep - em) / 2
    cross = [[0, -b[2], b[1]], [b[2], 0, -b[0]], [-b[1], b[0], 0]]
    return [[(perp if i == j else 0) + (el - perp) * b[i] * b[j] - mpc(0, 1) * g * cross[i][j]
             for j in range(3)] for i in range(3)]


def wave(e, s, q):
    return [[e[0][0] - q * q, e[0][1], e[0][2] + s * q],
            [e[1][0], e[1][1] - s * s - q * q, e[1][2]],
            [e[2][0] + s * q, e[2][1], e[2][2] - s * s]]


def det3(m):
    return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))


def reflect(ep, em, el, mu, b):
    s = sqrt(1 - mu * mu)
    e = tensor(ep, em, el, b)
    # quartic coefficients from five samples
    xs = [mpf(k) for k in (-2, -1, 0, 1, 2)]
    v = matrix(5, 5)
    rhs = matrix(5, 1)
    for i, x in enumerate(xs):
        for j in range(5):
            v[i, j] = x ** (4 - j)
        rhs[i] = det3(wave(e, s, x))
    co = lu_solve(v, rhs)
    roots = polyroots([co[i] for i in range(5)], maxsteps=500, extraprec=200)
    down = [q for q in roots if q.imag < 0]
    assert len(down) == 2, roots
    cols = []
    for q in down:
        m = wave(e, s, q)
        best = None
        for i in range(3):
            for j in range(i + 1, 3):
                a, c = m[i], m[j]
                x = [a[1] * c[2] - a[2] * c[1], a[2] * c[0] - a[0] * c[2], a[0] * c[1] - a[1] * c[0]]
                n = sum(abs(t) ** 2 for t in x)
                if best is None or n > best[0]:
                    best = (n, x)
        ex, ey, ez = [t / sqrt(best[0]) for t in best[1]]
        cols.append([ex, ey, -q * ey, q * ex - s * ez])
    a = matrix(4, 4)
    wr = [[0, mu], [1, 0], [-mu, 0], [0, 1]]
    wi = [[0, mu], [1, 0], [mu, 0], [0, -1]]
    for i in range(4):
        a[i, 0], a[i, 1] = wr[i][0], wr[i][1]
        a[i, 2], a[i, 3] = -cols[0][i], -cols[1][i]
    r = []
    for k in range(2):
        rhs = matrix([-wi[i][k] for i in range(4)])
        sol = lu_solve(a, rhs)
        r.append([sol[0], sol[1]])
    return [[r[0][0], r[1][0]], [r[0][1], r[1][1]]]


def main(out):
    rng = random.Random(1856)
    rows = []
    for _ in range(120):
        def eps(neg):
            mag = mpf(10) ** mpf(rng.uniform(-3, 4))
            re = 1 + (-mag if rng.random() < neg else mag)
            return mpc(re, mag * mpf(10) ** mpf(rng.uniform(-6, 0)))
        ep, em, el = eps(0.3), eps(0.6), eps(0.9)
        mu = mpf(rng.uniform(0.01, 0.999))
        tb, ph = mpf(rng.uniform(0, 3.14159)), mpf(rng.uniform(0, 6.28318))
        # doubles in, so both sides see identical inputs
        ep, em, el = [mpc(float(z.real), float(z.imag)) for z in (ep, em, el)]
        mu, tb, ph = mpf(float(mu)), mpf(float(tb)), mpf(float(ph))
        b = [sin(tb) * cos(ph), -sin(tb) * sin(ph), cos(tb)]
        r = reflect(ep, em, el, mu, b)
        vals = [ep.real, ep.imag, em.real, em.imag, el.real, el.imag, mu, tb, ph]
        for i in range(2):
            for j in range(2):
                vals += [r[i][j].real, r[i][j].imag]
        rows.append(",".join(repr(float(v)) for v in vals))
    with open(out, "w") as f:
        f.write("ep_re,ep_im,em_re,em_im,el_re,el_im,mu,theta_bn,phi_k,"
                "rss_re,rss_im,rsp_re,rsp_im,rps_re,rps_im,rpp_re,rpp_im\n")
        f.write("\n".join(rows) + "\n")


main(sys.argv[1])
