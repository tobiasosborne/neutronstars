"""Is the metric of gr.kerr-line-element-bl a vacuum solution, and is its a = 0
case gr.schwarzschild-line-element? Ricci tensor from the printed line element by
numerical differentiation at 80 digits. Also gr.static-tetrad (orthonormality)
and the conservation of gr.null-geodesic-constants from the Christoffel symbols.
`python3 crates/ns-gr/oracle/metric_check.py`; exit code 1 on failure.
Last, the size of the frame dragging that ns-gr leaves out (DERIVATION.md 9),
from equatorial photons of the same Kerr metric.
"""
import sys
from mpmath import mp, mpf, sin, cos, sqrt, matrix, inverse, quad, findroot, pi

mp.dps = 80
H = mpf(10) ** -16  # central differences: error h^2 (first and second derivatives)


def metric(q, a):
    t, r, th, ph = q
    D, rho2 = r * r - 2 * r + a * a, r * r + a * a * cos(th) ** 2
    S2 = (r * r + a * a) ** 2 - a * a * D * sin(th) ** 2
    w = 2 * a * r / S2
    g = matrix(4, 4)
    p = S2 / rho2 * sin(th) ** 2
    g[0, 0] = -rho2 * D / S2 + p * w * w
    g[0, 3] = g[3, 0] = -p * w
    g[1, 1], g[2, 2], g[3, 3] = rho2 / D, rho2, p
    return g


def shifted(q, i, s):
    return [x + (s * H if k == i else 0) for k, x in enumerate(q)]


def christoffel(q, a):
    gi = inverse(metric(q, a))
    d = []
    for k in range(4):
        # Richardson: error h^4
        f = lambda s: metric(shifted(q, k, s), a)
        d.append((8 * (f(1) - f(-1)) - (f(2) - f(-2))) / (12 * H))
    G = [[[sum(gi[m, s] * (d[j][s, i] + d[i][s, j] - d[s][i, j]) for s in range(4)) / 2 for j in range(4)] for i in range(4)] for m in range(4)]
    return G


def ricci(q, a):
    G = christoffel(q, a)
    dG = []
    for k in range(4):
        g = {s: christoffel(shifted(q, k, s), a) for s in (-2, -1, 1, 2)}
        dG.append([[[(8 * (g[1][m][i][j] - g[-1][m][i][j]) - (g[2][m][i][j] - g[-2][m][i][j])) / (12 * H) for j in range(4)] for i in range(4)] for m in range(4)])
    R = matrix(4, 4)
    big = mpf(0)
    for i in range(4):
        for j in range(4):
            terms = [dG[k][k][i][j] for k in range(4)] + [-dG[j][k][i][k] for k in range(4)]
            terms += [G[k][k][l] * G[l][i][j] for k in range(4) for l in range(4)] + [-G[k][j][l] * G[l][i][k] for k in range(4) for l in range(4)]
            R[i, j] = sum(terms)
            big = max(big, max(abs(x) for x in terms))
    return R, big


ok = True


def report(what, err, tol):
    global ok
    ok &= err <= tol
    print(f"{'ok ' if err <= tol else 'BAD'} {what:66s} {mp.nstr(err, 3):>10s}  tol {mp.nstr(mpf(tol), 2)}")


for a in (mpf(0), mpf("0.7")):
    worst = mpf(0)
    for r, th in ((mpf("3.3"), mpf("0.9")), (mpf(7), mpf("1.5")), (mpf(50), mpf("2.6"))):
        R, big = ricci([mpf(0), r, th, mpf("0.3")], a)
        worst = max(worst, max(abs(R[i, j]) for i in range(4) for j in range(4)) / big)
    report(f"Ricci tensor of gr.kerr-line-element-bl, a = {mp.nstr(a, 2)}, rel. to its terms", worst, mpf(10) ** -40)
# the test can fail: a wrong power in the lapse
keep = metric
metric = lambda q, a: (lambda g: (g.__setitem__((0, 0), -(1 - 2 / q[1]) * (1 + mpf("1e-6") / q[1] ** 2)), g)[1])(keep(q, a))
R, big = ricci([mpf(0), mpf(7), mpf("1.5"), mpf(0)], mpf(0))
bad = max(abs(R[i, j]) for i in range(4) for j in range(4)) / big
print(f"    control: the lapse changed by 1e-6/r^2 gives {mp.nstr(bad, 3)}")
ok &= bad > mpf(10) ** -12
metric = keep
worst = mpf(0)
for r, th in ((mpf("3.3"), mpf("0.9")), (mpf(50), mpf("2.6"))):
    g = metric([0, r, th, 0], mpf(0))
    f = 1 - 2 / r
    want = [-f, 1 / f, r * r, r * r * sin(th) ** 2]
    for i in range(4):
        for j in range(4):
            worst = max(worst, abs(g[i, j] - (want[i] if i == j else 0)) / r**2)
    legs = [1 / sqrt(f), sqrt(f), 1 / r, 1 / (r * sin(th))]
    for i in range(4):
        worst = max(worst, abs(legs[i] ** 2 * g[i, i] - (-1 if i == 0 else 1)))
report("a = 0 is gr.schwarzschild-line-element, gr.static-tetrad orthonormal", worst, mpf(10) ** -70)

# d(u_t)/dl, d(u_phi)/dl and d(u.u)/dl along a geodesic, from the Christoffel symbols
worst = mpf(0)
for b, r in ((mpf("6.5"), mpf(9)), (mpf(3), mpf(4))):
    f = 1 - 2 / r
    u = [1 / f, sqrt(1 - b * b * f / r**2), mpf(0), b / r**2]  # gr.null-geodesic-components
    q = [mpf(0), r, mp.pi / 2, mpf(0)]
    g = metric(q, mpf(0))
    worst = max(worst, abs(sum(g[i, i] * u[i] ** 2 for i in range(4))))
    G = christoffel(q, mpf(0))
    acc = [-sum(G[m][i][j] * u[i] * u[j] for i in range(4) for j in range(4)) for m in range(4)]
    for m in (0, 3):
        dg = (metric(shifted(q, 1, 1), mpf(0))[m, m] - metric(shifted(q, 1, -1), mpf(0))[m, m]) / (2 * H)
        worst = max(worst, abs(dg * u[1] * u[m] + g[m, m] * acc[m]))
    # and u^r of the closed form changes as the geodesic equation says
    dur = (sqrt(1 - b * b * (1 - 2 / (r + H)) / (r + H) ** 2) - sqrt(1 - b * b * (1 - 2 / (r - H)) / (r - H) ** 2)) / (2 * H)
    worst = max(worst, abs(dur * u[1] - acc[1]))
report("null geodesic components: null, u_t and u_phi constant, geodesic", worst, mpf(10) ** -28)

# --- frame dragging: r_g units, first order in a_J, photons in the equatorial plane
mp.dps = 25
R_CM, PERIOD, C = mpf("1.2e6"), mpf("7.05520288"), mpf(29979245800)  # obs.rxj1856-spin-period
a_cm = 2 * pi / PERIOD * R_CM**2 / C  # a_J = J/(M c) for the moment of inertia M R^2


def inv(r, a):  # contravariant equatorial components, M = 1/2 so that r_g = 1
    g = metric([mpf(0), 2 * r, pi / 2, mpf(0)], 2 * a)  # lengths in units of M
    tt, tp, pp = g[0, 0], g[0, 3] / 2, g[3, 3] / 4
    d = tt * pp - tp * tp
    return pp / d, -tp / d, tt / d, 1 / g[1, 1]


def swept(b, R, a):  # azimuth from R to infinity for p_t = -1, p_phi = b
    def f(s):  # 1/r = (1 - s^2)/R
        r = R / (1 - s * s)
        tt, tp, pp, rr = inv(r, a)
        return (b * pp - tp) / rr / sqrt(-(tt - 2 * b * tp + b * b * pp) / rr) * r * r * 2 * s / R
    return quad(f, [mpf(0), mpf("0.25"), mpf(1) - mpf(10) ** -18])


def limb(R, a, sign):  # |b| of the ray tangent to the surface
    def f(b):
        tt, tp, pp, _ = inv(R, a)
        return tt - 2 * sign * b * tp + b * b * pp
    return findroot(f, R / sqrt(1 - 1 / R))


print(f"frame dragging, a_J = {mp.nstr(a_cm, 4)} cm (moment of inertia M R^2, R = 12 km):")
eps = mpf(10) ** -8
top = [mpf(0)] * 2
for comp in (mpf("1.6"), mpf(2), mpf("2.7"), mpf(4)):
    a = a_cm / (R_CM / comp)  # in r_g
    bm = limb(comp, mpf(0), 1)
    shift = max(abs(limb(comp, eps, s) / limb(comp, mpf(0), s) - 1) for s in (1, -1)) / eps * a
    # displacement on the camera's sky of a fixed surface point, in radii of the disc
    dphi, move = mpf(0), mpf(0)
    for k in (-mpf("0.95"), -mpf("0.5"), mpf(0), mpf("0.5"), mpf("0.95")):
        b = k * bm
        d = (swept(b, comp, eps) - swept(b, comp, -eps)) / (2 * eps) * a
        slope = (swept(b + eps, comp, mpf(0)) - swept(b - eps, comp, mpf(0))) / (2 * eps)
        dphi, move = max(dphi, abs(d)), max(move, abs(d / slope) / bm)
    dg = a * bm / comp**3  # the photon's energy for the dragged surface: 1 - omega_drag b
    print(f"    R = {mp.nstr(comp, 3)} r_g: longitude {mp.nstr(dphi, 2)} rad, on the sky {mp.nstr(max(move, shift), 2)} disc radii, g {mp.nstr(dg, 2)}")
    top = [max(top[0], move, shift), max(top[1], dg)]
report("frame dragging on the sky, disc radii, R >= 1.6 r_g", top[0], mpf("4e-5"))
report("frame dragging in the frequency ratio, R >= 1.6 r_g", top[1], mpf("4e-5"))
sys.exit(not ok)
