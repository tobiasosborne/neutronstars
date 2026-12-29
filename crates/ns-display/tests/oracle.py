"""Independent reference values for ns-display. Run: python3 -I oracle.py <refs dir> > oracle.txt
scipy and mpmath only; shares no code with the crate."""
import sys
import numpy as np
from scipy.integrate import quad

C, H, K = 2.99792458e10, 6.62607015e-27, 1.380649e-16
t = np.loadtxt(sys.argv[1] + "/data/cie1931_2deg_cvrl.csv", delimiter=",")


def planck_over_t_lambda(lam_nm, u):
    lam = lam_nm * 1e-7
    x = H * C * u / (lam * K)
    g = 1.0 if x == 0 else x / np.expm1(x)
    return 2 * C * K / lam**4 * g  # B_lambda / T, per cm


for u in (0.0, 1e-6, 2e-6, 1e-4, 1 / 5772.0, 5e-4):
    s = []
    for c in (1, 2, 3):
        v = 0.0
        for a, b, fa, fb in zip(t[:-1, 0], t[1:, 0], t[:-1, c], t[1:, c]):
            v += quad(lambda l: planck_over_t_lambda(l, u) * (fa + (fb - fa) * (l - a)), a, b, epsabs=0, epsrel=1e-12)[0]
        s.append(683 * 1e-3 * 1e-7 * v)
    n = sum(s)
    print("planck", repr(float(u)), repr(float(s[0] / n)), repr(float(s[1] / n)), repr(float(s[1])))

# ---- Bessel functions and pixel integrals of the PSF -------------------------------------
import mpmath as mp
from scipy.special import jv
from scipy.integrate import dblquad

for x in (0.0, 0.5, 3.8, 12.0, 24.999, 25.001, 60.0, 1234.5):
    print("bessel", repr(x), repr(float(mp.besselj(0, x))), repr(float(mp.besselj(1, x))))

# Camera.standard(3840) at 550 nm, straight from the OTF: Hankel transform for the scattered part,
# Airy pattern for the direct part, 2-D quadrature over the pixel.
D, f, p, lam, delta, ell = 1.25, 3.5, 3.6 / 3840, 550e-7, 1.4e-6, 2.0e-3
px = p / f
s2 = (2 * np.pi * delta / lam) ** 2
kap = np.pi * D * px / lam


def otf0(q):
    return 2 / np.pi * (np.arccos(q) - q * np.sqrt(1 - q * q)) if q < 1 else 0.0


def scattered(r):  # per square pixel
    # int 2 pi s ds/lam^2 OTF0(s/D) [exp(-s2(1-e^{-s/l})) - e^{-s2}] J0(2 pi s th/lam), s in units of ell
    k = 2 * np.pi * ell * r * px / lam
    g = lambda s: s * otf0(s * ell / D) * np.exp(-s2) * np.expm1(s2 * np.exp(-s)) * jv(0, k * s)
    v = 0.0
    step = np.pi / max(k, 1.0)
    a = 0.0
    while a < 42:
        v += quad(g, a, a + step, epsabs=1e-17, epsrel=1e-12)[0]
        a += step
    return 2 * np.pi * (ell / lam) ** 2 * px**2 * v


gx, gw = np.polynomial.legendre.leggauss(7)
fx, fw = np.polynomial.legendre.leggauss(60)
for dx, dy in ((0, 0), (1, 0), (1, 1), (2, 1), (5, 0), (9, 4), (13, 5), (20, 0), (60, 25)):
    sc = sum(0.25 * a * b * scattered(np.hypot(dx + u / 2, dy + v / 2)) for u, a in zip(gx, gw) for v, b in zip(gx, gw))
    u, v = np.meshgrid(dx + fx / 2, dy + fx / 2)
    r = np.hypot(u, v)
    air = (0.25 * np.outer(fw, fw) * jv(1, kap * r) ** 2 / (np.pi * r * r)).sum() * np.exp(-s2)
    print("psf", dx, dy, repr(float(air)), repr(float(sc)))

# ---- PQ, 40 digits ---------------------------------------------------------------------------
mp.mp.dps = 40
m1, m2 = mp.mpf(2610) / 16384, mp.mpf(2523) / 4096 * 128
c1, c2, c3 = mp.mpf(3424) / 4096, mp.mpf(2413) / 4096 * 32, mp.mpf(2392) / 4096 * 32
for f_d in ("0.001", "0.1", "1", "100", "203", "1000", "4000"):
    y = (mp.mpf(f_d) / 10000) ** m1
    print("pq", f_d, repr(float(((c1 + c2 * y) / (1 + c3 * y)) ** m2)))
