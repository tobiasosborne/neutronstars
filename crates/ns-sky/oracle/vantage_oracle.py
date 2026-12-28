"""Independent 50-digit oracle for the change of vantage point (mpmath).

Shares no code or formula arrangement with crates/ns-sky/src/astro.rs: the
light-time equation is solved by bisection on the emission time, and the
boost is a 4-vector Lorentz matrix.  Prints the rows used in tests/astro.rs.
"""
from mpmath import mp, mpf, matrix, sqrt, sin, cos, pi, asin, atan2, norm
mp.dps = 50
AU = mpf(149597870700); PC = AU*648000/pi; YR = mpf(365.25)*86400; C = mpf(299792458)
c = C*YR/PC                     # pc / yr
MAS = pi/180/3600/1000; deg = pi/180
def uv(a, d): return matrix([cos(d)*cos(a), cos(d)*sin(a), sin(d)])
def star(ra, dec, plx, pmra, pmdec, vr):
    a, d = mpf(ra)*deg, mpf(dec)*deg
    r = uv(a, d); p = matrix([-sin(a), cos(a), 0]); q = matrix([-sin(d)*cos(a), -sin(d)*sin(a), cos(d)])
    b = 1000/mpf(plx); v_r = mpf(vr)*1000*YR/PC
    # apparent proper motion is per unit reception time: dT_obs/dt_em = 1 + v_r/c
    v = b*(p*mpf(pmra)*MAS + q*mpf(pmdec)*MAS)*(1 + v_r/c) + r*v_r
    return r*b, v
def dot(a, b): return sum(a[i]*b[i] for i in range(3))
def see(b0, v, X, tcam, beta):
    """position at emission time t (yr, 0 = J2016.0 reception at the Sun)"""
    te0 = -norm(b0)/c
    f = lambda t: (t + norm(b0 + v*(t - te0) - X)/c) - tcam
    lo, hi = mpf(-10)**7, mpf(10)**7
    for _ in range(200):
        m = (lo + hi)/2
        if f(m) > 0: hi = m
        else: lo = m
    w = b0 + v*(m - te0) - X; d = norm(w); n = w/d
    b2 = dot(beta, beta)
    if b2 == 0: return n, d, mpf(1), m - te0
    g = 1/sqrt(1 - b2)
    # photon 4-momentum k = (1, -n); boost with Lambda, new direction = -k'
    k0 = g*(1 + dot(beta, n))
    kv = matrix([-n[i] + ((g - 1)*dot(beta, -n)/b2 - g)*beta[i] for i in range(3)])
    np = -kv/norm(kv)
    return np, d, k0, m - te0
def show(name, ra, dec, plx, pmra, pmdec, vr, dns=123, mu=mpf('331.2'), pa=mpf('100.3')):
    a = (18 + mpf(56)/60 + mpf('35.11')/3600)*15*deg; d = -(37 + mpf(54)/60 + mpf('30.5')/3600)*deg
    X = uv(a, d)*dns
    p = matrix([-sin(a), cos(a), 0]); q = matrix([-sin(d)*cos(a), -sin(d)*sin(a), cos(d)])
    beta = dns*mu*MAS*(p*sin(pa*deg) + q*cos(pa*deg))/c
    b0, v = star(ra, dec, plx, pmra, pmdec, vr) if plx else (matrix([0,0,0]), matrix([0,0,0]))
    n, dd, g, s = see(b0, v, X, -mpf(dns)/c, beta)
    print(f'    ("{name}", [{ra}, {dec}, {plx}, {pmra}, {pmdec}, {vr}],\n     [{", ".join(mp.nstr(n[i], 20) for i in range(3))}], {mp.nstr(dd, 18)}, {mp.nstr(g, 18)}, {mp.nstr(s, 12)}),')
if __name__ == "__main__":
    print("c pc/yr", mp.nstr(c, 20))
    show("Sun", 0, 0, 0, 0, 0, 0)
    show("Barnard", 269.44850252543836, 4.739420051112412, 546.975939730948, -801.5509783684709, 10362.394206546573, -110.46822)
    show("Sirius-like", 101.28715533, -16.71611586, 379.21, -546.01, -1223.07, -5.5)
    show("near RX J1856", 284.2, -37.5, 8.2, 40.0, -60.0, 35.0)
    show("far", 10.0, 80.0, 0.1, 1.0, -2.0, 100.0)
