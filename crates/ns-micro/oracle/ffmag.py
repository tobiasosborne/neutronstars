"""Oracle for ffmag.rs, two formulations, both different from the harmonic code.
F rows: PC03 eq. 44 as printed (fixed ion), quadrature in y, 20 digits.
P rows: finite proton mass, Landau-resolved k-space sum: S_e(ground level) times the
        proton Boltzmann-weighted Landau form factors, k_z integral by quadrature."""
from mpmath import *
import sys
mp.dps = 20
def pc03(u, be):
    u, be = mpf(u), mpf(be)
    th = (1+exp(-be))/(1-exp(-be))
    def term(n, al):
        xn0 = abs(u-n*be)
        def f(v):
            y = exp(v); ze = sqrt(1+2*th*y+y*y); x = xn0*sqrt(mpf(1)/4+y/be)
            A = x*besselk(1, x)/(y+be/4) if al == 0 else (y+th+abs(n)*ze)/ze**2*besselk(0, x)
            return y*y/ze*A/((y+th+ze)*sinh(be/2))**abs(n)
        hi = log(be*(130/xn0)**2)
        return quad(f, linspace(-26, hi, 7))
    N = int(48/be)+2
    out = []
    for al in (0, 1):
        s = mpf(0); n = 0; k = int(u/be)
        for n in range(-N, k+N+1): s += term(n, al)
        out.append(mpf(3)/4*exp(u/2)*s)
    return out
MU = mpf('9.1093837015e-28')/mpf('1.67262192369e-24')
def finite(u, ze):
    """Lambda from Fermi's golden rule. The proton structure factor is built from
    |<n'|e^{ikr}|n>|^2 = (n<!/n>!) x^{|n-n'|} e^{-x} L^2, x = k_t^2 hbar c/(2eB)."""
    u, ze = mpf(u), mpf(ze); zp = MU*ze; r = 1+MU
    mp.dps = 18
    nmax = int(45/zp)+2
    def S(d, x):   # sum over n of Boltzmann * form factor for n -> n + d
        s = mpf(0)
        for n in range(max(0, -d), nmax):
            a, b = min(n, n+d), abs(d)
            s += (1-exp(-zp))*exp(-n*zp)*factorial(a)/factorial(a+b)*x**b*exp(-x)*laguerre(a, b, x)**2
        return s
    # Lambda = 3/(4 pi^1.5) e^{u/2} Int ds ... ; undo the thermal shift: e^{u/2} S_sym = S.
    # kt^2 in units where b_e = kt^2/zeta_e => x = kt^2/zeta_e for both particles.
    tot = [mpf(0), mpf(0)]
    dmax = int(u/zp)+int(25/zp)+3
    for d in range(-int(40/zp)-2, dmax):
        w = u - d*zp     # energy given to z motion
        def fz(T):       # Int dkz sqrt(pi/r)/|kz| e^{-r kz^2/4 + w/2 - w^2/(4 r kz^2)} g(kz)
            def g(t, p):
                kz2 = exp(t)
                return kz2**p/(kz2+T)**2*exp(-r*kz2/4+w/2-w*w/(4*r*kz2))
            lo = log(w*w/(4*r)/50)-1; hi = log(4*(60+abs(w))/r)
            pts = linspace(min(lo, hi-2), hi, 5)
            return sqrt(pi/r)*quad(lambda t: g(t, 1), pts), sqrt(pi/r)*quad(lambda t: g(t, 0), pts)
        def h(t):
            T = exp(t); a, b = fz(T); e = pi*exp(-T/ze)*S(d, T/ze)*T
            return e*a, e*b*T/2
        # trapezoid in ln T, analytic integrand
        H = mpf(1)/4; t = log(ze)+4; s = [mpf(0), mpf(0)]
        while t > log(ze)-44:
            a, b = h(t); s[0] += a; s[1] += b; t -= H
        tot[0] += H*s[0]; tot[1] += H*s[1]
    c = 3/(4*pi**1.5)
    return [c*tot[0], c*tot[1]]
if __name__ == "__main__":
    which = sys.argv[1]
    if which == "F":
        for u, be in [a.split(",") for a in sys.argv[2:]]:
            a = pc03(u, be); print("F", u, be, nstr(a[0], 18), nstr(a[1], 18), flush=True)
    else:
        for a in sys.argv[2:]:
            u, z = a.split(",")
            r = finite(u, z); print("P", u, z, nstr(r[0], 14), nstr(r[1], 14), flush=True)
