"""Independent oracle: Sommerfeld-Biedenharn closed form with mpmath 2F1 (van Hoof 2014)."""
import sys
from mpmath import mp, mpf, mpc, hyp2f1, gamma, exp, pi, sqrt, quad, inf
mp.dps = 60
def gff(ei, w):
    ei, w = mpf(ei), mpf(w)
    a, b = 1/sqrt(ei), 1/sqrt(ei+w)
    mp.dps = int(60 + 8*float(a+b))
    x = -4*a*b/(a-b)**2; be = (a+b)/(a-b)
    I = []
    for l in (0, 1):
        G = be**(-1j*(a+b))*hyp2f1(l+1-1j*b, l+1-1j*a, 2*l+2, x)
        I.append((-x)**(l+1)/4*exp(pi*(a-b)/2)*abs(gamma(l+1+1j*a)*gamma(l+1+1j*b))/gamma(2*l+2)*G.real)
    r = 2*sqrt(mpf(3))/(pi*a*b)*((a*a+b*b+2*a*a*b*b)*I[0]-2*a*b*sqrt(1+a*a)*sqrt(1+b*b)*I[1])*I[0]
    mp.dps = 60
    return +r
if __name__ == "__main__":
    print("# eps_i w g_ff  (mpmath, >= 60 digits)")
    for ei in ("1e-3","1e-2","0.1","1","7.5","1e2","1e4","1e6"):
        for w in ("1e-8","1e-5","1e-2","0.3","1","20","1e3","1e6"):
            print(ei, w, mp.nstr(gff(ei, w), 20), flush=True)
