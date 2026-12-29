"""Oracle for vacuum.rs: closed Gamma-function form of Heyl & Hernquist (PLCH04 A2-A6)
with the normalisation constant computed, 40 digits."""
from mpmath import *
mp.dps = 40
al = mpf('7.2973525693e-3')
X = lambda x: 2*loggamma(x/2)-1/(3*x)-log(4*pi/x)+x+x*log(2/x)
C0 = -8*quad(loggamma, [0.5, 1])+2*log(4*pi)-8*(mpf(1)/12-zeta(-1, derivative=1))-0.5-mpf(7)/3*log(2)
print("# b a_hat q m ; C0 =", nstr(C0, 20))
for b in "1e-3 0.02 0.07 0.2265 0.3 0.4 1 2.265 10 300".split():
    b = mpf(b); x = 1/b; d = diff(X, x)
    a = al/(2*pi)*(x*X(x)-2*quad(X, linspace(1, x, 9))-C0)
    q = al/(2*pi)*(2/(9*x*x)-mpf(2)/3*d)-a
    m = al/(2*pi)*(x*X(x)-x*x*d)
    print(nstr(b, 20), nstr(a, 20), nstr(q, 20), nstr(m, 20))
