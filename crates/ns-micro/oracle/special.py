"""Oracle for special.rs. K rows: x, e^x K0, e^x K1. G rows: x, lnGamma, psi."""
from mpmath import mp, mpf, besselk, exp, loggamma, digamma, nstr
mp.dps = 30
print("# mpmath, 30 digits")
for x in "1e-8 1e-4 0.01 0.1 0.5 1 1.5 1.9 1.999999 2 2.000001 2.5 3 4.4 7.3 12 20 35 60 150 700 1e4 1e8".split():
    x = mpf(x); print("K", nstr(x, 20), nstr(exp(x)*besselk(0, x), 20), nstr(exp(x)*besselk(1, x), 20))
for x in "0.01 0.3 0.5 1 1.4616 2 2.7 4 5.5 8 11.9 12.1 17 25 40 100 1e3 1e5".split():
    x = mpf(x); print("G", nstr(x, 20), nstr(loggamma(x), 20), nstr(digamma(x), 20))
