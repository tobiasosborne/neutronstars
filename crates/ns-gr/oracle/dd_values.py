#!/usr/bin/env python3
"""mpmath values for the double-double unit test (hi lo pairs, 17 digits)."""
from mpmath import mp, mpf
mp.dps = 60


def pair(x):
    hi = float(x)
    return hi, float(x - mpf(hi))


F = {"sin": mp.sin, "cos": mp.cos, "sqrt": mp.sqrt, "ln": mp.log, "atanh": mp.atanh,
     "atan": mp.atan, "inv": lambda x: 1 / x, "mulpi": lambda x: x * mp.pi}
for k, f in F.items():
    xs = ["0.7", "0.031", "1e-9", "0.98"] if k == "atanh" else \
         ["0.7", "3.3", "1e-9", "12.5", "0.785", "2.3561", "1.0000001"] + (["-4.7", "-0.2"] if k in ("sin", "cos", "atan", "mulpi") else ["1e-30", "3e20"])
    for s in xs:
        x = mpf(s) / 3 * 3 + mpf(10) ** -25
        h, l = pair(x)
        y = f(mpf(h) + mpf(l))
        print(k, *map(repr, (h, l)), *map(repr, pair(y)))
