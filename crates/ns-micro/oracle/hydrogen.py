"""Hydrogen in a magnetic field, infinite proton mass: independent oracle.

Formulation unrelated to src/hydrogen.rs: a global basis of anisotropic
Gaussians rho^m z^p exp(-a rho^2 - b z^2), closed-form matrix elements with the
diamagnetic term kept explicitly, 100-digit ball arithmetic (python-flint).
The energies are variational upper bounds; two basis sizes are printed so the
reader sees the convergence. Usage: hydrogen.py > hydrogen.txt
"""
import sys
from concurrent.futures import ProcessPoolExecutor
from flint import arb, arb_mat, ctx

ctx.dps = 100
PI = arb.pi()


def coul(A, B, m, p):
    """int_0^oo du (A+u^2)^-(m+1) (B+u^2)^-(p+1/2), for p in {0, 1}."""
    # I(0,0) closed form; higher ones by the two contiguous relations.
    d = A - B
    if abs(float(d)) < 1e-30 * float(A):
        d = A * arb("1e-40")
    if d > 0:
        k = (d / A).sqrt()
        i00 = k.atanh() / (A * d).sqrt()
    else:
        k = (-d / A).sqrt()
        i00 = k.atan() / (A * -d).sqrt()
    # i01 from partial fractions
    # 1/((A+u^2)(B+u^2)) = [1/(B+u^2) - 1/(A+u^2)]/(A-B)
    # and int (B+u^2)^(-3/2) = 1/B
    if m == 0:
        return i00 if p == 0 else (1 / B - i00) / d
    if m == 1:
        # -d/dA of I(0,p), with 2 A (A-B) dI00/dA = 1 - (2A - B) I00
        di00 = (1 - (2 * A - B) * i00) / (2 * A * d)
        if p == 0:
            return -di00
        return -(-di00 / d - (1 / B - i00) / d**2)
    raise ValueError(m)


def solve(gamma, m, p, exps, kappas, want=1):
    """Lowest state; returns E - gamma(|m|+m+1)/2 with m -> -|m| (E0 = gamma/2)."""
    g = arb(gamma)
    bas = [(g / 4 + k * b, b) for b in exps for k in kappas]
    n = len(bas)
    H, S = arb_mat(n, n), arb_mat(n, n)
    for i in range(n):
        a1, b1 = bas[i]
        for j in range(i + 1):
            a2, b2 = bas[j]
            A, B = a1 + a2, b1 + b2
            # m <= 1, so m! = 1. radial int rho^(2m+1) e^(-A rho^2) = m!/(2 A^(m+1)); z: Gamma(p+1/2) B^-(p+1/2)
            zz = PI.sqrt() * (1 if p == 0 else arb(1) / 2) / (B.sqrt() * B**p)
            s = zz / (2 * A ** (m + 1))
            # kinetic from grad.grad, e^{im phi} rho^m: 2-D oscillator identity
            # T_rho = 2 (m+1) a1 a2/A,  T_z = (2p+1) b1 b2/B   (times s)
            t = (2 * (m + 1) * a1 * a2 / A + (2 * p + 1) * b1 * b2 / B) * s
            dia = g * g / 8 * (m + 1) / A * s
            # 1/r = 2/sqrt(pi) int du e^{-u^2 r^2}
            v = -(2 / PI.sqrt()) * coul(A, B, m, p) / 2 * PI.sqrt() * (1 if p == 0 else arb(1) / 2)
            # paramagnetic term for -|m|: -gamma |m|/2; E0 = gamma/2
            h = t + dia + v - (g * m / 2 + g / 2) * s
            H[i, j] = H[j, i] = h.mid()
            S[i, j] = S[j, i] = s.mid()
    x = arb_mat(n, 1, [1] * n)
    import math
    e = arb(-0.35 * math.log(1 + gamma) ** 2 - 0.55)
    for _ in range(8):
        x = (H - e * S).solve(S * x, algorithm="approx")
        x = arb_mat(n, 1, [x[i, 0].mid() for i in range(n)])
        e = ((x.transpose() * (H * x))[0, 0] / (x.transpose() * (S * x))[0, 0]).mid()
        nn = (x.transpose() * (S * x))[0, 0].sqrt().mid()
        x = arb_mat(n, 1, [(x[i, 0] / nn).mid() for i in range(n)])
    return e


def job(a):
    gamma, m, p, size = a
    n, ks = size
    import math
    # smallest exponent follows the longitudinal decay constant; the odd state is field-free-like
    lo = 0.02 if p else 0.03 * (1 + 0.25 * math.log(1 + gamma)) ** 2
    n += int(1.2 * math.log(1 + gamma))
    hi = 1e5 * (1 + gamma)
    q = (hi / lo) ** (1 / (n - 1))
    exps = [arb(lo * q**i).mid() for i in range(n)]
    return a, solve(gamma, m, p, exps, [arb(k) for k in ks]).str(16, radius=False)


if __name__ == "__main__":
    sizes = [(26, (0, 0.25, 0.6, 1, 1.6, 3)), (32, (0, 0.12, 0.35, 0.7, 1, 1.5, 2.5, 5))]
    pts = [(1.0, 0, 0), (42.5, 0, 0), (42.5, 1, 0), (4250.0, 0, 0), (4250.0, 1, 0), (42500.0, 0, 0), (42.5, 0, 1)]
    if len(sys.argv) > 1:
        pts, sizes = pts[:1], sizes[:1]
    print("# gamma |m| odd  E-E0 [Ha], small basis, large basis")
    with ProcessPoolExecutor(4) as ex:
        res = dict(ex.map(job, [(*q, s) for s in sizes for q in pts]))
    for q in pts:
        print(*q, *[res[(*q, s)] for s in sizes])
