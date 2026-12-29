#!/usr/bin/env python3
"""Independent high-precision solution of the grey Milne problem (mpmath, 25 digits).

Isotropic conservative scattering / grey LTE: T^4 = (3/4) T_eff^4 (tau + q(tau)).
Built from the characteristic function of the kernel E1/2 alone:
  Lambda(mu) = 1 - mu/2 ln((1+mu)/(1-mu)),  Z = Lambda^2 + (pi mu/2)^2
  q(inf) = 6/pi^2 + 1/pi int_0^{pi/2} [3/t^2 - 1/(1 - t cot t)] dt
  H(mu)  = (1+mu)^{-1/2} exp[ 1/pi int_0^{pi/2} t atan(mu tan t)/(1 - t cot t) dt ]
  q(tau) = q(inf) - 1/(2 sqrt3) int_0^1 exp(-tau/mu)/(H Z) dmu
Self checks printed: q(0) = 1/sqrt3, H integral int H = 2, and the residual of
J(tau) = 1/2 int E1(|t-tau|) J(t) dt with J = tau + q(tau).
"""
from mpmath import mp, mpf, quad, sqrt, pi, cot, tan, atan, exp, log, e1, linspace
mp.dps = 25
def g(t):  # 3/t^2 - 1/(1 - t cot t), series below 1e-3 (cancellation)
    if t < mpf('1e-3'):
        a = t**2/15 + 2*t**4/315 + t**6/1575
        return 3*(mpf(1)/15 + 2*t**2/315 + t**4/1575)/(1 + a)
    return 3/t**2 - 1/(1 - t*cot(t))
qinf = 6/pi**2 + quad(g, [0, mpf('1e-3'), 0.5, 1, pi/2])/pi
def H(mu):
    f = lambda t: t*atan(mu*tan(t))/(1 - t*cot(t))
    return exp(quad(f, [mpf('1e-9'), 0.8, 1.4, 1.55, pi/2], maxdegree=5)/pi)/sqrt(1+mu)
# tabulate 1/(H Z) on a Gauss rule graded to both ends (mu = s^2(3-2s))
import mpmath as m
nodes = []
for a, b in zip([0, .05, .2, .5, .8, .95], [.05, .2, .5, .8, .95, 1]):
    for x, w in m.calculus.quadrature.GaussLegendre(mp).get_nodes(a, b, 4, mp.prec):
        mu = x*x*(3-2*x); dmu = 6*x*(1-x)*w
        L = 1 - mu/2*log((1+mu)/(1-mu)); Z = L*L + (pi*mu/2)**2
        nodes.append((mu, dmu, H(mu), Z))
def q(tau):
    return qinf - sum(w/(h*z)*(exp(-tau/mu) if tau else 1) for mu, w, h, z in nodes)/(2*sqrt(3))
if __name__ == '__main__':
    print('q(inf)', m.nstr(qinf, 16))
    print('q(0)-1/sqrt3', m.nstr(q(mpf(0)) - 1/sqrt(3), 5))
    print('int H - 2', m.nstr(sum(w*h for mu, w, h, z in nodes) - 2, 5))
    J = lambda t: t + q(t)
    t0 = mpf('0.7')
    r = quad(lambda t: e1(abs(t-t0))*J(t), [0, 0.2, 0.6, 0.69, t0, 0.71, 0.8, 1.5, 4, 12, 40])/2 - J(t0)
    print('kernel residual at 0.7', m.nstr(r, 5))
    for t in ['0.0', '0.001', '0.01', '0.03', '0.1', '0.3', '0.7', '1.0', '2.0', '3.0', '5.0', '10.0']:
        print(f'({t}, {m.nstr(q(mpf(t)), 14)}),')
    for mu in ['0.1', '0.3', '0.5', '0.8', '1.0']:
        print(f'H({mu}) {m.nstr(H(mpf(mu)), 14)}')
