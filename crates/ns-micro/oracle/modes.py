"""Oracle for modes.rs: the wave equation as a dense eigenproblem, no mode formulae.
k x (mu^-1 . (k x E)) + (w/c)^2 eps . E = 0 with k along z', B = (sin, 0, cos).
Input tensor elements are arbitrary Hermitian ones; output n^2 and |e_alpha|^2."""
from mpmath import *
import random
mp.dps = 30
random.seed(5)
print("# chi-1 chi0 chi+1 a q m mu | per mode: n2 e2(-1) e2(0) e2(+1), X first (|K|<1)")
for it in range(40):
    sc = 10**random.uniform(-6, -0.7)
    chi = [mpf(-sc*random.uniform(0.01, 1)*random.choice((1, 1, -0.3))), mpf(-sc*random.uniform(0.2, 2)), mpf(sc*random.uniform(-1, 1))]
    if it % 3 == 0: chi = [chi[0]*mpf(10)**-3, chi[1], chi[2]*mpf(10)**-3]
    vs = 10**random.uniform(-7, -3)
    a, q, m = -2*mpf(vs), 7*mpf(vs), -4*mpf(vs)
    mu = mpf(random.uniform(-1, 1)); s = sqrt(1-mu*mu)
    e, g, eta = (chi[2]+chi[0])/2, (chi[2]-chi[0])/2, chi[1]
    epsB = matrix([[1+e+a, 1j*g, 0], [-1j*g, 1+e+a, 0], [0, 0, 1+eta+a+q]])
    # B-frame axes in the k frame: xB = (c,0,-s), yB = y, zB = (s,0,c)
    R = matrix([[mu, 0, s], [0, 1, 0], [-s, 0, mu]])
    eps = R*epsB*R.T
    b = matrix([s, 0, mu])
    mui = (1+a)*eye(3)+m*b*b.T
    kx = matrix([[0, -1, 0], [1, 0, 0], [0, 0, 0]])
    M = kx*mui*kx                    # n^2 M E = -eps E
    # eliminate E_z with (eps E)_z = 0, then 2x2 generalised eigenproblem
    A = matrix(2, 2); Mt = matrix(2, 2)
    for i in range(2):
        for j in range(2):
            A[i, j] = eps[i, j]-eps[i, 2]*eps[2, j]/eps[2, 2]; Mt[i, j] = -M[i, j]
    w, V = eig(Mt**-1*A)
    modes = []
    for j in range(2):
        E = matrix([V[0, j], V[1, j], 0]); E[2] = -(eps[2, 0]*E[0]+eps[2, 1]*E[1])/eps[2, 2]
        EB = R.T*E; nn = sum(abs(x)**2 for x in E)
        al = [abs((EB[0]-1j*EB[1]))**2/2/nn, abs(EB[2])**2/nn, abs((EB[0]+1j*EB[1]))**2/2/nn]
        modes.append((abs(E[0]/E[1]), [re(w[j])]+al))
    modes.sort(key=lambda t: t[0])
    print(*[nstr(x, 20) for x in chi+[a, q, m, mu]+modes[0][1]+modes[1][1]])
