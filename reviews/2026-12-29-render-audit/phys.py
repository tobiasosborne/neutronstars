# Independent derivations, no lane code. mpmath, 30 digits.
from mpmath import mp, mpf, sqrt, sin, cos, asin, acos, atan2, quad, pi, findroot, diff, exp, expm1, polyroots
mp.dps = 25
c = mpf('29979245800'); h=mpf('6.62607015e-27'); kB=mpf('1.380649e-16'); GMs=mpf('1.3271244e26')

def u_turn(b, rg):
    # smallest positive root of 1/b^2 = u^2(1-rg u): rg u^3 - u^2 + 1/b^2 = 0
    r = [x.real for x in polyroots([rg, -1, 0, 1/b**2], maxsteps=200, extraprec=200) if abs(x.imag) < mpf(10)**-15*abs(x) and x.real > 0]
    return min(r)

def G(u,b,rg): return 1/b**2 - u*u*(1-rg*u)

def sweep_monotone(u0,u1,b,rg):
    return quad(lambda u: 1/sqrt(G(u,b,rg)), [u0,(u0+u1)/2,u1])
def sweep_turn(u0,b,rg):
    # integral from u0 to the turning point, sqrt singularity removed: u = ut - s^2
    ut=u_turn(b,rg)
    # G = rg (u-ut)(u-u2)(u-u1)... factor (ut-u) out: G=(ut-u)*H(u), H=G/(ut-u)
    def H(u):
        # G(u) = 1/b^2 - u^2 + rg u^3 ; divide by (ut-u): polynomial division
        # rg u^3 - u^2 + 1/b^2 = (u-ut)(rg u^2 + (rg ut -1) u + ut(rg ut -1))
        return -(rg*u*u + (rg*ut-1)*u + ut*(rg*ut-1))
    s1=sqrt(ut-u0)
    return quad(lambda s: 2/sqrt(H(ut-s*s)), [0,s1/2,s1])

def sky_angle(theta, r, rg):
    """asymptotic angle from the direction of the star; theta static-frame angle from star direction"""
    f=1-rg/r; b=r*sin(theta)/sqrt(f); u=1/r
    if theta<pi/2: sw = sweep_turn(u,b,rg)+sweep_turn(mpf(0),b,rg)
    else: sw = sweep_monotone(mpf(0),u,b,rg)
    return pi-sw

def dot(a,b): return sum(x*y for x,y in zip(a,b))
def cross(a,b): return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
def add(*v): return [sum(x) for x in zip(*v)]
def sc(a,s): return [x*s for x in a]
def norm(a): return sqrt(dot(a,a))
def unit(a): return sc(a,1/norm(a))

def planck(nu,T): return 2*h*nu**3/c**2/expm1(h*nu/(kB*T))
