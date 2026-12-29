"""Lattice pinning of the ions in condensed iron, linear response of a one-dimensional
Landau-level electron gas. Order-of-magnitude estimate, not used at run time: it tells which
of the two ion limits (rt.cond-approx-free-ions, rt.cond-approx-fixed-ions) applies.
Usage: python -I pinning.py"""
import numpy as np, itertools
h=1.054571817e-27;c=2.99792458e10;e=4.80320471e-10;me=9.1093837e-28;mu=1.66053907e-24;Z,A=26,55.845
print("B/G    rho    v_F/c  hbar w_ci  K/(M w_ci^2) aligned [001] [110] [111] | alignment needed at 2 eV, 7 eV (rad)")
for B in [4e12,1e13,3e13,1e14]:
    rho=561*A*Z**-0.6*(B/1e12)**1.2; ni=rho/(A*mu); ne=Z*ni; am2=h*c/(e*B)
    kf=2*np.pi**2*am2*ne; x=h*kf/me/c; vf=c*x/np.hypot(1,x)
    chi0=ne/(h*vf*kf); a=(2/ni)**(1/3); M=A*mu; wci=Z*e*B/(M*c)
    out=[]
    R=range(-5,6)
    G=np.array([g for g in itertools.product(R,R,R) if sum(g)%2==0 and any(g)],float)*2*np.pi/a
    for ax in ([0,0,1],[1,1,0],[1,1,1]):
        u=np.array(ax)/np.linalg.norm(ax); g=G[np.abs(G@u)<1e-3*2*np.pi/a]; g2=(g**2).sum(1)
        VG=4*np.pi*Z*e*e/g2*np.exp(-g2*am2/4)
        chi=chi0/(1+4*np.pi*e*e*chi0/g2)
        K=0.5*(g2*(ni*VG)**2*chi).sum()/ni; out.append(K/(M*wci**2))
    Gm=2*np.pi*np.sqrt(2)/a
    print("%.0e %.2e %.3f %.4f keV  %.2f %.2f %.2f | %.1e %.1e"%(B,rho,vf/c,h*wci/1.602e-9,*out,3.04e15/(vf*Gm),1.06e16/(vf*Gm)))
