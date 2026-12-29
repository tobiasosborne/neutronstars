import sys,json
sys.path.insert(0,__file__.rsplit('/',1)[0])
from phys import *
from points import lorentz
mp.dps=40
import cmath,math,random
rg=2*mpf('1.360')*GMs/c**2; R=mpf('12.24e5'); al_s=sqrt(1-rg/R); P=mpf('7.05520288')
E=1/sqrt(1-mpf('0.001')**2); rp=mpf('1e7'); L=rp*sqrt(E**2/(1-rg/rp)-1)
def t_of_tau_r(r):
    # coordinate time from periastron to r, outbound
    rd=lambda r: sqrt(E**2-(1-rg/r)*(1+L**2/r**2))
    return quad(lambda s: 2*s*E/(1-rg/(rp+s*s))/rd(rp+s*s) if s>0 else mpf(0),[mpf(10)**-9,sqrt(r-rp)/2,sqrt(r-rp)])/c if r>rp else mpf(0)
def delay(r): return (r-R+rg*mp.log((r-rg)/(R-rg)))/c
W=[0]*8; rows=[]
for l in open(sys.argv[1]):
    if 'DISC ' not in l: continue
    o=json.loads(l.split('DISC ',1)[1]); st=o['steps']; r=mpf(o['r']); f=1-rg/r; al=sqrt(f)
    beta=[mpf(x) for x in o['beta']]; rh=unit([mpf(x) for x in o['r_hat']]); s=sc(rh,-1); nrm=unit([mpf(x) for x in o['normal']])
    _,v=lorentz(mpf(1),sc(s,-1),beta); a=sc(unit(v),-1); up=unit(add(nrm,sc(a,-dot(nrm,a)))); right=cross(a,up)
    dx=mpf(o['x'])+0.5-960; dy=540-(mpf(o['y'])+0.5); fp=mpf(o['f_px'])
    n=unit(add(sc(right,dx),sc(up,dy),sc(a,fp)))          # sight direction, camera frame
    nus,pv=lorentz(mpf(1),sc(n,-1),sc(beta,-1)); D=1/nus; m=sc(pv,-1/nus)
    th=acos(dot(m,s)); b=r*sin(th)/al; bm=R/al_s; sa=b/bm; ca=sqrt(1-sa**2)
    psi=sweep_monotone(1/r,1/R,b,rg)
    e=unit(add(m,sc(s,-dot(m,s))))   # transverse direction in the ray plane
    N=add(sc(rh,cos(psi)),sc(e,sin(psi)))
    # photon at emission moves outward and towards decreasing azimuth (towards the line to the camera)
    That=add(sc(rh,-sin(psi)),sc(e,cos(psi))); K=add(sc(N,ca),sc(That,-sa))
    ax=[[mpf(x) for x in q] for q in o['axes']]; to=lambda v:[dot(v,q) for q in ax]
    g=D*al_s/al
    err=[float(norm(add(to(N),[-mpf(x) for x in st['surface point, star axes']]))), float(norm(add(to(K),[-mpf(x) for x in st['photon direction at the surface, star axes']]))), float(mpf(st['frequency ratio g = nu_cam/nu_em'])/g-1)]
    # rotation phase
    sg=1 if o['tau']>=0 else -1
    dt=sg*t_of_tau_r(r)-delay(r)+delay(rp); ph=(dt/P+mpf(o.get('phase',60))/360)
    if o['name']=='black': ph=dt/P+mpf(60)/360
    ph=(ph-mp.floor(ph))*2*pi; err.append(float(mpf(st['rotation phase'])-ph))
    # Stokes: build an explicit wave
    I,Q,U,V=[mpf(x) for x in st['emitted Stokes radiance (I, Q, U, V)'][o['b']]]
    # orthonormal pair along k at emission: S = N x K/|N x K|, Pv = S x K; E = Es S + Ep Pv, exp(-i w t); U = 2 Re<Es Ep*>, V = -2 Im<Es Ep*>
    S=unit(cross(N,K))
    # at the camera (static frame) photon direction k=-m; plane normal S unchanged
    k=sc(m,-1); Pc=cross(S,k)
    B0=lambda Ev: cross(k,Ev)
    b2=dot(beta,beta); gam=1/sqrt(1-b2)
    def boostE(Ev):
        Bv=B0(Ev); be=dot(beta,Ev); return add(sc(add(Ev,cross(beta,Bv)),gam),sc(beta,-gam**2/(gam+1)*be))
    Es,Ep=boostE(S),boostE(Pc)
    nup=unit(add(up,sc(n,-dot(up,n)))); left=cross(nup,n)      # counter-clockwise from up, seen looking along n
    # real 2x2 map (Es,Ep)->(up,left), normalised
    M=[[dot(Es,nup),dot(Ep,nup)],[dot(Es,left),dot(Ep,left)]]; nn=sqrt(M[0][0]**2+M[1][0]**2); M=[[x/nn for x in q] for q in M]
    det=M[0][0]*M[1][1]-M[0][1]*M[1][0]
    Css,Cpp,Csp=(I+Q)/2,(I-Q)/2,mp.mpc(U/2,-V/2)
    C=[[Css,Csp],[mp.conj(Csp),Cpp]]
    Cn=[[sum(M[i][x]*C[x][y]*M[j][y] for x in range(2) for y in range(2)) for j in range(2)] for i in range(2)]
    g3=g**3; out=[g3*mp.re(Cn[0][0]+Cn[1][1]),g3*mp.re(Cn[0][0]-Cn[1][1]),g3*2*mp.re(Cn[0][1]),g3*-2*mp.im(Cn[0][1])]
    tr=[mpf(x) for x in st['Stokes radiance at the camera (I, Q, U, V)'][o['b']]]
    fr=o['frame']
    print(o['name'],o['tau'],(o['x'],o['y']),'n,k,g,phase err',['%.1e'%x for x in err],'det %+.6f'%float(det))
    print('    independent  ',[mp.nstr(x,8) for x in out]); print('    trace        ',[mp.nstr(x,8) for x in tr],'rel',['%.1e'%float((x-y)/out[0]) for x,y in zip(tr,out)]); print('    frame        ',[mp.nstr(mpf(x),8) for x in fr],'rel',['%.1e'%float((x-y)/out[0]) for x,y in zip(fr,out)])
    if o['name']=='black': print('    B_nu direct  ',mp.nstr(g3*planck(mpf(o['nu'])/g,mpf('5.3e5')),10),' frame/that-1 %.1e'%float(mpf(fr[0])/(g3*planck(mpf(o['nu'])/g,mpf('5.3e5')))-1))
