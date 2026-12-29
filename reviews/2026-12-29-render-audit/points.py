import sys,json
sys.path.insert(0,__file__.rsplit('/',1)[0])
from phys import *
from multiprocessing import Pool
mp.dps=20
rg=2*mpf('1.360')*GMs/c**2
def lorentz(p0,pv,beta):
    # components of a 4-vector in the frame moving with velocity beta, by the explicit matrix
    b2=dot(beta,beta); g=1/sqrt(1-b2)
    bp=dot(beta,pv)
    p0n=g*(p0-bp)
    k=(g-1)/b2*bp-g*p0
    return p0n,[pv[i]+k*beta[i] for i in range(3)]
def phi_of_b(b,r,passed):
    u=1/r
    return sweep_turn(mpf(0),b,rg)+sweep_turn(u,b,rg) if passed else sweep_monotone(mpf(0),u,b,rg)
def one(line):
    o=json.loads(line); r=mpf(o['r']); f=1-rg/r; al=sqrt(f)
    beta=[mpf(x) for x in o['beta']]; s=unit([-mpf(x) for x in o['r_hat']]); d=unit([mpf(x) for x in o['dir']]); nrm=unit([mpf(x) for x in o['normal']])
    cP=dot(d,s); Phi=acos(cP); p=unit(add(d,sc(s,-cP)))
    # camera axes
    _,v=lorentz(mpf(1),sc(s,-1),beta); a=sc(unit(v),-1); up=unit(add(nrm,sc(a,-dot(nrm,a)))); right=cross(a,up)
    b_lim=mpf('12.24e5')/sqrt(1-rg/mpf('12.24e5')); th_l=asin(b_lim/r*al)
    out=[]
    for sg in (1,-1):
        tgt=sg*Phi
        lo,hi=th_l,pi-mpf(10)**-12
        if sky_angle(lo,r,rg)>tgt: continue
        mp.dps=15
        F=lambda t: sky_angle(t,r,rg)-tgt
        # bisection then secant
        for _ in range(12):
            m_=(lo+hi)/2
            if F(m_)<0: lo=m_
            else: hi=m_
        mp.dps=20
        th=findroot(F,(lo,hi),solver='anderson',tol=1e-30)
        m=add(sc(s,cos(th)),sc(p,sg*sin(th)))
        nu1,pv=lorentz(mpf(1),sc(m,-1),beta); D=nu1; n=sc(pv,-1/nu1)
        z,xr,yu=dot(n,a),dot(n,right),dot(n,up); fpx=mpf(o['f_px'])
        if o['proj']=='Pinhole':
            if z<=0: continue
            X,Y=640+fpx*xr/z,360-fpx*yu/z
        else:
            q=sqrt(xr**2+yu**2); t=atan2(q,z); X,Y=640+fpx*t*xr/q,360-fpx*t*yu/q
        b=r*sin(th)/al; passed=th<pi/2
        dph=abs(diff(lambda b_: phi_of_b(b_,r,passed),b,h=b*mpf(10)**-6))
        ratio=b/(r**2*abs(sin(Phi))*dph*abs(cos(th)))      # dA_inf/dA_cam, forward bundle
        nu=mpf(o['nu'])
        Fl=D/al*ratio*mpf(o['amp'])*planck(nu*al/D,mpf(o['t']))
        out.append((sg,X,Y,Fl,D,ratio))
    res=[]
    for sp in o['spots']:
        best=min(out,key=lambda q:abs(q[1]-sp['x'])+abs(q[2]-sp['y'])) if out else None
        if best is None or abs(best[1]-sp['x'])+abs(best[2]-sp['y'])>3: res.append(f"UNMATCHED {o['proj']} tau {o['tau']} {sp} vs {[(q[0],float(q[1]),float(q[2]),float(q[3])) for q in out]}"); continue
        res.append((o['proj'],o['tau'],best[0],float(best[4]),float(best[5]/f),float(sp['flux']/best[3]-1),float(sp['x']-best[1]),float(sp['y']-best[2]),float(best[3])))
    return res
if __name__=='__main__':
    L=[l.split('PROBE ',1)[1] for l in open(sys.argv[1]) if 'PROBE ' in l]
    with Pool(3) as P: R=[x for r in P.map(one,L,chunksize=1) for x in r]
    print('proj tau image D_b mag  flux(code/indep)-1  dx dy')
    for r in R: print(r if isinstance(r,str) else f"{r[0]:12s} {r[1]:9.1e} {r[2]:+d} D={r[3]:.4f} mag={r[4]:.4f} flux {r[5]:+.2e} dx {r[6]:+.1e} dy {r[7]:+.1e}")
    ok=[r for r in R if not isinstance(r,str)]
    print(len(ok),'images; worst flux',max(abs(r[5]) for r in ok),'worst place',max(max(abs(r[6]),abs(r[7])) for r in ok))
