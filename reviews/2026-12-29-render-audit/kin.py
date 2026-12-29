import json,sys
sys.path.insert(0,__file__.rsplit('/',1)[0])
from phys import *
m=json.load(open('/home/tobias/neutronstars/output/hero/hero.json'))
GM=mpf('1.360')*GMs; rg=2*GM/c**2; R=mpf('12.24e5'); rp=mpf('100e5'); v=mpf('0.001')
E=1/sqrt(1-v**2); f=1-rg/rp
# four-velocity normalisation at the turning point: E^2 = f (1+L^2/r^2)
L=rp*sqrt(E**2/f-1)
beta=(L/rp)/sqrt(1+(L/rp)**2); gam=sqrt(1+(L/rp)**2)
b_max=R/sqrt(1-rg/R)
def show(n,a,b): print(f'{n:28s} independent {mp.nstr(a,17):>24s}  manifest {b!r:>24}  rel {mp.nstr(mpf(b)/a-1,3)}')
F=m['frame']
show('r_g',rg,m['star']['r_g_cm']); show('energy',E,m['orbit']['energy']); show('L [cm2/s]',L*c,m['orbit']['angular_momentum_cm2_s'])
show('lapse',sqrt(f),F['lapse']); show('beta_p',beta,F['speed_c']); show('gamma_p',gam,F['gamma']); show('gamma=E/lapse',E/sqrt(f),F['gamma'])
show('b_max',b_max,m['star']['b_max_cm']); show('1+z',1/sqrt(1-rg/R),m['star']['one_plus_z'])
B=F['beta_static_frame']; show('|beta vec|',beta,float(norm([mpf(x) for x in B])))
rh=[mpf(x) for x in F['position_icrs']]; n=[mpf(x) for x in F['orbit_normal_icrs']]
print('beta.r_hat',mp.nstr(dot(rh,[mpf(x) for x in B]),3),' beta - beta*(n x r):',[mp.nstr(a-b_*beta,3) for a,b_ in zip([mpf(x) for x in B],cross(n,rh))])
fpx=1920/mp.tan(pi/6); show('f_px',fpx,m['camera']['f_px'])
rend=b_max*fpx/mpf('0.25')
# proper time: substitute r = rp + s^2 to remove the turning point
def rd2(r): return E**2-(1-rg/r)*(1+L**2/r**2)
def g(s):
    r=rp+s*s
    if s==0: s=mpf(10)**-12; r=rp+s*s
    return 2*s/sqrt(rd2(r))
smax=sqrt(rend-rp)
pts=[mpf(0)]+[smax*mpf(10)**(-k) for k in range(5,-1,-1)]
mp.dps=30
tau=quad(g,pts)/c
show('tau_end',tau,m['clock']['tau_end_s'])
tau0=rp/(c*beta*gam); show('tau0 = r/(c b g)',tau0,m['clock']['tau0_s'])
k=mp.asinh(tau/tau0)/30; show('k',k,m['clock']['k_per_s']); show('slow motion',1/(k*tau0),F['slow_motion'])
# deflection of the worldline
dphi=2*quad(lambda s: 2*s*L/(rp+s*s)**2/sqrt(rd2(rp+s*s)) if s>0 else mpf(0),[0,sqrt(rp)/10,sqrt(rp),10*sqrt(rp),1e3*sqrt(rp),1e5*sqrt(rp),1e8*sqrt(rp)])
vin,vout=[[mpf(x) for x in q] for q in m['orbit']['asymptotic_directions']]
print('angle between asymptotic velocities: manifest',mp.nstr(acos(dot(vin,vout)),12),' independent sweep - pi',mp.nstr(dphi-pi,12))
print('equator speed 2piR/P/c',mp.nstr(2*pi*R/mpf('7.05520288')/c,4))
print('star axes check: angle spin-Sun should be 50 deg:', mp.nstr(acos(dot([mpf(x) for x in m['star']['axes_icrs'][2]],unit([mpf('-0.19223148235238560'),mpf('0.76529027827662244'),mpf('0.61431087176436505')])))*180/pi,12))
