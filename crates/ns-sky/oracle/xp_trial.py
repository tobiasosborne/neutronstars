#!/usr/bin/env python3
"""Does our own calibration of Gaia XP coefficients beat the three-magnitude templates?

Calibrators: stars with an HST spectrum (CALSPEC, NGSL) and XP coefficients. Each star
is left out in turn and predicted (a) from the HST template of its colours, (b) from the
template times exp(linear map of its XP coefficients minus those normal for its colours),
the map trained on the other calibrators by ridge regression.  Both are bent to the
star's G, BP, RP and compared with HST.  usage: OMP_NUM_THREADS=2 xp_trial.py <data dir>"""
import csv, glob, gzip, io, os, sys, numpy as np
B = sys.argv[1].rstrip("/") + "/"; csv.field_size_limit(1 << 28)
XP = np.dtype([("id","<u8"),("nb","<u2"),("nr","<u2"),("pad","<u4"),("bp","<f4",55),("rp","<f4",55)])
RAW = np.dtype([("id","<u8"),("ra","<f8"),("dec","<f8"),("plx","<f4"),("eplx","<f4"),("pmra","<f4"),("pmde","<f4"),("g","<f4"),("bp","<f4"),("rp","<f4"),("ebp","<f4"),("erp","<f4"),("rv","<f4"),("ruwe","<u2"),("nu","<u2"),("ex","<u2"),("fl","<u2")])
C = 299792458e9; NN = 232; lnu = np.linspace(np.log(C/2000), np.log(C/200), NN); lam = C/np.exp(lnu); h = lnu[1]-lnu[0]
P = np.loadtxt(B+"calib/gaia_edr3_passband.dat"); P[P == 99.99] = 0; t = (np.log(C/P[:,0])-lnu[0])/h; I0 = t.astype(int); F0 = t-I0
def weights(b):
    q = P[:,1+2*b]/P[:,0]; w = np.zeros(NN); np.add.at(w, I0, q*(1-F0)); np.add.at(w, I0+1, q*F0); return w/q.sum()
W = [weights(b) for b in range(3)]
Z = {l.split()[-1]: np.array([float(l.split()[i]) for i in (0,2,4)]) for l in open(B+"calib/gaia_edr3_zeropt.dat")}; dz = Z["AB"]-Z["VEGAMAG"]
colours = lambda bp, rp: (-2.5*np.log10(bp/rp)-dz[1]+dz[2], -2.5*np.log10(bp)-dz[1]+dz[0]) # <F>/<F>_G -> BP-RP, BP-G
def fits(p):
    b = open(p, "rb").read()
    def head(o):
        d = {}
        while True:
            for i in range(o, o+2880, 80):
                c = b[i:i+80].decode("latin1")
                if c.rstrip() == "END": return d, o+2880
                if c[8:10] == "= " and c[10:].strip(): v = c[10:].strip(); d[c[:8].strip()] = v[1:].split("'")[0].strip() if v[0] == "'" else v.split("/")[0].strip()
            o += 2880
    d, o = head(head(0)[1]); T = {"E": ">f4", "D": ">f8", "I": ">i2"}
    return np.frombuffer(b, np.dtype([(d[f"TTYPE{i}"], T[d[f"TFORM{i}"].lstrip("1")]) for i in range(1, int(d["TFIELDS"])+1)]), int(d["NAXIS2"]), o)
def spectrum(p): # F_nu / <F_nu>_G on the grid, mask of measured nodes; None without the passbands
    q = fits(p); w, f = q["WAVELENGTH"].astype(float)/10, q["FLUX"].astype(float)
    if w[0] > 335 or w[-1] < 1000: return None
    cum = np.r_[0, np.cumsum(.5*(f[1:]+f[:-1])*np.diff(w))]; lo, hi = lam*np.exp(-h/2), lam*np.exp(h/2)
    y = (np.interp(hi, w, cum)-np.interp(lo, w, cum))/(C/lo-C/hi); seen = (y > 0) & (lo >= w[0]) & (hi <= w[-1]); i = np.nonzero(seen)[0]
    y = np.where(seen, y, np.interp(np.arange(NN), i, y[i])); return y/(y@W[0]), seen
x_ = np.log(np.clip(lam, 330, 1050)/620); BB = np.stack([x_, x_*x_], 1)
def solve(base, bp, rp):
    c = np.zeros(2); t = np.log([bp, rp])
    for _ in range(60):
        f = base*np.exp(BB@c); g = f@W[0]; m = [f@W[1], f@W[2]]; r = np.log(np.array(m)/g)-t
        J = np.array([[(f*BB[:,j])@W[b+1]/m[b]-(f*BB[:,j])@W[0]/g for j in (0,1)] for b in (0,1)]); s = -np.linalg.solve(J, r); c += s/max(1, np.hypot(*s))
        if abs(r).max() < 1e-11: break
    return f/(f@W[0])
names = [p for d in ("ngsl", "calspec") for p in sorted(glob.glob(B+f"calib/{d}/*.fits")) if "sun_ref" not in p]
lib = {os.path.basename(p): s for p in names if (s := spectrum(p))}; key = list(lib); LF = np.log(np.array([lib[k][0] for k in key])); LS = np.array([lib[k][1] for k in key])
lc, ld = colours(np.exp(LF)@W[1], np.exp(LF)@W[2])
def base(c0, d0, own):
    u = np.hypot((lc-c0)/.06, (ld-d0)/.02); u[own] = 1e9; hh = np.sort(u)[30]; w = np.where(u < hh, (1-np.minimum(u/hh, 1)**3)**3, 0)
    X = np.stack([np.ones(len(lc)), (lc-c0)/.06/hh, (ld-d0)/.02/hh], 1); w = (w+1e-7*(u < 1e8)*np.exp(-np.minimum(u, 500)))[:,None]*LS
    A = np.einsum("ik,ia,ib->kab", w, X, X); b = np.einsum("ik,ia,ik->ka", w, X, LF); A += 1e-3*np.diag([0, 1, 1])*A[:,:1,:1]; return np.exp(np.linalg.solve(A, b[...,None])[:,0,0])
cal = {}
for r in csv.DictReader(open(B+"xp/calib.csv")):
    if r["quality"] == "good" and os.path.basename(r["file"]) in lib: cal.setdefault(int(r["source_id"]), os.path.basename(r["file"]))
cal[4339417394313320192] = "vb8_stiswfcnic_004.fits"; cal[2794735086363871360] = "2m003618_stiswfcnic_006.fits"
want = np.array(sorted(cal), dtype="<u8"); coef = {}; arr = lambda s: [float(v) for v in s.strip('"()[]').split(",")]
for f in glob.glob(B+"xp/xp_*.csv.gz"):
    for r in csv.DictReader(io.StringIO(gzip.open(f).read().decode())): coef[int(r["source_id"])] = np.array(arr(r["bp_coefficients"])+arr(r["rp_coefficients"]))
px, pc, pd = [], [], []
for f in sorted(glob.glob(B+"xp/*.xp")):
    x = np.fromfile(f, XP); 
    for r in x[np.isin(x["id"], want)]: coef[int(r["id"])] = np.r_[r["bp"], r["rp"]].astype(float)
    p = f.replace("/xp/", "/raw/").replace("XpContinuousMeanSpectrum", "GaiaSource")[:-3]+".raw"
    if not os.path.exists(p): continue
    r = np.fromfile(p, RAW); o = np.argsort(r["id"]); r = r[o[np.searchsorted(r["id"], x["id"], sorter=o)]]; assert (r["id"] == x["id"]).all()
    m = (r["bp"] > 0) & (r["rp"] > 0) & (r["g"] > 10**(.4*(Z["VEGAMAG"][0]-14))); r, x = r[m], x[m]; v = Z["VEGAMAG"]
    px.append(np.concatenate([x["bp"], x["rp"]], 1)/r["g"][:,None]); pc.append(-2.5*np.log10(r["bp"]/r["rp"])+v[1]-v[2]); pd.append(-2.5*np.log10(r["bp"]/r["g"])+v[1]-v[0])
px, pc, pd = np.concatenate(px).astype(float), np.concatenate(pc).astype(float), np.concatenate(pd).astype(float)
flux = {int(r["source_id"]): [float(r[f"phot_{b}_mean_flux"]) for b in ("g", "bp", "rp")] for r in csv.DictReader(open(B+"xp/calib_flux.csv")) if r["phot_bp_mean_flux"]}
I = [i for i in cal if i in coef and i in flux and cal[i] in lib]; n = len(I); own = [key.index(cal[i]) for i in I]; Y = np.exp(LF[own]); S = LS[own]
g = np.array([flux[i] for i in I]); X = np.array([coef[i] for i in I])/g[:,:1]; v = Z["VEGAMAG"]
cc, cd = -2.5*np.log10(g[:,1]/g[:,2])+v[1]-v[2], -2.5*np.log10(g[:,1]/g[:,0])+v[1]-v[0]
def normal(c0, d0, m=150): # XP coefficients usual for these colours
    u = np.hypot((pc-c0)/.03, (pd-d0)/.01); j = np.argpartition(u, m)[:m]; hh = u[j].max(); w = (1-(u[j]/hh)**3)**3; A_ = np.stack([np.ones(m), pc[j]-c0, pd[j]-d0], 1)
    A = (A_*w[:,None]).T@A_; A[1,1] += 1e-3*A[0,0]*(.03*hh)**2; A[2,2] += 1e-3*A[0,0]*(.01*hh)**2; return np.linalg.solve(A, (A_*w[:,None]).T@px[j])[0]
zc = X-np.array([normal(a, b) for a, b in zip(cc, cd)]); k = np.random.default_rng(0).permutation(len(pc))[:3000]; zp = np.array([px[i]-normal(pc[i], pd[i]) for i in k])
s = 1.48*np.median(abs(zp-np.median(zp, 0)), 0); ev, V = np.linalg.eigh(np.cov(np.clip(zp/s, -6, 6).T)); ev, V = ev[::-1], V[:,::-1]
hb, hr = Y@W[1], Y@W[2]; S0 = np.array([solve(base(*colours(hb[i], hr[i]), own[i]), hb[i], hr[i]) for i in range(n)]); r = np.log(Y/S0)
bands = ((330, 400), (400, 500), (500, 700), (700, 1000)); print(f"{n} calibrators, {len(pc)} stars define the normal coefficients; rms ln(model/HST), %, {bands} nm")
def show(tag, Q):
    R = 100*np.array([[np.sqrt(np.mean(np.log(solve(Q[i], hb[i], hr[i])/Y[i])[(lam > a) & (lam < b) & S[i]]**2)) for a, b in bands] for i in range(n)])
    print(f"{tag:42} median", " ".join(f"{x:5.2f}" for x in np.median(R, 0)), "  84th percentile", " ".join(f"{x:5.2f}" for x in np.percentile(R, 84, axis=0)), flush=True)
show("template of the star's colours", S0)
for m in (110, 40):
    F = np.clip(zc/s, -30, 30)@V[:,:m]/np.sqrt(ev[:m]); K = F@F.T
    for al in (.1, 1, 10, 100):
        H = K@np.linalg.inv(K+al*np.trace(K)/n*np.eye(n)); q = (H@r-np.diag(H)[:,None]*r)/(1-np.diag(H))[:,None]; show(f"+ XP, {m} components, ridge {al}", S0*np.exp(np.clip(q, -1, 1)))
