#!/usr/bin/env python3
"""Independent check of a catalogue directory against the archive CSVs.

Decodes stars.bin with its own HEALPix centre formula and numpy, sharing no
code with the Rust reader.  usage: check_catalogue.py <catalogue> <data dir>
For a catalogue built with --sun: PRD R3 identity (direction and G, BP, RP).
"""
import sys, csv, glob, numpy as np
cat, data = sys.argv[1], sys.argv[2]
meta = dict(l.rstrip("\n").split(" = ", 1) for l in open(f"{cat}/meta.txt"))
R = np.fromfile(f"{cat}/stars.bin", dtype=[("x","<u4"),("y","<u4"),("f","<f4"),("sed","<u2"),("dr","<u2")])
off = np.fromfile(f"{cat}/cells.bin", dtype="<u8").astype(np.int64)
L = 7; ns = 1 << L; ext = float(meta["extent"])
cell = np.repeat(np.arange(12*ns*ns), np.diff(off))
def compact(v):
    r = np.zeros_like(v)
    for b in range(L): r |= ((v >> (2*b)) & 1) << b
    return r
def centre(p):
    face = p >> (2*L); q = p & (ns*ns-1); ix, iy = compact(q), compact(q >> 1)
    jrll = np.array([2,2,2,2,3,3,3,3,4,4,4,4])[face]; jpll = np.array([1,3,5,7,0,2,4,6,1,3,5,7])[face]
    jr = jrll*ns - ix - iy - 1
    nr = np.where(jr < ns, jr, np.where(jr > 3*ns, 4*ns-jr, ns)); 
    z = np.where(jr < ns, 1-nr**2/(3*ns**2), np.where(jr > 3*ns, nr**2/(3*ns**2)-1, (2*ns-jr)*2/(3*ns)))
    kshift = np.where((jr < ns) | (jr > 3*ns), 0, (jr-ns) & 1)
    jp = (jpll*nr + ix - iy + 1 + kshift)//2; jp = np.where(jp > 4*ns, jp-4*ns, np.where(jp < 1, jp+4*ns, jp))
    return z, (jp - (kshift+1)*0.5)*np.pi/2/nr
z, ph = centre(cell); s = np.sqrt((1-z)*(1+z))
c = np.stack([s*np.cos(ph), s*np.sin(ph), z], 1)
e1 = np.stack([-np.sin(ph), np.cos(ph), 0*ph], 1); e2 = np.cross(c, e1)
k = ext/2**31
u = c + (R["x"]*k-ext)[:,None]*e1 + (R["y"]*k-ext)[:,None]*e2; u /= np.linalg.norm(u, axis=1)[:,None]
route = R["dr"] & 7
# passbands on the nu grid -> band means of each shape
NN = 232; shapes = np.fromfile(f"{cat}/sed.bin", dtype="<f4").reshape(-1, NN)
C = 299792458e9; lnu = np.linspace(np.log(C/2000), np.log(C/200), NN)
P = np.loadtxt(f"{data}/calib/gaia_edr3_passband.dat"); P[P == 99.99] = 0
zpt = [l.split() for l in open(f"{data}/calib/gaia_edr3_zeropt.dat")]; zv, za = [[float(z[i]) for i in (0,2,4)] for z in zpt]
W = []
for b in range(3):
    q = P[:,1+2*b]/P[:,0]; t = (np.log(C/P[:,0])-lnu[0])/(lnu[1]-lnu[0]); i = t.astype(int); f = t-i
    w = np.zeros(NN); np.add.at(w, i, q*(1-f)); np.add.at(w, i+1, q*f); W.append(w/q.sum())
def mags(f, sed): # <F_nu> cgs -> VEGAMAG via AB zero points
    return [-2.5*np.log10(f*(shapes[sed]@W[b])*1e-3)-56.10-za[b]+zv[b] for b in range(3)]
rows = []
for fn in sorted(glob.glob(f"{data}/tier0/gaia_bright_*.csv")):
    for r in csv.DictReader(open(fn)):
        if r["phot_bp_mean_mag"] and r["phot_rp_mean_mag"] and r["parallax"] and float(r["phot_g_mean_mag"]) >= 4:
            rows.append([float(r[n]) for n in ("ra","dec","phot_g_mean_mag","phot_bp_mean_mag","phot_rp_mean_mag")])
T = np.array(rows); a, d = np.radians(T[:,0]), np.radians(T[:,1])
v = np.stack([np.cos(d)*np.cos(a), np.cos(d)*np.sin(a), np.sin(d)], 1)
try: from scipy.spatial import cKDTree
except ImportError: sys.exit("needs scipy")
m = route == 1; t = cKDTree(u[m]); dist, j = t.query(v)
sep = np.linalg.norm(np.cross(v, u[m][j]), axis=1)*180/np.pi*3.6e9
print(f"{meta['name']}: {len(R)} stars, vantage {meta['vantage']}")
print(f"R3 identity, {len(T)} Gaia rows: direction error max {sep.max():.3f} uas, median {np.median(sep):.3f}; tolerance 1 uas")
mm = mags(R["f"][m][j], R["sed"][m][j])
for b, n in enumerate(("G","BP","RP")):
    r = (mm[b]-T[:,2+b])*1e3; q = np.percentile(r, [0.1,1,16,50,84,99,99.9])
    print(f"  {n:2} synthetic - catalogue, mmag: percentiles 0.1/1/16/50/84/99/99.9 =", " ".join(f"{x:+.2f}" for x in q), f" |r|>10 mmag: {np.mean(abs(r)>10)*100:.2f}%")
