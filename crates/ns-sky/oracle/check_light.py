#!/usr/bin/env python3
"""Integrated starlight of a catalogue against published integrated starlight.

usage: check_light.py <catalogue> <data dir>.  Reads the files with numpy, sharing
no code with the Rust reader.  Meaningful for a catalogue built with --sun:
 * Bianchi (2024), refs/bianchi_2024_lisrf.tex, Table tab:J_l: J_lambda at the
   Sun, "Total           &  1.14$\\pm$0.02  & 1.20$\\pm$0.02    & 1.12$\\pm$0.02   \\\\"
 * Masana et al. (2021), refs/masana_2021_night_sky.tex, Table tab:radiance: L_G of nine
   Galactic HEALPix pixels; those include diffuse galactic and extragalactic light.
The ICRS -> Galactic rotation is measured from 3413 Gaia rows (ra, dec, l, b)."""
import sys, csv, numpy as np
cat, data = sys.argv[1], sys.argv[2]
meta = dict(l.rstrip("\n").split(" = ", 1) for l in open(f"{cat}/meta.txt"))
C = 299792458e9; NN = 232; lnu = np.linspace(np.log(C/2000), np.log(C/200), NN)
P = np.loadtxt(f"{data}/calib/gaia_edr3_passband.dat"); P[P == 99.99] = 0
t = (np.log(C/P[:,0])-lnu[0])/(lnu[1]-lnu[0]); I0 = t.astype(int); F0 = t-I0
def weights(q):
    w = np.zeros(NN); np.add.at(w, I0, q*(1-F0)); np.add.at(w, I0+1, q*F0); return w
Wm = [weights(P[:,1+2*b]/P[:,0])/np.sum(P[:,1+2*b]/P[:,0]) for b in range(3)]
piv = [np.sqrt(np.sum(P[:,1+2*b]*P[:,0])/np.sum(P[:,1+2*b]/P[:,0])) for b in range(3)] # nm
# energy inside the G band: int F_lambda S dlambda = int F_nu S c/lambda^2 dlambda
We = weights(P[:,1]*C/P[:,0]**2)
shapes = np.fromfile(f"{cat}/sed.bin", dtype="<f4").reshape(-1, NN)
bm = np.stack([shapes@w for w in Wm], 1); be = shapes@We
R = np.memmap(f"{cat}/stars.bin", dtype=[("x","<u4"),("y","<u4"),("f","<f4"),("sed","<u2"),("dr","<u2")], mode="r")
hist = np.zeros(8*len(shapes))
for i in range(0, len(R), 1 << 24):
    q = np.array(R[i:i+(1 << 24)]); hist += np.bincount((q["dr"] & 7).astype(np.int64)*len(shapes)+q["sed"], weights=q["f"].astype(float), minlength=len(hist))
hist = hist.reshape(8, -1)
part = {n: hist[r]@bm for r, n in enumerate(["XpOwn","Bands","HipBV","GOnly","Sun"])}
dif = None
if "diffuse_level" in meta:
    lev = int(meta["diffuse_level"]); npix = 12*4**lev; basis = np.fromfile(f"{cat}/basis.bin", dtype="<f4").reshape(-1, NN); K = len(basis)
    dif = np.memmap(f"{cat}/diffuse.bin", dtype="<f4", mode="r").reshape(npix, K); om = 4*np.pi/npix
    s = np.zeros(K)
    for i in range(0, npix, 1 << 18): s += np.asarray(dif[i:i+(1 << 18)], dtype=float).sum(0)
    part["diffuse"] = s*om@np.stack([basis@w for w in Wm], 1)
# <F_nu> (erg/s/cm2/Hz) -> F_lambda W m^-3: 1e-3 * c/piv^2 [m/s/m^2]
conv = np.array([1e-3*299792458/(p*1e-9)**2 for p in piv])/(4*np.pi)
print(f"{meta['name']}: {len(R)} points, vantage {meta['vantage']}; pivot wavelengths {np.round(piv,2)} nm")
print("mean intensity J_lambda, W m^-3 sr^-1        G       BP      RP")
tot = np.zeros(3)
for n, v in part.items():
    if n != "Sun": print(f"  {n:38}", " ".join(f"{x:7.4f}" for x in v*conv)); tot += v*conv
print(f"  {'total':38}", " ".join(f"{x:7.4f}" for x in tot))
if "Sun," in meta["vantage"] and dif is not None:
    print("  Bianchi 2024, +-0.02                     1.14    1.20    1.12"); print("  ratio ours/theirs                      ", " ".join(f"{a/b:7.4f}" for a, b in zip(tot, (1.14, 1.20, 1.12))))
    sys.path.insert(0, __file__.rsplit("/", 1)[0]); import hpx
    g = np.radians(np.array([[float(r[k]) for k in ("ra","dec","l","b")] for r in csv.DictReader(open(f"{data}/calib/gaia_lb.csv"))]))
    u = lambda a, d: np.stack([np.cos(d)*np.cos(a), np.cos(d)*np.sin(a), np.sin(d)], -1)
    A, s_, B = np.linalg.svd(u(g[:,2], g[:,3]).T@u(g[:,0], g[:,1])); rot = A@np.diag([1, 1, np.linalg.det(A@B)])@B
    LG = [5.27586e-7, 5.78342e-7, 4.89853e-7, 7.20925e-7, 6.45215e-7, 1.13703e-6, 5.58962e-7, 7.37083e-7, 4.98284e-7]
    lb = [(45,.149),(45.176,.298),(44.824,.298),(45,.448),(45.352,.448),(45.527,.597),(45.176,.597),(45.352,.746),(44.648,.448)]
    # our light, binned into Galactic level-8 pixels
    c = u(np.radians(45.), np.radians(.4))@rot; off = np.fromfile(f"{cat}/cells.bin", dtype="<u8").astype(np.int64)
    D = np.array(hpx.pix2vec(lev, np.arange(npix))).T if lev <= 9 else None
    acc = np.zeros(9)
    def add(v, e):
        p = hpx.vec2pix(8, *(v@rot.T).T)
        for i in range(9): acc[i] += e[p == i].sum()
    cells = np.nonzero(np.array(hpx.pix2vec(7, np.arange(12*4**7))).T@c > np.cos(np.radians(2)))[0]
    ext = float(meta["extent"]); k = ext/2**31
    for q in cells:
        r = np.asarray(R[off[q]:off[q+1]]); 
        if not len(r): continue
        z = np.array(hpx.pix2vec(7, np.array([q]))).T[0]; h = np.hypot(z[0], z[1]); e1 = np.array([-z[1]/h, z[0]/h, 0]); e2 = np.cross(z, e1)
        v = z + (r["x"]*k-ext)[:,None]*e1 + (r["y"]*k-ext)[:,None]*e2; v /= np.linalg.norm(v, axis=1)[:,None]
        add(v, r["f"]*be[r["sed"]])
        base = int(q) << 2*(lev-7); idx = np.arange(base, base+4**(lev-7))
        add(np.array(hpx.pix2vec(lev, idx)).T, np.asarray(dif[idx], dtype=float)@(basis@We)*om)
    ours = acc*1e-3/(4*np.pi/(12*4**8))
    print("Galactic pixel   Masana L_G (with DGL, EBL)   ours (stars only)   ratio")
    for i in range(9): print(f"  l {lb[i][0]:7.3f} b {lb[i][1]:.3f}   {LG[i]:.5e}   {ours[i]:.5e}   {ours[i]/LG[i]:.3f}")
    print(f"  sum {sum(LG):.4e} {ours.sum():.4e} ratio {ours.sum()/sum(LG):.3f}")
