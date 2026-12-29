#!/usr/bin/env python3
"""PRD R3 identity on the deep catalogue: random archive sources against a --sun build.

Draws sources with flux above the cut from random reduced archive files, looks each up in
its own sky cell with numpy (no code shared with the Rust reader), and prints
direction, G, BP and RP residuals by magnitude.
usage: check_deep.py <catalogue built with --sun> <data dir> [files=40] [per file=1500]"""
import glob, sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import hpx
cat, data = sys.argv[1], sys.argv[2]; nf = int(sys.argv[3]) if len(sys.argv) > 3 else 40; per = int(sys.argv[4]) if len(sys.argv) > 4 else 1500
RAW = np.dtype([("id","<u8"),("ra","<f8"),("dec","<f8"),("plx","<f4"),("eplx","<f4"),("pmra","<f4"),("pmde","<f4"),("g","<f4"),("bp","<f4"),("rp","<f4"),("ebp","<f4"),("erp","<f4"),("rv","<f4"),("ruwe","<u2"),("nu","<u2"),("ex","<u2"),("fl","<u2")])
meta = dict(l.rstrip("\n").split(" = ", 1) for l in open(f"{cat}/meta.txt")); assert meta["vantage"].startswith("Sun"), meta["vantage"]
R = np.memmap(f"{cat}/stars.bin", dtype=[("x","<u4"),("y","<u4"),("f","<f4"),("sed","<u2"),("dr","<u2")], mode="r"); off = np.fromfile(f"{cat}/cells.bin", dtype="<u8").astype(np.int64)
ext = float(meta["extent"]); k = ext/2**31; cut = float(meta["point_cut_g"])
C = 299792458e9; NN = 232; lnu = np.linspace(np.log(C/2000), np.log(C/200), NN); shapes = np.fromfile(f"{cat}/sed.bin", dtype="<f4").reshape(-1, NN)
P = np.loadtxt(f"{data}/calib/gaia_edr3_passband.dat"); P[P == 99.99] = 0
Z = {l.split()[-1]: np.array([float(l.split()[i]) for i in (0,2,4)]) for l in open(f"{data}/calib/gaia_edr3_zeropt.dat")}; W = []
for b in range(3):
    q = P[:,1+2*b]/P[:,0]; t = (np.log(C/P[:,0])-lnu[0])/(lnu[1]-lnu[0]); i = t.astype(int); w = np.zeros(NN); np.add.at(w, i, q*(1-t+i)); np.add.at(w, i+1, q*(t-i)); W.append(w/q.sum())
cent = np.array(hpx.pix2vec(7, np.arange(12*4**7))).T; rng = np.random.default_rng(1856)
files = sorted(glob.glob(f"{data}/raw/*.raw")); out = []; lost = 0
for f in rng.choice(files, nf, replace=False):
    r = np.fromfile(f, RAW); g = Z["VEGAMAG"][0]-2.5*np.log10(np.maximum(r["g"], 1e-9)); r = r[(g > 4) & (g < cut-0.01) & (r["g"] > 0)]; r = r[rng.permutation(len(r))[:per]]
    a, d = np.radians(r["ra"]), np.radians(r["dec"]); u = np.stack([np.cos(d)*np.cos(a), np.cos(d)*np.sin(a), np.sin(d)], 1); cell = hpx.vec2pix(7, *u.T)
    for c in np.unique(cell):
        s = np.asarray(R[off[c]:off[c+1]]); z = cent[c]; h = np.hypot(z[0], z[1]); e1 = np.array([-z[1]/h, z[0]/h, 0]); e2 = np.cross(z, e1)
        v = z + (s["x"]*k-ext)[:,None]*e1 + (s["y"]*k-ext)[:,None]*e2; v /= np.linalg.norm(v, axis=1)[:,None]
        for i in np.nonzero(cell == c)[0]:
            j = np.argmin(((v-u[i])**2).sum(1)); sep = np.linalg.norm(np.cross(v[j], u[i]))*180/np.pi*3.6e9
            if sep > 100: lost += 1; continue
            m = -2.5*np.log10(s["f"][j]*(shapes[s["sed"][j]]@np.array(W).T)*1e-3)-56.10-Z["AB"]+Z["VEGAMAG"]
            want = [Z["VEGAMAG"][b]-2.5*np.log10(r[n][i]) if r[n][i] > 0 else np.nan for b, n in enumerate(("g","bp","rp"))]
            out.append((want[0], sep, *(1e3*(m-want)), 1086*r["ebp"][i]/max(r["bp"][i], 1e-9), s["dr"][j] & 7))
T = np.array(out); print(f"{meta['name']}: {len(R)} points; {len(T)} random sources from {nf} files found, {lost} without a point within 100 uas (Gaia entries replaced by Hipparcos)")
print(f"direction error: max {T[:,1].max():.3f} uas, median {np.median(T[:,1]):.3f}; tolerance 1 uas\n   G range      n | G residual max | BP residual, mmag: 16/50/84 %, |r|>10 | RP same | catalogue BP error median")
for lo, hi in ((4,10),(10,12),(12,14),(14,15),(15,16),(16,17)):
    t = T[(T[:,0] >= lo) & (T[:,0] < hi)]; b = t[np.isfinite(t[:,3]) & np.isfinite(t[:,4]) & (t[:,6] == 1)]
    if len(b) < 20: continue
    q = lambda x: " ".join(f"{v:+6.1f}" for v in np.percentile(x, [16,50,84]))+f" {100*np.mean(abs(x) > 10):5.1f}%"
    print(f"  {lo:2}..{hi:2} {len(t):8} | {abs(t[:,2]).max():.4f} | {q(b[:,3])} | {q(b[:,4])} | {np.median(b[:,5]):.1f}")
