#!/usr/bin/env python3
"""The brightest and the nearest entries of a catalogue, read with numpy only.
usage: list_sky.py <catalogue> [n]"""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import hpx
cat = sys.argv[1]; n = int(sys.argv[2]) if len(sys.argv) > 2 else 15; meta = dict(l.rstrip("\n").split(" = ", 1) for l in open(f"{cat}/meta.txt"))
R = np.memmap(f"{cat}/stars.bin", dtype=[("x","<u4"),("y","<u4"),("f","<f4"),("sed","<u2"),("dr","<u2")], mode="r"); off = np.fromfile(f"{cat}/cells.bin", dtype="<u8").astype(np.int64); k = float(meta["extent"])/2**31; ext = float(meta["extent"])
f = np.empty(len(R), "<f4"); d = np.empty(len(R), "<u2")
for i in range(0, len(R), 1 << 24): q = np.array(R[i:i+(1 << 24)]); f[i:i+len(q)] = q["f"]; d[i:i+len(q)] = q["dr"]
def show(idx):
    for i in idx:
        r = R[i]; c = np.searchsorted(off, i, side="right")-1; z = np.array(hpx.pix2vec(7, np.array([c]))).T[0]; h = np.hypot(z[0], z[1]); e1 = np.array([-z[1]/h, z[0]/h, 0]); e2 = np.cross(z, e1)
        v = z+(r["x"]*k-ext)*e1+(r["y"]*k-ext)*e2; v /= np.linalg.norm(v)
        print(f"  RA {np.degrees(np.arctan2(v[1], v[0]))%360:9.4f} Dec {np.degrees(np.arcsin(v[2])):+9.4f}  AB mag in G {-2.5*np.log10(r['f']*1e-3)-56.10:7.3f}  distance code {r['dr'] >> 3:5}  route {'XpOwn Bands HipBV GOnly Sun'.split()[r['dr'] & 7]}")
print(f"{meta['name']}: {len(R)} points; brightest {n}:"); show(np.argsort(-f)[:n])
print(f"nearest {n}:"); show(np.argpartition(d >> 3, n)[:n][np.argsort(d[np.argpartition(d >> 3, n)[:n]])])
print("points per magnitude (AB, G band):"); m = -2.5*np.log10(f*1e-3)-56.10; h, _ = np.histogram(m, np.arange(-3, 19)); print("  "+"  ".join(f"{a}:{b}" for a, b in zip(range(-3, 18), h)))
