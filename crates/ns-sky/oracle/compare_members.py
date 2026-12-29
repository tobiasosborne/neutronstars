#!/usr/bin/env python3
"""How much the sky changes between two builds (ensemble member, other distance of the star).

Sums point and diffuse light (G band) into HEALPix level-5 and level-7 pixels with numpy and
prints totals and the rms ln ratio over the sky.  usage: compare_members.py <reference> <other>..."""
import sys, numpy as np
def load(cat):
    meta = dict(l.rstrip("\n").split(" = ", 1) for l in open(f"{cat}/meta.txt")); NN = 232
    f = np.memmap(f"{cat}/stars.bin", dtype="<f4", mode="r")[2::4]; off = np.fromfile(f"{cat}/cells.bin", dtype="<u8").astype(np.int64)
    p = np.zeros(12*4**7); top = np.zeros(12*4**7) # cells are flux-sorted: the first record is the brightest
    for a in range(0, len(p), 4096):
        o = off[a:a+4097]; b = np.array(f[o[0]:o[-1]], dtype=float); c = np.concatenate([[0], np.cumsum(b)]); p[a:a+4096] = c[o[1:]-o[0]]-c[o[:-1]-o[0]]
        ne = np.nonzero(np.diff(o))[0]; top[a+ne] = b[o[ne]-o[0]]
    lev = int(meta["diffuse_level"]); K = len(np.fromfile(f"{cat}/basis.bin", dtype="<f4"))//NN; d = np.zeros(12*4**7)
    m = np.memmap(f"{cat}/diffuse.bin", dtype="<f4", mode="r").reshape(-1, K); n = 4**(lev-7); om = 4*np.pi/(12*4**lev)
    for a in range(0, len(d), 4096): d[a:a+4096] = np.asarray(m[a*n:(a+4096)*n], dtype=float).sum(1).reshape(-1, n).sum(1)*om # <basis>_G = 1
    return meta, len(f), p, d, top
r = load(sys.argv[1]); print(f"{'name':12} {'points':>11} {'point light':>12} {'diffuse':>10}  rms ln ratio to {r[0]['name']}: points level 5 | diffuse level 5 | diffuse level 7 | median |ln| of a cell's brightest star")
for c in sys.argv[1:]:
    q = load(c); s = [f"{q[0]['name']:12} {q[1]:11} {q[2].sum():12.5e} {q[3].sum():10.4e} "]
    for i, n in ((2, 16), (3, 16), (3, 1)):
        x, y = r[i].reshape(-1, n).sum(1), q[i].reshape(-1, n).sum(1); g = (x > 0) & (y > 0); s.append(f"{np.std(np.log(y[g]/x[g])):.4f}")
    g = (r[4] > 0) & (q[4] > 0); s.append(f"{np.median(abs(np.log(q[4][g]/r[4][g]))):.4f}"); print(" | ".join(s))
