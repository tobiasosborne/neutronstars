"""Nested HEALPix in numpy, for the oracles.  Independent of src/healpix.rs:
pixel centres from the ring formulae; vec2pix from the plane projection."""
import numpy as np
JR = np.array([2,2,2,2,3,3,3,3,4,4,4,4]); JP = np.array([1,3,5,7,0,2,4,6,1,3,5,7])
def _compact(v, L):
    r = np.zeros_like(v)
    for b in range(L): r |= ((v >> (2*b)) & 1) << b
    return r
def _spread(v, L):
    r = np.zeros_like(v)
    for b in range(L): r |= ((v >> b) & 1) << (2*b)
    return r
def pix2vec(L, p):
    ns = 1 << L; p = np.asarray(p, dtype=np.int64); face = p >> (2*L); q = p & (ns*ns-1)
    ix, iy = _compact(q, L), _compact(q >> 1, L); jr = JR[face]*ns - ix - iy - 1
    pol = (jr < ns) | (jr > 3*ns); nr = np.where(jr < ns, jr, np.where(jr > 3*ns, 4*ns-jr, ns))
    z = np.where(jr < ns, 1-nr**2/(3*ns**2), np.where(jr > 3*ns, nr**2/(3*ns**2)-1, (2*ns-jr)*2/(3*ns)))
    ks = np.where(pol, 0, (jr-ns) & 1); jp = (JP[face]*nr + ix - iy + 1 + ks)//2
    jp = np.where(jp > 4*ns, jp-4*ns, np.where(jp < 1, jp+4*ns, jp)); ph = (jp-(ks+1)*0.5)*np.pi/2/nr
    s = np.sqrt((1-z)*(1+z)); return s*np.cos(ph), s*np.sin(ph), z
def vec2pix(L, x, y, z):
    ns = 1 << L; t = (np.arctan2(y, x) % (2*np.pi))*2/np.pi; za = abs(z)
    # projection plane (u, v): faces are unit squares rotated by 45 degrees
    eq = za <= 2/3; tt = np.where(eq, 0, t - np.floor(t)); sg = np.sqrt(np.maximum(3*(1-za), 0))
    v = np.where(eq, z*0.75, np.sign(z)*(1 - sg/2)); u = np.where(eq, t, np.floor(t)+0.5+(tt-0.5)*sg)
    a, b = u + v + 0.5, u - v + 0.5            # along the two pixel axes, in face units
    fa, fb = np.floor(a).astype(int), np.floor(b).astype(int); s = fa - fb # face row: v
    ix, iy = np.floor((a-fa)*ns).astype(np.int64), np.floor((b-fb)*ns).astype(np.int64)
    face = np.select([s == 0, s > 0], [4 + fa % 4, fb % 4], 8 + fa % 4)
    return (face.astype(np.int64) << (2*L)) + _spread(ix, L) + (_spread(ns-1-iy, L) << 1)
if __name__ == "__main__":
    for L in (0, 1, 3, 6): p = np.arange(12*4**L); q = vec2pix(L, *pix2vec(L, p)); print("level", L, "round trip failures", (p != q).sum(), "of", len(p), "" if (p == q).all() else list(zip(p[p != q][:8], q[p != q][:8])))
