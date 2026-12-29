"""How wrong is it to keep the Sun's extinction?  For every cloud sight line of
Zucker et al. (2020) (refs/zucker_2020_cloud_distances_tableraw.txt) closer
than 1 kpc: where the cloud really is from RX J1856 and where our sky shows
its shadow.  The shadow is cut into background light, so it moves with the
background stars: for stars at distance D_star it appears at the direction of
those stars from the camera."""
import re, numpy as np
from collections import defaultdict
r = np.radians
def uv(l, b): return np.array([np.cos(r(b))*np.cos(r(l)), np.cos(r(b))*np.sin(r(l)), np.sin(r(b))])
def gal(ra, de): # ICRS -> galactic with pole 192.85948 +27.12825, l_NCP 122.93192
    a, d, a0, d0, l0 = r(ra), r(de), r(192.85948), r(27.12825), r(122.93192)
    b = np.arcsin(np.sin(d)*np.sin(d0)+np.cos(d)*np.cos(d0)*np.cos(a-a0))
    return np.degrees(l0-np.arctan2(np.cos(d)*np.sin(a-a0), np.sin(d)*np.cos(d0)-np.cos(d)*np.sin(d0)*np.cos(a-a0))) % 360, np.degrees(b)
ang = lambda u, v: np.degrees(np.arctan2(np.linalg.norm(np.cross(u, v)), u@v))
l0, b0 = gal(284.146292, -37.908472); X = 123*uv(l0, b0)
print(f"RX J1856.5-3754: l = {l0:.2f}, b = {b0:.2f}, 123 pc")
g = defaultdict(list)
for line in open("refs/zucker_2020_cloud_distances_tableraw.txt"):
    f = [x.strip() for x in line.split("&")]
    if len(f) < 5: continue
    m = re.match(r"\$(\d+)", f[3])
    if m and float(m[1]) < 1000: g[re.sub(r" \(.*", "", f[0])].append((float(f[1]), float(f[2]), float(m[1])))
rows = []
for n, v in g.items():
    P = np.mean([d*uv(l, b) for l, b, d in v], 0); w = P-X; far = 1500*P/np.linalg.norm(P)-X
    u = w/np.linalg.norm(w); s = far/np.linalg.norm(far)
    rows.append((np.linalg.norm(w), n, len(v), np.linalg.norm(P), ang(u, s), np.linalg.norm(P)/np.linalg.norm(w), np.degrees(np.arctan2(u[1], u[0])) % 360, np.degrees(np.arcsin(u[2]))))
print(f"{'cloud':18} {'n':>3} {'d_Sun':>6} {'d_cam':>6} {'l_cam':>6} {'b_cam':>6} {'shadow misplaced by':>20} {'size ratio':>10}")
for c, n, k, d, a, q, l, b in sorted(rows)[:16]: print(f"{n:18} {k:3} {d:6.0f} {c:6.0f} {l:6.1f} {b:+6.1f} {a:18.1f} deg {q:10.2f}")
a = np.array([x[4] for x in rows]); d = np.array([x[3] for x in rows])
print(f"{len(rows)} clouds within 1 kpc: misplacement median {np.median(a):.1f} deg; within 200 pc median {np.median(a[d<200]):.1f} deg ({(d<200).sum()} clouds); beyond 500 pc {np.median(a[d>500]):.1f} deg")
