"""Choose the sources whose XP coefficients we fetch: calibrators with an HST
spectrum, a colour-stratified template sample, and the stars that are
brightest at RX J1856.  Writes big/sky/xp/{calib.csv,targets.txt}."""
import csv, glob, json, pathlib, re, zipfile
import numpy as np
B = pathlib.Path("/home/tobias/neutronstars/refs/data/big/sky")
hipx = {}; hd = {}
for k in range(3):
    for r in csv.DictReader(open(B/f"tier0/hipx_{k}.csv")): hipx[int(r["hip"])] = int(r["source_id"])
    for r in csv.DictReader(open(B/f"tier0/hip1_{k}.csv")):
        if r["hd"]: hd[int(r["hd"])] = int(r["hip"])
def card(b, key):
    m = re.search(rf"{key:<8}= *'?([^'/]*)".encode(), b); return m.group(1).decode().strip() if m else ""
cal = []
z = zipfile.ZipFile(B/"calib/stis_ngsl_v2.zip")
for n in z.namelist():
    if not n.endswith(".fits"): continue
    b = z.read(n)[:5760]; h = int(float(card(b, "HIPP") or 0))
    if h in hipx: cal.append(("ngsl", n, hipx[h], card(b, "DATAQUAL")))
for p in sorted((B/"calib/calspec").glob("hd*.fits")):
    m = re.match(r"hd(\d+)_", p.name); h = hd.get(int(m.group(1)))
    if h in hipx: cal.append(("calspec", p.name, hipx[h], "good"))
with open(B/"xp/calib.csv", "w") as f:
    f.write("set,file,source_id,quality\n"); [f.write(",".join(map(str, c)) + "\n") for c in cal]
rows = []
for f in sorted(glob.glob(str(B/"tier0/gaia_bright_*.csv"))):
    for r in csv.DictReader(open(f)):
        if r["has_xp_continuous"] == "true" and r["phot_bp_mean_mag"] and r["phot_rp_mean_mag"] and r["parallax"]:
            rows.append((int(r["source_id"]), *(float(r[k]) for k in ("ra","dec","parallax","phot_g_mean_mag","phot_bp_mean_mag","phot_rp_mean_mag","phot_bp_rp_excess_factor","ruwe"))))
ids = np.array([r[0] for r in rows]); a = np.array([r[1:] for r in rows])
ra, de = np.radians(a[:,0]), np.radians(a[:,1]); d = 1000/np.maximum(a[:,2], 0.2)
u = lambda r, d: np.stack([np.cos(d)*np.cos(r), np.cos(d)*np.sin(r), np.sin(d)], 1)
X = 123*u(np.radians([284.146292]), np.radians([-37.908472]))[0]
w = u(ra, de)*d[:,None] - X; dc = np.linalg.norm(w, axis=1)
m = a[:,3] + 5*np.log10(dc/d)
bright = ids[np.argsort(m)[:24000]]
# templates: up to 90 per 0.1 mag of BP-RP, clean stars of both the bright list and the faint raw files
raw = np.dtype([("id","<u8"),("ra","<f8"),("dec","<f8"),("plx","<f4"),("eplx","<f4"),("pmra","<f4"),("pmde","<f4"),("g","<f4"),("bp","<f4"),("rp","<f4"),("ebp","<f4"),("erp","<f4"),("rv","<f4"),("ruwe","<u2"),("nu","<u2"),("ex","<u2"),("fl","<u2")])
assert raw.itemsize == 72
rng = np.random.default_rng(1856)
P = [np.stack([a[:,4]-a[:,5], a[:,3], a[:,6]], 1)]; I = [ids]
files = sorted(glob.glob(str(B/"raw/*.raw")))
for f in files[::max(1, len(files)//40)]:
    x = np.fromfile(f, dtype=raw); x = x[(x["fl"] & 4 != 0) & (x["fl"] & 0x70 == 0) & (x["bp"]/x["ebp"] > 60) & (x["rp"]/x["erp"] > 60)]
    P.append(np.stack([25.3385422158-2.5*np.log10(x["bp"])-24.7478955012+2.5*np.log10(x["rp"]), 25.6873668671-2.5*np.log10(x["g"]), x["ex"]/1e3], 1)); I.append(x["id"].astype(np.int64))
nb = len(ids); P = np.concatenate(P); I = np.concatenate(I); src = np.arange(len(I)) < nb
tmpl = []
for c in np.arange(-0.7, 5.9, 0.1):
    s = (P[:,0] >= c) & (P[:,0] < c+0.1)
    if not s.any(): continue
    med = np.median(P[s,2]); s &= abs(P[s.nonzero()[0][0],2]*0 + P[:,2] - med) < 0.06*med
    for part in (s & src & (P[:,1] > 5.5), s & ~src):
        j = part.nonzero()[0]; tmpl.append(I[rng.permutation(j)[:45]])
tmpl = np.unique(np.concatenate(tmpl))
t = list(dict.fromkeys([c[2] for c in cal] + tmpl.tolist() + bright.tolist()))
(B/"xp/targets.txt").write_text("\n".join(map(str, t)) + "\n")
print(f"calibrators {len(cal)} (ngsl {sum(c[0]=='ngsl' for c in cal)}), templates {len(tmpl)}, bright {len(bright)} to apparent G {np.sort(m)[23999]:.2f} at the camera, targets {len(t)}")
