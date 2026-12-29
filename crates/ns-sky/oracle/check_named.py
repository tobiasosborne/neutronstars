#!/usr/bin/env python3
"""Where the best-known neighbours of the Sun stand in the sky of RX J1856, worked out
with mpmath from the archive rows, next to what the catalogue holds.  The distance is
the posterior median, by brute-force quadrature with the scale length L that the
tier-0 meta.txt records.  usage: check_named.py <tier 0> <data dir>"""
import csv, glob, sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vantage_oracle import *; import hpx
cat, data = sys.argv[1], sys.argv[2]; zero = -0.017
NAMED = {71683: "alpha Cen A", 71681: "alpha Cen B", 70890: "Proxima", 87937: "Barnard's star", 32349: "Sirius", 54035: "Lalande 21185", 16537: "epsilon Eri",
         8102: "tau Ceti", 37279: "Procyon", 97649: "Altair", 91262: "Vega", 30438: "Canopus", 24436: "Rigel", 85927: "Shaula", 90185: "Kaus Australis"}
rd = lambda g: (r for f in sorted(glob.glob(f"{data}/tier0/{g}_*.csv")) for r in csv.DictReader(open(f)))
hip = {int(r["hip"]): r for r in rd("hip2") if int(r["hip"]) in NAMED}; xm = {int(r["source_id"]): int(r["hip"]) for r in rd("hipx") if int(r["hip"]) in NAMED}
gaia = {xm[int(r["source_id"])]: r for g in ("gaia_bright", "gaia_near") for r in rd(g) if int(r["source_id"]) in xm}
meta = dict(l.rstrip("\n").split(" = ", 1) for l in open(f"{cat}/meta.txt")); ext = float(meta["extent"]); k = ext/2**31
R = np.memmap(f"{cat}/stars.bin", dtype=[("x","<u4"),("y","<u4"),("f","<f4"),("sed","<u2"),("dr","<u2")], mode="r"); off = np.fromfile(f"{cat}/cells.bin", dtype="<u8").astype(np.int64)
P = np.loadtxt(f"{data}/calib/gaia_edr3_passband.dat"); zl = [l.split() for l in open(f"{data}/calib/gaia_edr3_zeropt.dat")]
zv, za = [float(next(z for z in zl if z[-1] == s)[0]) for s in ("VEGAMAG", "AB")]
mag = lambda f: -2.5*np.log10(f*1e-3)-56.10-za+zv
Ls = [float(x) for x in meta["prior_l_kpc"].split()]
def median(w, e, G): # kpc; w in mas; bins of sky_tier0.rs: G = 3..4, .., 8..8.5
    L = Ls[int(np.clip(np.floor(G-3), 0, 5))]; r = np.linspace(max(1/(w+9*e), 1e-5), 1/max(w-9*e, 1/(40*L)), 2000001)
    y = 2*np.log(r)-r/L-0.5*((w-1/r)/e)**2; y = np.exp(y-y.max()); F = np.concatenate([[0], np.cumsum((y[1:]+y[:-1])/2)]); return mpf(float(np.interp(F[-1]/2, F, r)))
def nearest(n, want): # closest star within 2 mag of the expected brightness
    n = np.array([float(x) for x in n]); q = int(hpx.vec2pix(7, *n[:,None])[0]); z = np.array(hpx.pix2vec(7, np.array([q]))).T[0]; best = None
    C = np.array(hpx.pix2vec(7, np.arange(12*4**7))).T; 
    for q in np.nonzero(C@n > np.cos(0.012))[0]:
        r = R[off[q]:off[q+1]]
        if not len(r): continue
        z = C[q]; h = np.hypot(z[0], z[1]); e1 = np.array([-z[1]/h, z[0]/h, 0]); e2 = np.cross(z, e1)
        v = z + (r["x"]*k-ext)[:,None]*e1 + (r["y"]*k-ext)[:,None]*e2; v /= np.linalg.norm(v, axis=1)[:,None]
        s = np.where(abs(mag(r["f"])-want) < 2, np.linalg.norm(v-n, axis=1), 9.); i = s.argmin()
        if best is None or s[i] < best[0]: best = (s[i], r["f"][i])
    return best
a = (18 + mpf(56)/60 + mpf("35.11")/3600)*15*deg; d = -(37 + mpf(54)/60 + mpf("30.5")/3600)*deg; X = uv(a, d)*123
p = matrix([-sin(a), cos(a), 0]); q = matrix([-sin(d)*cos(a), -sin(d)*sin(a), cos(d)]); pa = mpf("100.3")*deg
beta = 123*mpf("331.2")*MAS*(p*sin(pa) + q*cos(pa))/c; tcam = -mpf(123)/c
print(f"{'star':16}{'from':6}{'d Sun pc':>9}{'d cam pc':>9}{'moved deg':>10}{'RA':>10}{'Dec':>10}{'flux ratio':>12}{'G cam':>7} | catalogue offset, mas; 1 sigma of the parallax, mas")
for h, name in NAMED.items():
    g = gaia.get(h); f = lambda x: float(x) if x else 0.0
    if g and g["parallax"] and f(g["phot_g_mean_mag"]) >= 4 and g["phot_bp_mean_flux"]:
        G0, e_ = f(g["phot_g_mean_mag"]), f(g["parallax_error"])
        src, ra, de, plx, pa_, pd_, vr, dt = "Gaia", g["ra"], g["dec"], 1/median(f(g["parallax"])-zero, f(g["parallax_error"]), f(g["phot_g_mean_mag"])), g["pmra"], g["pmdec"], g["radial_velocity"] or 0, 0
    else:
        r = hip[h]; G0, e_ = f(r["hp_mag"])-0.1, f(r["e_plx"])
        src, ra, de, plx, pa_, pd_, vr, dt = "Hip", mpf(r["ra_rad"])/deg, mpf(r["de_rad"])/deg, 1/median(f(r["plx"]), f(r["e_plx"]), f(r["hp_mag"])-0.1), r["pm_ra"], r["pm_de"], 0, mpf("24.75")
    b0, v = star(ra, de, plx, pa_, pd_, vr); b0 = b0 + v*dt
    n, dd, D, s = see(b0, v, X, tcam, beta); nb = b0/norm(b0); moved = mp.acos(dot(n, nb))/deg
    n2 = see(b0*(1+mpf(e_)*norm(b0)/1000), v, X, tcam, beta)[0]; sig = float(norm(n2-n))
    fac = (norm(b0)/dd)**2*D; o, fl = nearest(n, G0-2.5*np.log10(float(fac))); ra2 = atan2(n[1], n[0])/deg % 360
    print(f"{name:16}{src:6}{float(norm(b0)):9.4f}{float(dd):9.3f}{float(moved):10.3f}{float(ra2):10.4f}{float(asin(n[2])/deg):+10.4f}{float(fac):12.4e}{mag(fl):7.2f} | {o*180/np.pi*3.6e6:12.3f} {sig*180/np.pi*3.6e6:12.0f}")
