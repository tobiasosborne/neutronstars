"""Independent oracle for ns-phot: astropy reads the tables, numpy integrates them by
the trapezoid rule on a 0.02 A grid, scipy gives chi^2 tails. Shares no code with the crate.

    /path/to/venv/python -I crates/ns-phot/tests/oracle.py refs > crates/ns-phot/tests/oracle.txt
"""
import sys
import numpy as np
from astropy.io import fits

R = sys.argv[1]
H, C, K = 6.62607015e-27, 2.99792458e10, 1.380649e-16  # CODATA 2018, CGS
PC = 3.0856775814913673e18
PATHS = {
    "WFPC2 F170W": "hst_ota_007 wfpc2_optics_006 wfpc2_f170w_006 wfpc2_dqepc1_005 wfpc2_a2d7pc1_004",
    "WFPC2 F606W": "hst_ota_007 wfpc2_optics_006 wfpc2_f606w_006 wfpc2_dqepc1_005 wfpc2_a2d7pc1_004",
    "ACS/HRC F475W": "hst_ota_007 acs_hrc_m12_006 acs_hrc_m3_005 acs_f475w_hrc_007 acs_hrc_win_005 acs_hrc_ccd_018",
    "STIS/CCD 50CCD": "hst_ota_007 stis_cm1_003 stis_cm2_003 stis_50_007 stis_clm_004 stis_mirvis_008 stis_nm36_029 "
                      "stis_m3_004 stis_k3_004 stis_dw3_004 stis_ccd_005",
}


def ccm(x):
    y = x - 1.82
    a = np.polyval([0.32999, -0.77530, 0.01979, 0.72085, -0.02427, -0.50447, 0.17699, 1.0], y)
    b = np.polyval([-2.09002, 5.30260, -0.62251, -5.38434, 1.07233, 2.28305, 1.41338, 0.0], y)
    u = np.where(x > 5.9, x - 5.9, 0)
    au = 1.752 - 0.316 * x - 0.104 / ((x - 4.67) ** 2 + 0.341) - 0.04473 * u**2 - 0.009779 * u**3
    bu = -3.090 + 1.825 * x + 1.206 / ((x - 4.62) ** 2 + 0.263) + 0.2130 * u**2 + 0.1207 * u**3
    v = x - 8
    af = -1.073 - 0.628 * v + 0.137 * v**2 - 0.070 * v**3
    bf = 13.670 + 4.257 * v - 0.420 * v**2 + 0.374 * v**3
    ai, bi = 0.574 * x**1.61, -0.527 * x**1.61
    sel = [x < 1.1, x <= 3.3, x <= 8.0]
    return np.select(sel, [ai, a, au], af) + np.select(sel, [bi, b, bu], bf) / 3.1


vega = fits.open(f"{R}/data/calspec/alpha_lyr_stis_012.fits")[1].data
lam = np.arange(1100.0, 12000.0, 0.02)
trap = lambda y: np.sum(0.5 * (y[1:] + y[:-1])) * 0.02
for name, path in PATHS.items():
    t = np.ones_like(lam)
    for c in path.split():
        d = fits.open(f"{R}/data/hst/{c}_syn.fits")[1].data
        t *= np.interp(lam, d.field(0).astype(float), d.field("THROUGHPUT").astype(float), left=0, right=0)
    T = 63.5 * 1.602176634e-12 / K
    nu = C * 1e8 / lam
    f = np.pi * 2 * H * nu**3 / C**2 / np.expm1(H * nu / (K * T)) * (36.7e5 / (1e3 * PC)) ** 2 * nu / lam
    f *= 10 ** (-0.4 * 0.12 * ccm(1e4 / lam))
    w = t * lam
    mean, v = trap(f * w) / trap(w), trap(np.interp(lam, vega["WAVELENGTH"], vega["FLUX"].astype(float)) * w) / trap(w)
    piv = np.sqrt(trap(w) / trap(t / lam))
    print(f"{name}|{-2.5*np.log10(mean)-21.1:.9f}|{-2.5*np.log10(mean)+2.5*np.log10(v):.9f}|{piv:.6f}|{t.max():.9f}")
