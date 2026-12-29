#!/usr/bin/env python3
"""Regenerate crates/ns-atm/tests/data/published/*.csv from the PDFs in refs/.

    python3 -I crates/ns-atm/oracle/digitise/extract.py

Curves are read from the vector paths of the figures (pdftocairo -svg). Only the
vertices the plotting program drew are written: nothing is interpolated,
smoothed or extrapolated. Needs numpy and pdftocairo.
"""
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, __file__.rsplit("/", 1)[0])  # python -I drops the script dir
import numpy as np

from digi import OUT, REFS, Axis, load, ticks

SIGMA = 5.670374419e-5  # erg cm^-2 s^-1 K^-4; used for the printed self-check only
EDGE = 0.04  # pt


# ---------------------------------------------------------------- text quoting
def raw_lines(name):
    return (REFS / name).read_bytes().split(b"\n")


def quote_lines(name, needle, count=None):
    """Lines of refs/<name> starting at the unique line containing `needle`.

    count=None: up to (excluding) the next \\label or \\end{figure}."""
    L = raw_lines(name)
    hits = [i for i, l in enumerate(L) if needle.encode() in l]
    assert len(hits) == 1, f"{name}: needle {needle!r} found {len(hits)} times"
    i = hits[0]
    if count is None:
        j = i + 1
        while not (b"\\label" in L[j] or b"\\end{figure" in L[j]):
            j += 1
    else:
        j = i + count
    return [l for l in L[i:j] if l.strip()]


HL, VA, SU, HE = ("ho_lai_2003_atmospheres_vacuum", "van_adelsberg_lai_2006_magnetic_atm",
                  "suleimanov_potekhin_werner_2009_mag_atm", "heinke_2006_nsatmos")


def caption_after(key, graphic):
    """Caption block following the \\includegraphics / \\plotone of `graphic`."""
    L = raw_lines(key + ".tex")
    hits = [i for i, l in enumerate(L) if graphic.encode() in l and not l.lstrip().startswith(b"%")]
    assert len(hits) == 1, f"{key}: graphic {graphic} found {len(hits)} times"
    i = hits[0]
    while b"\\caption" not in L[i]:
        i += 1
    j = i + 1
    while not (b"\\label" in L[j] or b"\\end{figure" in L[j]):
        j += 1
    block = L[i:j + (1 if b"\\label" in L[j] and L[j].strip().index(b"\\label") > 0 else 0)]
    return [l for l in block if l.strip()]


# ---------------------------------------------------------------- calibration
def make_axis(tk, anchors, log, step=None):
    """Assign a value to every tick, seeded by two (pt, value) anchors, then fit all."""
    (p1, v1), (p2, v2) = anchors
    t = (lambda v: np.log10(v)) if log else (lambda v: v)
    a = (t(v2) - t(v1)) / (p2 - p1)
    pts, vals = [], []
    for p, _len in tk:
        u = t(v1) + a * (p - p1)
        if log:
            k = np.floor(u + 1e-6)
            cand = [m * 10.0**d for d in (k - 1, k, k + 1) for m in range(1, 10)]
        else:
            cand = [step * round(u / step)]
        best = min(cand, key=lambda c: abs(t(c) - u))
        if abs((t(best) - u) / a) < 0.3:
            pts.append(p)
            vals.append(best)
    assert len(pts) >= 3, (anchors, tk)
    return Axis(pts, vals, log)


class Panel:
    def __init__(self, key, page, box, xa, ya, xlog=True, ylog=True, xstep=None, ystep=None):
        self.key, self.page, self.box = key, page, box
        self.paths = PAGES.setdefault((key, page), load(key, page))
        t = ticks(self.paths, box)
        self.X = make_axis(t["bottom"], xa, xlog, xstep)
        self.Y = make_axis(t["left"], ya, ylog, ystep)

    def is_frame(self, s):
        x0, x1, y0, y1 = self.box
        near = lambda v, a, b: (abs(v - a) < 0.15) | (abs(v - b) < 0.15)
        if len(s) == 2:
            a, b = s
            L = np.abs(a - b)
            if L[1] < 0.05 and L[0] > 12:
                return True  # legend sample or annotation arrow
            if L[0] < 0.05 and (near(a[1], y0, y1) or near(b[1], y0, y1)):
                return True  # tick on top/bottom edge, or a side of the frame
            if L[1] < 0.05 and (near(a[0], x0, x1) or near(b[0], x0, x1)):
                return True
        return bool(np.all(near(s[:, 0], x0, x1) | near(s[:, 1], y0, y1)))

    def curve(self, dash=None, color=(0, 0, 0), wpt=None, sort_pieces=False, minpts=2, minspan=0.0):
        """Concatenate all strokes of one line style inside the box."""
        x0, x1, y0, y1 = self.box
        pieces, width, clipped = [], None, 0
        for p in self.paths:
            col = tuple(int(float(v)) for v in p["color"][4:-1].replace("%", "").split(","))
            if p["dash"] != dash or col != color or (wpt and abs(p["wpt"] - wpt) > 0.02):
                continue
            for s in p["sub"]:
                if len(s) < minpts or np.ptp(s[:, 0]) < minspan or self.is_frame(s):
                    continue
                inside = ((s[:, 0] >= x0 - EDGE) & (s[:, 0] <= x1 + EDGE) &
                          (s[:, 1] >= y0 - EDGE) & (s[:, 1] <= y1 + EDGE))
                if 2 * inside.sum() < len(s):  # belongs to another panel (shared edges)
                    continue
                # a stroke belongs to this panel only if it does not live in a neighbouring one
                if s[:, 0].min() < x0 - 3 or s[:, 0].max() > x1 + 3:
                    continue
                clipped += int((~inside).sum())
                q = s[inside]
                pieces.append(q[::-1] if q[-1, 0] < q[0, 0] else q)  # some curves are drawn right to left
                width = p["wpt"]
        assert pieces, f"{self.key} p{self.page}: no stroke for dash={dash} color={color} wpt={wpt}"
        if sort_pieces:
            pieces.sort(key=lambda s: (s[:, 0].min(), s[:, 0].max()))
        pts = np.vstack(pieces)
        keep = [0]
        for i in range(1, len(pts)):
            if np.abs(pts[i] - pts[keep[-1]]).max() > 1e-3:
                if pts[i, 0] < pts[keep[-1], 0]:
                    back = pts[keep[-1], 0] - pts[i, 0]
                    assert back < 0.15, f"{self.key} p{self.page} {dash} {color}: x runs back {back} pt at {pts[i]}"
                    pts[i, 0] = pts[keep[-1], 0]  # near-vertical line wall: pen quantisation, < 0.15 pt
                keep.append(i)
        return pts[keep], width, clipped


def rdp_select(pts, nmax):
    """Douglas-Peucker: a subset of the drawn vertices, at most nmax of them."""
    if len(pts) <= nmax:
        return pts, 0.0
    eps = 0.005
    while True:
        keep = np.zeros(len(pts), bool)
        keep[[0, -1]] = True
        stack = [(0, len(pts) - 1)]
        while stack:
            i, j = stack.pop()
            if j <= i + 1:
                continue
            a, b = pts[i], pts[j]
            d = b - a
            q = pts[i + 1:j] - a
            u = np.clip(q @ d / max(d @ d, 1e-12), 0, 1)
            dist = np.linalg.norm(q - u[:, None] * d, axis=1)
            k = int(np.argmax(dist))
            if dist[k] > eps:
                keep[i + 1 + k] = True
                stack += [(i, i + 1 + k), (i + 1 + k, j)]
        if keep.sum() <= nmax:
            return pts[keep], eps
        eps *= 1.3


PAGES = {}
CHECKS = []
DRAWN = {}  # (key, page) -> selected vertices in pt, for --overlay


def emit(fname, panel, data, *, fig, caption, params, style, xdef, ydef, extra_quotes=(), notes=(),
         integral=None, **sel):
    pts, width, clipped = panel.curve(**data) if isinstance(data, dict) else data
    drawn = len(pts)
    pts, eps = rdp_select(pts, 200)
    x, y = panel.X(pts[:, 0]), panel.Y(pts[:, 1])
    assert np.all(np.isfinite(x)) and np.all(np.isfinite(y)), fname
    DRAWN.setdefault((panel.key, panel.page), []).append(pts)
    assert np.all(np.diff(x) >= -1e-9 * np.abs(x[:-1])), f"{fname}: x not monotonic"
    unc = []
    for name, ax in (("x", panel.X), ("y", panel.Y)):
        u = float(np.hypot(ax.resid, abs(ax.a) * (width / 2 + 0.01)))
        unc.append(f"{name} +-{(10**u - 1) * 100:.2f} %" if ax.log else f"{name} +-{u:.3g} axis units")
    lines = [f"# source: {panel.key}", f"# figure: {fig}; PDF page {panel.page}",
             "# caption (verbatim lines; text after 'caption: ' is byte-identical to the local source):"]
    head = [l.encode() for l in lines]
    head += [b"# caption: " + l for l in caption]
    head += [b"# quote: " + l for l in extra_quotes]
    tail = [f"# parameters: {params}", f"# curve: {style}", f"# x: {xdef}", f"# y: {ydef}",
            "# calibration: " + panel.X.describe("x"), "# calibration: " + panel.Y.describe("y"),
            f"# reading uncertainty (calibration residual + half line width {width/2:.3f} pt): " + ", ".join(unc),
            "#   on steep parts the y error is dominated by the x error times the slope; this does not "
            "include the accuracy of the original authors' plotting",
            f"# points: {len(pts)} of {drawn} drawn vertices"
            + (f" (Douglas-Peucker, max deviation {eps:.3f} pt)" if eps else " (all)")
            + (f"; {clipped} vertices outside the frame dropped" if clipped else ""),
            f"# range: x {x[0]:.5g} .. {x[-1]:.5g}"]
    if len(pts) < 40:
        tail.append("# note: fewer than 40 vertices exist in the figure; none were added")
    if clipped:
        tail.append("# note: where the curve leaves the plot frame (e.g. a line core below the y limit) there is "
                    "a gap between neighbouring rows; do not interpolate across it")
    if panel.key == SU:
        tail.append("# note: dashed/dotted styles are separate short strokes; rows are their end points, dash gaps "
                    "are not filled")
    tail += [f"# note: {n}" for n in notes]
    if integral:
        kind, T = integral
        xf, yf = panel.X(panel.curve(**data)[0][:, 0]), panel.Y(panel.curve(**data)[0][:, 1])
        val = np.sum(0.5 * (yf[1:] + yf[:-1]) * np.diff(xf)) * (4 * np.pi if kind == "H" else 1.0)
        ratio = val / (SIGMA * T**4)
        what = "4 pi int H_E dE" if kind == "H" else "int F_E dE"
        tail.append(f"# check: {what} over the digitised range only (no extrapolation) = {val:.4g} "
                    f"erg cm^-2 s^-1 = {ratio:.3f} x sigma T_eff^4 (T_eff = {T:g} K)")
        CHECKS.append((fname, ratio, x[0], x[-1]))
    else:
        CHECKS.append((fname, None, x[0], x[-1]))
    head += [l.encode() for l in tail]
    head.append(b"x,y")
    body = [f"{a:.6g},{b:.6g}".encode() for a, b in zip(x, y)]
    (OUT / f"{fname}.csv").write_bytes(b"\n".join(head + body) + b"\n")


# ---------------------------------------------------------------- Ho & Lai 2003
def ho_lai():
    g = quote_lines(HL + ".tex", "For $g=(GM/R^2)", 2)
    base = "fully ionised H, field normal to surface (Theta_B = 0), g = 2.4e14 cm s^-2"
    E = "photon energy E [keV] (not stated to be redshifted; surface value)"
    F = "F_nu [erg s^-1 cm^-2 keV^-1], as labelled on the axis"
    styles = {"nc": (None, "solid: vacuum polarisation, no mode conversion"),
              "mc": ("75.83 22.749", "dashed: vacuum polarisation, complete mode conversion"),
              "nv": ("5.68725 11.3745 30.332 11.3745", "dot-dashed: no vacuum polarisation"),
              "bb": ("5.68725 11.3745", "dotted: blackbody T = 5e6 K (control curve, known analytically)")}
    figs = [(11, 14, (339.43, 526.07, 70.2, 260.35), "{f11.eps}", "1e14",
             ((339.43, .1), (526.07, 10)), ((96.46, 1e22), (227.55, 1e20))),
            (12, 15, (76.39, 263.03, 70.2, 260.35), "{f12.eps}", "5e14",
             ((76.39, .1), (263.03, 10)), ((96.46, 1e22), (227.55, 1e20)))]
    for fig, page, box, graphic, B, xa, ya in figs:
        P = Panel(HL, page, box, xa, ya)
        cap = caption_after(HL, graphic)
        for k, (dash, desc) in styles.items():
            emit(f"{HL}_fig{fig}_B{B}_{k}", P, dict(dash=dash, minpts=8, minspan=12, wpt=0.132), fig=f"Figure {fig}", caption=cap,
                 extra_quotes=g, params=f"B = {B} G, T_eff = 5e6 K, {base}", style=desc, xdef=E, ydef=F,
                 integral=("F", 5e6))

    # Temperature profiles.
    P = Panel(HL, 13, (342.43, 533.4, 231.67, 310.95), ((350.69, 1e-3), (516.79, 1e3)),
              ((236.41, 8e6), (293.05, 2e6)), ylog=False, ystep=5e5)
    cap = caption_after(HL, "{f9.eps}")
    for k, dash, desc in (("nc", None, "solid: vacuum polarisation, no mode conversion"),
                          ("mc", "87.6878 26.3063", "long-dashed: complete mode conversion"),
                          ("nv", "6.57658 13.1532 35.0751 13.1532", "dot-dashed: no vacuum polarisation")):
        emit(f"{HL}_fig9_B1e14_T_{k}", P, dict(dash=dash, minpts=8, minspan=12, wpt=0.132),
             fig="Figure 9, lower panel", caption=cap, extra_quotes=g,
             params=f"B = 1e14 G, T_eff = 5e6 K, {base}", style=desc,
             xdef="mass density rho [g cm^-3]", ydef="temperature T [K]")
    P = Panel(HL, 13, (83.31, 263.03, 70.2, 260.35), ((83.31, 1e-4), (248.81, 1e3)),
              ((70.2, 8e6), (214.57, 2e6)), ylog=False, ystep=5e5)
    cap = caption_after(HL, "{f8.eps}")
    for k, dash, desc in (("nc20", None, "solid: vacuum polarisation, no conversion, 20 points per decade"),
                          ("nv", "5.68725 11.3745 30.332 11.3745", "dot-dashed: no vacuum polarisation")):
        emit(f"{HL}_fig8_B5e14_T_{k}", P, dict(dash=dash, minpts=8, minspan=12, wpt=0.132), fig="Figure 8", caption=cap, extra_quotes=g,
             params=f"B = 5e14 G, T_eff = 5e6 K, {base}", style=desc,
             xdef="Thomson optical depth tau", ydef="temperature T [K]")


# ---------------------------------------------------------------- van Adelsberg & Lai 2006
DOT, SHORT, LONG = "5.97324 11.9465", "31.8573 23.893", "79.6432 23.893"


def va():
    tex = VA + ".tex"
    g = quote_lines(tex, "where $P$ is the pressure of electrons and ions", 3)
    n = quote_lines(tex, "For our models, we consider plane-parallel", 2)
    base = "fully ionised H, field normal to surface, g = 2.4e14 cm s^-2"
    E = "photon energy E [keV] (not stated to be redshifted; surface value)"
    F = "flux [erg cm^-2 s^-1 keV^-1], as labelled on the axis"
    def spectra(fig, box, xa, ya, page, graphic, styles, B, T):
        P = Panel(VA, page, box, xa, ya)
        cap = caption_after(VA, graphic)
        if fig == 8:  # "Same as Fig. 6": quote the parent caption too
            cap = cap + caption_after(VA, "{b10t10.eps}")
        for k, (dash, color, desc) in styles.items():
            emit(f"{VA}_fig{fig}_B{B}_T{T:.0e}_{k}".replace("e+0", "e"), P, dict(dash=dash, color=color, minpts=3),
                 fig=f"Figure {fig}", caption=cap, extra_quotes=g + n,
                 params=f"B = {B} G, T_eff = {T:g} K, {base}", style=desc, xdef=E, ydef=F,
                 integral=("F", T))

    red, grn, blu, cyn, mag = (100, 0, 0), (0, 100, 0), (0, 0, 100), (0, 100, 100), (100, 0, 100)
    four = {"nv": (SHORT, red, "red short-dashed: no vacuum polarisation"),
            "noconv": (DOT, grn, "green dotted: vacuum polarisation, no mode conversion"),
            "partial": (None, blu, "blue solid: vacuum polarisation, partial mode conversion"),
            "complete": (LONG, cyn, "cyan long-dashed: vacuum polarisation, complete mode conversion")}
    box = (77.69, 273.71, 70.71, 270.41)
    four["bb"] = ("5.97324 11.9465 31.8573 11.9465", mag, "magenta dash-dotted: blackbody T = 1e6 K (control curve)")
    spectra(6, box, ((77.69, .01), (228.51, 1)), ((88.83, 1e20), (270.41, 1e17)), 14, "{b10t10.eps}", four, "1e14", 1e6)
    del four["bb"]
    spectra(8, box, ((77.69, .01), (267.44, 10)), ((94.2, 1e22), (270.41, 1e19)), 15, "{b10t50.eps}", four, "1e14", 5e6)
    nine = {"partial": (None, red, "red solid: vacuum polarisation, partial mode conversion"),
            "nv": (DOT, grn, "green dotted: no vacuum polarisation")}
    lower = (77.69, 273.71, 368.07, 567.77)
    P = Panel(VA, 15, lower, ((77.69, .01), (248.12, 1)), ((399.23, 1e20), (524.07, 1e18)))
    cap = caption_block(tex, "Spectrum of the hydrogen atmosphere model with $B=4")
    for k, (dash, color, desc) in nine.items():
        emit(f"{VA}_fig9_B4e13_T1e6_{k}", P, dict(dash=dash, color=color), fig="Figure 9", caption=cap,
             extra_quotes=g + n, params=f"B = 4e13 G, T_eff = 1e6 K, {base}", style=desc, xdef=E, ydef=F,
             integral=("F", 1e6))

    # Temperature profiles, with the paper's own fitting formula as an independent check.
    fits = {
        4: (0.683, [0.00828, 0.0614, -0.304, 0.266, -0.0719, 0.00652], [-0.313, -0.374, -0.162, -0.0234],
            ["1014 G, 106 K, H"]),
        5: (30.6, [0.799, 0.115, -0.537, 0.617, -0.241, 0.0326], [-0.00603, 0.00409, 0.000351, -0.0000978],
            ["1014 G, 5 × 106 K, H"])}
    for fig, box, xa, ya, T in (
            (4, (77.69, 273.71, 70.71, 270.41), ((77.69, 1e-4), (273.71, 1e3)), ((143.38, 1.0), (241.25, .1)), 1e6),
            (5, (74.0, 273.71, 376.95, 576.65), ((74.0, 1e-4), (273.71, 1e4)), ((407.61, 10.), (499.6, 1.)), 5e6)):
        P = Panel(VA, 12, box, xa, ya)
        cap = caption_after(VA, "{tb10t10.eps}" if fig == 4 else "{tb10t50.eps}")
        if fig == 5:
            cap = cap + caption_after(VA, "{tb10t10.eps}")
        for k, dash, desc in (("nv", SHORT, "short-dashed: no vacuum polarisation"),
                              ("noconv", DOT, "dotted: no mode conversion"),
                              ("partial", None, "solid: partial mode conversion"),
                              ("complete", LONG, "long-dashed: complete mode conversion")):
            data = dict(dash=dash, sort_pieces=True, minpts=3, minspan=12)
            notes = []
            if fig == 5:
                notes.append("the figure's inset reads 'T = 5x10^14 G', a typo; the caption gives T_eff = 5e6 K")
            if k == "partial":
                pts = P.curve(**data)[0]
                tau, Tm = P.X(pts[:, 0]), P.Y(pts[:, 1])
                tmid, a, b, _ = fits[fig]
                m = (tau >= 1e-3) & (tau <= 2e4)
                d = np.log10(tau[m] / tmid)
                hi = np.polyval(a[::-1], d)
                lo = np.polyval((a[:2] + b)[::-1], d)
                res = np.log10(Tm[m]) - np.where(tau[m] > tmid, hi, lo)
                msg = (f"check against the paper's Table 1 / Eq. (48) fit for this model (1e-3 < tau): "
                       f"rms {np.sqrt(np.mean(res**2)):.4f} dex, max {np.abs(res).max():.4f} dex, N = {m.sum()}")
                notes.append(msg)
                print(f"vA&L fig{fig}: {msg}")
            emit(f"{VA}_fig{fig}_B1e14_T{T:.0e}_Tprof_{k}".replace("e+0", "e"), P, data, fig=f"Figure {fig}",
                 caption=cap, extra_quotes=g + n, params=f"B = 1e14 G, T_eff = {T:g} K, {base}", style=desc,
                 xdef="Thomson optical depth tau", ydef="temperature T [1e6 K]", notes=notes)

    # Beaming, B = 1e14 panel of Figure 15.
    P = Panel(VA, 18, (81.27, 177.54, 459.88, 559.73), ((85.65, 0), (163.4, 80)), ((463.07, 1.), (559.73, 1e-3)),
              xlog=False, xstep=5)
    cap = caption_block(tex, "The specific intensity from a local patch of NS as function")
    cols = {"0.1": (None, red), "0.5": (DOT, grn), "1.0": (SHORT, blu)}
    for Ek, (dash, color) in cols.items():
        for tag, w, desc in (("vac", 0.553, "heavy line: includes vacuum polarisation"),
                             ("nv", 0.138, "light line: neglects vacuum polarisation")):
            emit(f"{VA}_fig15_B1e14_beam_E{Ek}keV_{tag}", P, dict(dash=dash, color=color, wpt=w, sort_pieces=True),
                 fig="Figure 15, lower left panel", caption=cap, extra_quotes=g + n,
                 params=f"B = 1e14 G, T_eff = 1e6 K, E = {Ek} keV, {base}", style=desc,
                 xdef="emission angle theta_em from the surface normal [deg]",
                 ydef="intensity, arbitrary units (axis: 'Observed Flux (arbitrary units)'; caption: specific "
                      "intensity); only ratios within one energy, or between curves of this panel, are usable",
                 notes=["the mode-conversion treatment of the 'vacuum polarisation' curves is not stated in the "
                        "caption; the text's standard is partial conversion",
                        "whether a cos(theta) projection factor is included is not stated"])


def caption_block(name, needle):
    L = raw_lines(name)
    hits = [i for i, l in enumerate(L) if needle.encode() in l]
    assert len(hits) == 1, (needle, hits)
    i = hits[0]
    while b"\\caption" not in L[i]:
        i -= 1
    j = hits[0] + 1
    while not (b"\\label" in L[j] or b"\\end{figure" in L[j]):
        j += 1
    end = j + 1 if not L[j].lstrip().startswith((b"\\label", b"\\end")) else j
    return [l for l in L[i:end] if l.strip()]


# ---------------------------------------------------------------- Suleimanov, Potekhin & Werner 2009
def su():
    tex = SU + ".tex"
    g = quote_lines(tex, "In all calculations below we use", 2)
    E = "photon energy [keV] (not stated to be redshifted)"
    H = "Eddington flux H_E [erg cm^-2 s^-1 keV^-1]; F_E = 4 pi H_E"
    blu, red, mag, blk = (0, 0, 100), (100, 0, 0), (100, 0, 100), (0, 0, 0)
    cap5 = caption_block(tex, "Emergent spectra and temperature structures of fully ionized hydrogen")
    top = Panel(SU, 5, (92.99, 271.27, 46.02, 174.04), ((92.99, .1), (247.97, 10)), ((65.21, 1e21), (145.89, 1e19)))
    bot = Panel(SU, 5, (92.99, 271.27, 210.6, 338.62), ((110.14, 1e-4), (266.2, 1e6)), ((210.6, 16.), (338.62, 0.)),
                ylog=False, ystep=1)
    conv = ("the caption says only 'with vacuum polarization': the mode-conversion treatment of this curve is "
            "not stated for this figure")
    for tag, color, desc, params, notes in (
            ("B5e14_vac", blu, "blue solid: with vacuum polarisation", "B = 5e14 G", [conv]),
            ("B5e14_nv", blk, "black dashed: without vacuum polarisation", "B = 5e14 G", []),
            ("B0", mag, "magenta dash-dotted: no magnetic field", "B = 0", []),
            ("bb", red, "red dotted: blackbody T = 5e6 K (control curve)", "blackbody", [])):
        p = f"{params}, T_eff = 5e6 K, log g = 14.3, fully ionised H, field inclination not stated in the caption"
        emit(f"{SU}_fig5_{tag}", top, dict(color=color), fig="Figure 5, upper panel", caption=cap5,
             extra_quotes=g, params=p, style=desc, xdef=E, ydef=H, notes=notes, integral=("H", 5e6))
        if tag != "bb":
            emit(f"{SU}_fig5_{tag}_Tprof", bot, dict(color=color), fig="Figure 5, lower panel", caption=cap5,
                 extra_quotes=g, params=p, style=desc, xdef="column density m [g cm^-2]",
                 ydef="temperature T [1e6 K]", notes=notes)
    P = Panel(SU, 6, (359.79, 538.14, 36.64, 160.82), ((424.1, .1), (491.26, 1.)), ((48.21, 1e19), (125.37, 1e17)))
    cap7 = caption_block(tex, "Emergent spectra of the thin fully ionized hydrogen")
    emit(f"{SU}_fig7_B1e14_semiinf_nv", P, dict(color=blk, wpt=0.676), fig="Figure 7", caption=cap7,
         extra_quotes=g, params="B = 1e14 G, T_eff = 1e6 K, log g = 14.3, fully ionised H, semi-infinite, "
         "no vacuum polarisation, field inclination not stated", style="black dashed: semi-infinite atmosphere",
         xdef=E, ydef=H, integral=("H", 1e6))


# ---------------------------------------------------------------- Heinke et al. 2006 (field free)
def heinke():
    P = Panel(HE, 12, (136.43, 294.37, 311.31, 475.73), ((136.43, 11.0), (294.37, 12.0)),
              ((311.31, -26.0), (452.13, -29.0)), xlog=False, ylog=False, xstep=0.1, ystep=0.2)
    cap = caption_after(HE, "f6.eps")
    q = quote_lines(HE + ".tex", "We see that the flux distribution steepens", 2)
    subs = []
    for p in P.paths:
        for s in p["sub"]:
            if (len(s) > 30 and s[:, 0].min() > 136 and s[:, 0].max() < 295
                    and s[:, 1].min() > 311 and s[:, 1].max() < 476):
                subs.append((s, p["wpt"]))
    assert len(subs) == 6, f"expected six curves in Heinke B2(a), got {len(subs)}"
    subs.sort(key=lambda t: -t[0][:, 0].max())  # steeper (ends at lower nu/T) = hotter
    for logT, (s, w) in zip((5.9, 6.0, 6.1, 6.2, 6.3, 6.4), subs):
        if logT not in (5.9, 6.2, 6.4):
            continue
        x = s[:, 0]
        assert np.all(np.diff(x) > -0.06)
        keep = np.r_[True, np.diff(x) > 0]
        pts = s[keep]
        lx, ly = P.X(pts[:, 0]), P.Y(pts[:, 1])

        class Log10:  # the axes are linear in log10 quantities; write the quantities themselves
            def __init__(self, ax):
                self.ax, self.a, self.log, self.resid = ax, ax.a, True, ax.resid

            def __call__(self, pt):
                return 10 ** self.ax(pt)

            def describe(self, name):
                return self.ax.describe(name) + " (axis is log10 of the column)"

        Q = object.__new__(Panel)
        Q.key, Q.page, Q.box, Q.X, Q.Y = HE, 12, P.box, Log10(P.X), Log10(P.Y)
        nu = 10**lx
        T = 10**logT
        x_bb = 6.62607015e-27 * nu / 1.380649e-16
        bb = np.pi * 2 * 6.62607015e-27 * nu**2 / 2.99792458e10**2 / np.expm1(x_bb)  # pi B_nu / (nu T^2), nu given as nu/T
        note = (f"F_nu normalisation (flux vs Eddington flux, per Hz) is not stated near the figure; for comparison "
                f"pi*B_nu/(nu T^2) gives atmosphere/blackbody = {10**ly[0] / bb[0]:.3g} at the first point "
                f"and {10**ly[-1] / bb[-1]:.3g} at the last")
        print(f"Heinke logT={logT}: {note}")
        emit(f"{HE}_figB2a_logT{logT}", Q, (pts, w, 0), fig="Figure B2(a)", caption=cap, extra_quotes=q,
             params=f"B = 0, hydrogen (NSATMOS), log T_eff = {logT}, log g = 14.4",
             style="solid black; six curves log T = 5.9..6.4, identified by the two printed labels (5.9 rightmost, "
                   "6.4 leftmost) and monotonic ordering",
             xdef="nu / T_eff [Hz K^-1]", ydef="F_nu / (nu T_eff^2), cgs as plotted", notes=[note])


def planck_controls():
    """The plotted blackbodies are known exactly: their residual measures the whole reading chain."""
    h, c, kB, keV = 6.62607015e-27, 2.99792458e10, 1.380649e-16, 1.602176634e-9
    for name, T, norm in ((f"{HL}_fig11_B1e14_bb", 5e6, np.pi), (f"{HL}_fig12_B5e14_bb", 5e6, np.pi),
                          (f"{SU}_fig5_bb", 5e6, 0.25), (f"{VA}_fig6_B1e14_T1e6_bb", 1e6, np.pi)):
        d = np.array([l.split(",") for l in (OUT / f"{name}.csv").read_text("utf-8", "replace").splitlines()
                      if l[:1].isdigit()], float)
        E, F = d[:, 0], d[:, 1]
        B = norm * 2 * (E * keV)**3 / (h * c)**2 / np.expm1(E * keV / (kB * T)) * keV / h
        res = np.log10(F / B)
        # distance normal to the curve: on steep tails a small x error makes a large y residual
        slope = np.gradient(np.log10(B), np.log10(E))
        nres = res / np.sqrt(1 + slope**2)
        print(f"Planck control {name}: vertical rms {np.sqrt(np.mean(res**2)):.4f} dex, max {np.abs(res).max():.4f}; "
              f"normal-to-curve rms {np.sqrt(np.mean(nres**2)):.4f} dex, max {np.abs(nres).max():.4f}; "
              f"median offset {np.median(res):+.4f} dex")


def overlay(outdir):
    """Draw the extracted vertices (red crosses) over the rendered pages."""
    import subprocess
    from PIL import Image, ImageDraw
    for (key, page), curves in DRAWN.items():
        stem = f"{outdir}/ov_{key.split('_')[0]}_{page}"
        subprocess.run(["pdftoppm", "-r", "200", "-png", "-singlefile", "-f", str(page), "-l", str(page),
                        str(REFS / f"{key}.pdf"), stem], check=True, timeout=55)
        im = Image.open(stem + ".png").convert("RGB")
        d = ImageDraw.Draw(im)
        for pts in curves:
            for x, y in pts * 200 / 72:
                d.line([x - 3, y - 3, x + 3, y + 3], fill=(255, 0, 0), width=1)
                d.line([x - 3, y + 3, x + 3, y - 3], fill=(255, 0, 0), width=1)
        im.save(stem + ".png")


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    for f in OUT.glob("*.csv"):
        if f.name.startswith((HL, VA, SU, HE)):
            f.unlink()
    ho_lai()
    va()
    su()
    heinke()
    print(f"\n{len(CHECKS)} files in {OUT}")
    for name, r, a, b in CHECKS:
        print(f"{name:75s} x {a:10.4g} .. {b:10.4g}  " + ("" if r is None else f"int/sigT^4 = {r:.3f}"))
    planck_controls()
    if "--overlay" in sys.argv:
        overlay(sys.argv[sys.argv.index("--overlay") + 1])
