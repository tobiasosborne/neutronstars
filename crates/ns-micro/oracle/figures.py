"""Curves of PC03 Figs. 1, 9, 10, 11 and PP97 Fig. 3 read from their vector graphics.

python3 -I crates/ns-micro/oracle/figures.py > crates/ns-micro/oracle/figures.txt

PC03 = potekhin_chabrier_2003_ff_opacity, PP97 = potekhin_pavlov_1997_photoionization.
Verification targets only. The axes are calibrated on the frames of the panels:
FRAMES lists the PDF coordinates of each frame and its data range. One PDF point is
0.02 to 0.07 in log10, the plotted resolution is 0.01 points.
Fig. 1 plots log10 of the neutral fraction against log10(rho); the other PC03 figures
log10(value) against log10(E/eV); PP97 Fig. 3 log10(sigma/sigma_Thomson) against
log10(E/Ry). Each output line: figure, panel, line style, curve number, x, y.
"""
import hashlib, os, re, subprocess, sys

REFS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../refs")
SHA = {
    "potekhin_chabrier_2003_ff_opacity.pdf": "e7c0d0cf4e7f51e7ebb94a2d50258e3b4929e08224b64abc01158db9b6623f92",
    "potekhin_pavlov_1997_photoionization.pdf": "df2b1fb13b722c4da5b973677184f3e9cb4ffa771e32a5b7a5d9e8720cb2455b",
}
PC03, PP97 = SHA
X = [(127.8, 253.4), (260.7, 386.2), (393.7, 519.2)]
Y = [(179.57, 304.86), (309.20, 434.29), (438.63, 563.93)]
# figure: paper, page, frames (x left, x right, y top, y bottom), x range, value at top and bottom
FRAMES = {
    "fig1": (PC03, 6, [(111.5, 275.0, 70.5, 222.0)], (-4.0, 2.5), (0.0, -3.3)),
    "fig9": (PC03, 13, [(*x, 69.2, 290.8) for x in X], (0.8, 4.0), (5.0, -3.0)),
    "fig10": (PC03, 13, [(*x, 375.5, 597.0) for x in X], (1.4, 4.0), (6.5, -6.0)),
    "fig11": (PC03, 14, [(*x, 69.2, 290.8) for x in X], (0.8, 4.2), (4.0, -4.5)),
    "pp97": (PP97, 14, [(142.89, 276.66, *y) for y in Y], (0.9, 2.8), (7.0, -2.0)),
}


def style(dash):
    n = [float(x) for x in dash.split()] if dash else []
    return "solid" if not n else "dotdash" if len(n) == 4 else "dashed" if n[0] > n[1] else "dotted"


def paths(pdf, page):
    svg = subprocess.run(["pdftocairo", "-svg", "-f", str(page), "-l", str(page), pdf, "-"], check=True, capture_output=True, text=True).stdout
    for m in re.finditer(r"<path ([^>]*?)/>", svg, re.S):
        a = m.group(1)
        d = re.search(r'\bd="([^"]*)"', a)
        if not d or "stroke-width" not in a:
            continue
        t = re.search(r'transform="matrix\(([^)]*)\)"', a)
        q = [float(x) for x in re.split("[ ,]+", t.group(1).strip())] if t else [1, 0, 0, 1, 0, 0]
        dash = re.search(r'dasharray="([^"]*)"', a)
        subs = []
        for c, s in re.findall(r"([MLCZHV])([^MLCZHV]*)", d.group(1)):
            n = [float(x) for x in s.split()]
            if c == "M":
                subs.append([(n[0], n[1])])
            elif c == "L":
                subs[-1] += list(zip(n[::2], n[1::2]))
        for c in subs:
            yield style(dash and dash.group(1)), [(q[0] * x + q[2] * y + q[4], q[1] * x + q[3] * y + q[5]) for x, y in c]


def main():
    for name, sha in SHA.items():
        got = hashlib.sha256(open(os.path.join(REFS, name), "rb").read()).hexdigest()
        assert got == sha, f"{name}: sha256 {got}, expected {sha}"
    for fig, (pdf, page, frames, xr, yr) in FRAMES.items():
        all_paths = list(paths(os.path.join(REFS, pdf), page))
        for k, (x0, x1, top, bottom) in enumerate(frames):
            curves = []
            for line, c in all_paths:
                xs, ys = [p[0] for p in c], [p[1] for p in c]
                inside = min(xs) > x0 - 0.2 and max(xs) < x1 + 0.2 and min(ys) > top - 0.2 and max(ys) < bottom + 0.2
                if inside and len(c) >= 9 and max(xs) - min(xs) >= 15:  # neither ticks nor letters
                    f = lambda v, a, b, r: r[0] + (v - a) / (b - a) * (r[1] - r[0])
                    curves.append((line, [(f(x, x0, x1, xr), f(y, top, bottom, yr)) for x, y in c]))
            joined = True  # the plotting program cuts long curves
            while joined:
                joined = False
                for i, j in ((i, j) for i in range(len(curves)) for j in range(len(curves)) if i != j):
                    (si, a), (sj, b) = curves[i], curves[j]
                    if si == sj and abs(a[-1][0] - b[0][0]) < 2e-3 and abs(a[-1][1] - b[0][1]) < 2e-2:
                        curves[i] = (si, a + b[1:])
                        del curves[j]
                        joined = True
                        break
            for n, (line, c) in enumerate(curves):
                for x, y in c:
                    print(fig, k, line, n, f"{x:.4f}", f"{y:.3f}")


if __name__ == "__main__":
    sys.exit(main())
