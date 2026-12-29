"""Vector-path extraction from PDF pages (pdftocairo -svg) and axis calibration."""
import re, subprocess, tempfile, pathlib, math
import xml.etree.ElementTree as ET
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[4]
REFS = ROOT / "refs"
OUT = ROOT / "crates/ns-atm/tests/data/published"
NUM = r"-?(?:\d+\.?\d*|\.\d+)(?:e-?\d+)?"


def _matrix(s):
    if not s:
        return np.eye(3)
    m = re.fullmatch(r"matrix\((.*)\)", s.strip())
    assert m, f"unsupported transform {s!r}"
    a, b, c, d, e, f = [float(v) for v in re.findall(NUM, m.group(1))]
    return np.array([[a, c, e], [b, d, f], [0, 0, 1.0]])


def load(key, page):
    """Stroked paths of one page: list of dicts(sub=[Nx2 arrays], dash, width, color) in pt, y down."""
    with tempfile.TemporaryDirectory() as td:
        svg = pathlib.Path(td) / "p.svg"
        subprocess.run(["pdftocairo", "-svg", "-f", str(page), "-l", str(page),
                        str(REFS / f"{key}.pdf"), str(svg)], check=True, timeout=55)
        root = ET.parse(svg).getroot()
    out = []

    def walk(el, M, indefs):
        tag = el.tag.split("}")[-1]
        if tag in ("defs", "clipPath", "symbol"):
            return
        M = M @ _matrix(el.get("transform"))
        if tag == "path" and el.get("stroke") not in (None, "none"):
            subs, cur, pos = [], [], None
            toks = re.findall(r"[A-Za-z]|" + NUM, el.get("d", ""))
            i = 0
            cmd = None
            while i < len(toks):
                if toks[i].isalpha():
                    cmd = toks[i]; i += 1
                if cmd == "Z":
                    if cur:
                        cur.append(cur[0])
                    continue
                if cmd == "M":
                    if len(cur) > 1:
                        subs.append(cur)
                    cur = [(float(toks[i]), float(toks[i + 1]))]; i += 2; cmd = "L"
                elif cmd == "L":
                    cur.append((float(toks[i]), float(toks[i + 1]))); i += 2
                elif cmd == "C":
                    p0 = np.array(cur[-1])
                    p1, p2, p3 = (np.array([float(toks[i + k]), float(toks[i + k + 1])]) for k in (0, 2, 4))
                    for t in np.linspace(0, 1, 9)[1:]:
                        u = 1 - t
                        cur.append(tuple(u**3 * p0 + 3 * u * u * t * p1 + 3 * u * t * t * p2 + t**3 * p3))
                    i += 6
                else:
                    raise ValueError(f"unsupported path command {cmd}")
            if len(cur) > 1:
                subs.append(cur)
            arr = []
            for s in subs:
                a = np.c_[np.array(s), np.ones(len(s))] @ M.T
                arr.append(a[:, :2])
            out.append(dict(sub=arr, dash=el.get("stroke-dasharray"),
                            wpt=float(el.get("stroke-width", "1")) * math.sqrt(abs(np.linalg.det(M[:2, :2]))),
                            width=float(el.get("stroke-width", "1")), color=el.get("stroke")))
        for ch in el:
            walk(ch, M, indefs)

    walk(root, np.eye(3), False)
    return out


def frames(paths, minsize=80):
    """Plot boxes (x0,x1,y0,y1) from long axis-aligned segments."""
    H, V = [], []
    for p in paths:
        for s in p["sub"]:
            for a, b in zip(s[:-1], s[1:]):
                if abs(a[1] - b[1]) < 0.05 and abs(a[0] - b[0]) > minsize:
                    H.append((min(a[0], b[0]), max(a[0], b[0]), a[1]))
                if abs(a[0] - b[0]) < 0.05 and abs(a[1] - b[1]) > minsize:
                    V.append((min(a[1], b[1]), max(a[1], b[1]), a[0]))
    boxes = []
    for x0, x1, y in H:
        for u0, u1, y2 in H:
            if y2 > y + minsize and abs(u0 - x0) < 0.5 and abs(u1 - x1) < 0.5:
                if any(abs(x - x0) < 0.5 and abs(v0 - y) < 0.5 and abs(v1 - y2) < 0.5 for v0, v1, x in V) and \
                   any(abs(x - x1) < 0.5 and abs(v0 - y) < 0.5 and abs(v1 - y2) < 0.5 for v0, v1, x in V):
                    b = (round(float(x0), 2), round(float(x1), 2), round(float(y), 2), round(float(y2), 2))
                    if b not in boxes:
                        boxes.append(b)
    return sorted(boxes, key=lambda b: (b[2], b[0]))


def ticks(paths, box):
    """Tick marks on the bottom and left frame edges: dict edge->[(pos,length)]."""
    x0, x1, y0, y1 = box
    res = {"bottom": {}, "left": {}, "right": {}, "top": {}}
    for p in paths:
        for s in p["sub"]:
            for a, b in zip(s[:-1], s[1:]):
                dx, dy = abs(a[0] - b[0]), abs(a[1] - b[1])
                if dx < 0.05 and 0.3 < dy < 0.08 * (y1 - y0) and x0 - 0.5 < a[0] < x1 + 0.5:
                    for edge, y in (("bottom", y1), ("top", y0)):
                        if min(abs(a[1] - y), abs(b[1] - y)) < 0.15:
                            k = round(float(a[0]), 2)
                            res[edge][k] = max(res[edge].get(k, 0), float(dy))
                if dy < 0.05 and 0.3 < dx < 0.08 * (x1 - x0) and y0 - 0.5 < a[1] < y1 + 0.5:
                    for edge, x in (("left", x0), ("right", x1)):
                        if min(abs(a[0] - x), abs(b[0] - x)) < 0.15:
                            k = round(float(a[1]), 2)
                            res[edge][k] = max(res[edge].get(k, 0), float(dx))
    return {e: sorted(v.items()) for e, v in res.items()}


class Axis:
    """pt -> value; linear fit of value (or log10 value) against pt on >=3 ticks."""

    def __init__(self, pts, values, log):
        assert len(pts) >= 3 and len(pts) == len(values), (pts, values)
        self.log = log
        p = np.array(pts, float)
        v = np.log10(values) if log else np.array(values, float)
        self.a, self.b = np.polyfit(p, v, 1)
        self.resid = float(np.max(np.abs(self.a * p + self.b - v)))
        span = abs(v.max() - v.min())
        assert self.resid < 0.01 * span, f"bad calibration: resid {self.resid} span {span} {pts} {values}"
        self.n = len(pts)

    def __call__(self, pt):
        v = self.a * np.asarray(pt) + self.b
        return 10**v if self.log else v

    def describe(self, name):
        u = "dex" if self.log else "data units"
        return f"{name}: {self.n} ticks, max residual {self.resid:.2e} {u}; {1/abs(self.a):.2f} pt per {'decade' if self.log else 'unit'}"
