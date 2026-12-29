#!/usr/bin/env python3
"""Fetch the public X-ray spectra of RX J1856.5-3754 with their responses.

Chandra LETG/HRC-S: level-2 pha2 (source and background counts per grating
order) and the per-order ARF and RMF from the byobsid tree of the CXC.
XMM-Newton EPIC-pn: pipeline (PPS) source spectra, background spectra and ARFs
from the XSA, one tar per product type, and the canned small-window singles plus
doubles redistribution matrices of epochs 1 to 3 from the HEASARC mirror.

Usage: fetch_xray.py [--dest DIR]   Files already present are kept.
Prints one sha256 line per file, in refs/CHECKSUMS format.
"""
import argparse
import hashlib
import re
import sys
import tarfile
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

DEST = Path("/home/tobias/neutronstars/refs/data/big/xray")
CXC = "https://cxc.cfa.harvard.edu/cdaftp/byobsid"
XSA = "https://nxsa.esac.esa.int/nxsa-sl/servlet/data-action-aio"
LETG_HRCS = [113, 3380, 3381, 3382, 3399, 14418, 15293, 21693, 21896, 22282, 22283, 22284]
ORDERS = 8
XMM_PN = ["0106260101", "0165971601", "0165971901", "0165972001", "0165972101",
          "0412600101", "0412600201", "0412600301", "0412601501", "0727760301", "0810840101"]


HEASARC = "https://heasarc.gsfc.nasa.gov/FTP/xmm/data/responses/PN"
PN_RMF = [f"epn_e{e}_sw20_sdY9_v22.0.rmf" for e in (1, 2, 3)]


def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "python-urllib"})
    last = None
    for _ in range(4):
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                return r.read()
        except OSError as err:
            last = err
    raise RuntimeError(f"giving up on {url}: {last}")


def save(url, path):
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        data = get(url)
        tmp = path.with_suffix(path.suffix + ".part")
        tmp.write_bytes(data)
        tmp.rename(path)
    return path


def chandra(obsid, dest):
    base = f"{CXC}/{obsid % 10}/{obsid}/primary/"
    top = get(base).decode()
    jobs = [(base + n, dest / "chandra" / str(obsid) / n)
            for n in sorted(set(re.findall(r'href="([^"]+_pha2\.fits\.gz)"', top)))]
    if len(jobs) != 1:
        raise RuntimeError(f"obsid {obsid}: expected one pha2, found {jobs}")
    resp = get(base + "responses/").decode()
    for n in sorted(set(re.findall(r'href="([^"]+_L[mp](\d)_(?:arf|rmf)2\.fits\.gz)"', resp))):
        if int(n[1]) <= ORDERS:
            jobs.append((base + "responses/" + n[0], dest / "chandra" / str(obsid) / n[0]))
    return jobs


def xmm(obsid, dest):
    out = []
    folder = dest / "xmm" / obsid
    for product in ("SRSPEC", "BGSPEC", "SRCARF"):
        tar = save(f"{XSA}?obsno={obsid}&level=PPS&instname=PN&extension=FTZ&name={product}",
                   folder / f"{product}.tar")
        if not tarfile.is_tarfile(tar):          # a single product comes back bare
            out.append(tar)
            continue
        with tarfile.open(tar) as t:
            for m in t.getmembers():
                name = Path(m.name).name
                if m.isfile() and re.fullmatch(r"[A-Za-z0-9_.]+", name):
                    target = folder / name
                    if not target.exists():
                        target.write_bytes(t.extractfile(m).read())
                    out.append(target)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dest", type=Path, default=DEST)
    dest = ap.parse_args().dest
    files, failed = [], []
    with ThreadPoolExecutor(8) as pool:
        listing = list(pool.map(lambda o: chandra(o, dest), LETG_HRCS))
        futures = [pool.submit(save, u, p) for jobs in listing for u, p in jobs]
        futures += [pool.submit(save, f"{HEASARC}/{n}", dest / "xmm" / "rmf" / n) for n in PN_RMF]
        xmms = [pool.submit(xmm, o, dest) for o in XMM_PN]
        for f in futures:
            try:
                files.append(f.result())
            except RuntimeError as err:
                failed.append(str(err))
        for f in xmms:
            try:
                files.extend(f.result())
            except RuntimeError as err:
                failed.append(str(err))
    for p in sorted(set(files)):
        rel = p.relative_to(dest.parent.parent.parent) if dest == DEST else p.name
        print(f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {rel}")
    for f in failed:
        print("FAILED", f, file=sys.stderr)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
