#!/usr/bin/env python3
"""Fetch the inputs of lane `phot`: HST throughput components, the CALSPEC Vega
spectra, and the papers and standards that ns-phot and ns-display quote.

    python3 -I tools/fetch_phot.py            fetch what is missing, verify all
    python3 -I tools/fetch_phot.py --record   also append new sha256 lines

A file whose sha256 differs from refs/CHECKSUMS is an error, never a warning.
The component list is the optical path of each observing mode, traced through the
STScI graph table 99c1930om_tmg.fits and component table aa621124m_tmc.fits.
"""
import hashlib
import io
import subprocess
import sys
import tarfile
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REFS = ROOT / "refs"
BIG = Path("/home/tobias/neutronstars/refs/data/big")
SUMS = REFS / "CHECKSUMS"
TRDS = "https://ssb.stsci.edu/trds/"
ITU = "https://www.itu.int/dms_pubrec/itu-r/rec/bt/"

COMPONENTS = {
    "ota": ["hst_ota_007"],
    "wfpc2": ["wfpc2_optics_006", "wfpc2_dqepc1_005", "wfpc2_a2d7pc1_004",
              "wfpc2_f170w_006", "wfpc2_f300w_006", "wfpc2_f450w_006", "wfpc2_f606w_006"],
    "acs": ["acs_wfc_im123_004", "acs_f475w_wfc_007", "acs_f606w_wfc_008",
            "acs_wfc_ebe_win12f_005", "acs_wfc_ccd1_031",
            "acs_hrc_m12_006", "acs_hrc_m3_005", "acs_f475w_hrc_007",
            "acs_hrc_win_005", "acs_hrc_ccd_018",
            "acs_f140lp_008", "acs_f140lp_tds_def_010", "acs_sbc_mama_013"],
    "stis": ["stis_cm1_003", "stis_cm2_003", "stis_clm_004", "stis_50_007",
             "stis_f28x50lp_006", "stis_mirvis_008", "stis_nm36_029", "stis_m3_004",
             "stis_k3_004", "stis_dw3_004", "stis_ccd_005",
             "stis_247_006", "stis_f25srf2_008", "stis_mirfuv_007", "stis_nm16_028",
             "stis_dw1_004", "stis_mama1_005",
             "stis_f25qtz_008", "stis_mirnuv_009", "stis_nm26_033", "stis_dw2_004",
             "stis_mama2_005"],
}

FILES = {f"data/hst/{c}_syn.fits": f"{TRDS}comp/{d}/{c}_syn.fits"
         for d, cs in COMPONENTS.items() for c in cs}
FILES |= {
    "data/hst/99c1930om_tmg.fits": TRDS + "mtab/99c1930om_tmg.fits",
    "data/hst/aa621124m_tmc.fits": TRDS + "mtab/aa621124m_tmc.fits",
    "data/calspec/alpha_lyr_stis_012.fits": TRDS + "calspec/alpha_lyr_stis_012.fits",
    "data/calspec/alpha_lyr_stis_003.fits": TRDS + "calspec/alpha_lyr_stis_003.fits",
    "vankerkwijk_kulkarni_2001_rxj1856_photometry.pdf": "https://arxiv.org/pdf/astro-ph/0106265",
    "vankerkwijk_kulkarni_2001_rxj1856_photometry.tex": "https://arxiv.org/e-print/astro-ph/0106265#h2948.tex",
    "itu_bt2100_2025_hdr.pdf": ITU + "R-REC-BT.2100-3-202502-I!!PDF-E.pdf",
    "itu_bt2020_2015_uhdtv.pdf": ITU + "R-REC-BT.2020-2-201510-I!!PDF-E.pdf",
}

# ITU-T H.265 (01/2026) is 734 pages. Only the pages that define the HDR10
# metadata are kept: mastering display colour volume (386, 387), content light
# level (407) and the PQ transfer characteristic of the VUI (453, 458).
H265 = ("https://www.itu.int/rec/dologin_pub.asp?lang=e&id="
        "T-REC-H.265-202601-I!!PDF-E&type=items")
HEADERS = "stsci_trds_headers"
H265_KEY = "itu_h265_2026_hdr_metadata"
H265_PAGES = [386, 387, 407, 453, 458]


def fetch_h265() -> None:
    """The full PDF goes to the shared big-data directory; refs/ keeps the text pages."""
    full = BIG / "itu_h265_2026.pdf"
    if not full.exists():
        BIG.mkdir(parents=True, exist_ok=True)
        req = urllib.request.Request(H265, headers={"User-Agent": "Mozilla/5.0"})
        full.write_bytes(urllib.request.urlopen(req, timeout=300).read())
    out = REFS / f"{H265_KEY}.txt"
    if not out.exists():
        text = b"".join(subprocess.run(["pdftotext", "-layout", "-f", str(p), "-l", str(p), full, "-"],
                                       check=True, capture_output=True).stdout for p in H265_PAGES)
        out.write_bytes(text)


def dump_headers() -> None:
    """Header cards of every FITS file, verbatim, so that truth/ entries can quote them."""
    lines = []
    for rel in sorted(k for k in FILES if k.endswith(".fits")):
        raw, at = (REFS / rel).read_bytes(), 0
        lines.append(f"==== refs/{rel}")
        while True:
            card = raw[at:at + 80].decode("ascii").rstrip()
            at += 80
            if card == "END":
                break
            if card:
                lines.append(card)
    (REFS / f"{HEADERS}.txt").write_text("\n".join(lines) + "\n")


def main() -> int:
    fetch_h265()
    FILES[f"{H265_KEY}.txt"] = H265
    known = dict(reversed(l.split()) for l in SUMS.read_text().splitlines() if l.strip())
    bad = 0
    for rel, url in FILES.items():
        path = REFS / rel
        key = rel
        if not path.exists():
            path.parent.mkdir(parents=True, exist_ok=True)
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            data = urllib.request.urlopen(req, timeout=120).read()
            if path.suffix == ".fits" and not data.startswith(b"SIMPLE"):
                print(f"NOT FITS {url}: starts {data[:40]!r}"); bad += 1; continue
            if path.suffix == ".pdf" and not data.startswith(b"%PDF"):
                print(f"NOT PDF {url}: starts {data[:40]!r}"); bad += 1; continue
            if "#" in url:  # one member of an arXiv source tarball
                with tarfile.open(fileobj=io.BytesIO(data)) as tar:
                    data = tar.extractfile(url.split("#")[1]).read()
            path.write_bytes(data)
            if path.suffix == ".pdf":
                subprocess.run(["pdftotext", "-layout", path, path.with_suffix(".txt")], check=True)
        for p in [path] + ([path.with_suffix(".txt")] if path.suffix == ".pdf" else []):
            k = key if p == path else key[:-4] + ".txt"
            digest = hashlib.sha256(p.read_bytes()).hexdigest()
            if k not in known:
                if "--record" in sys.argv:
                    with SUMS.open("a") as f:
                        f.write(f"{digest}  {k}\n")
                    print(f"recorded {k}")
                else:
                    print(f"NO CHECKSUM {k}"); bad += 1
            elif known[k] != digest:
                print(f"MISMATCH {k}: expected {known[k]}, computed {digest}"); bad += 1
    if not bad and not (REFS / f"{HEADERS}.txt").exists():
        dump_headers()
    print(f"{len(FILES)} files, {bad} problems")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
