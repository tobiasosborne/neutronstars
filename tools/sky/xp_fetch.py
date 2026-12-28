#!/usr/bin/env python3
"""Fetch XP_CONTINUOUS coefficients for big/sky/xp/targets.txt through the ESA
DataLink service, one connection.  The service sends the correlation matrices
too and runs at about 4 kB/s, 11 s per source (2026-12-29), hence small chunks
and an ordered list: usage xp_fetch.py [list file] [sources per request].  Each chunk keeps only source_id and the four coefficient
arrays, gzipped, with the request list and sha256 in manifest.jsonl.  Resumable."""
import csv, gzip, hashlib, io, json, pathlib, sys, time, urllib.parse, urllib.request
X = pathlib.Path("/home/tobias/neutronstars/refs/data/big/sky/xp")
KEEP = ["source_id", "bp_n_relevant_bases", "bp_coefficients", "bp_coefficient_errors", "rp_n_relevant_bases", "rp_coefficients", "rp_coefficient_errors"]
csv.field_size_limit(1 << 28)
ids = (X/(sys.argv[1] if len(sys.argv) > 1 else "targets.txt")).read_text().split()
N = int(sys.argv[2]) if len(sys.argv) > 2 else 8
for k in range(0, len(ids), N):
    if (X.parent/"STOP").exists(): raise SystemExit("STOP file")
    part = ids[k:k+N]; tag = hashlib.sha256(",".join(part).encode()).hexdigest()[:16]; out = X/f"xp_{tag}.csv.gz"
    if out.exists(): continue
    q = urllib.parse.urlencode({"ID": ",".join("Gaia DR3 "+s for s in part), "RETRIEVAL_TYPE": "XP_CONTINUOUS",
        "DATA_STRUCTURE": "DATAMODEL_GAIA", "FORMAT": "csv", "RELEASE": "Gaia DR3"}).encode()
    for a in range(5):
        try: b = urllib.request.urlopen("https://gea.esac.esa.int/data-server/data", q, timeout=300).read(); break
        except Exception as e: print("retry", a, e, flush=True); time.sleep(10*2**a)
    else: raise SystemExit(f"chunk {k} failed")
    if b[:2] == b"\x1f\x8b": b = gzip.decompress(b)
    rows = list(csv.DictReader(io.StringIO(b.decode())))
    if not rows or not set(KEEP) <= set(rows[0]): raise SystemExit(f"chunk {k}: unexpected answer {b[:400]!r}")
    s = io.StringIO(); w = csv.DictWriter(s, KEEP, extrasaction="ignore"); w.writeheader(); w.writerows(rows)
    data = gzip.compress(s.getvalue().encode(), 6, mtime=0); t = out.with_suffix(".part"); t.write_bytes(data); t.rename(out)
    with open(X/"manifest.jsonl", "a") as f: f.write(json.dumps({"file": out.name, "asked": len(part), "got": len(rows), "sha256": hashlib.sha256(data).hexdigest(), "utc": time.strftime("%FT%TZ", time.gmtime())}) + "\n")
    print(k, len(part), len(rows), len(data), flush=True)
print("FINISHED", flush=True)
