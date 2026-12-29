#!/usr/bin/env python3
"""Bulk XP_CONTINUOUS files, those holding most HST calibrators first.
Same discipline as bulk_fetch.py: MD5 against the archive list, reduce, sha256,
manifest, delete.  One connection.  usage: xp_bulk.py <n files>"""
import collections, csv, hashlib, json, pathlib, subprocess, sys, time
ROOT = pathlib.Path("/home/tobias/neutronstars/refs/data/big/sky"); X = ROOT/"xp"
BASE = "http://cdn.gea.esac.esa.int/Gaia/gdr3/Spectroscopy/xp_continuous_mean_spectrum/"
BIN = pathlib.Path(__file__).resolve().parents[2]/"target/release/xp_ingest"
dig = lambda p, a: hashlib.file_digest(open(p, "rb"), a).hexdigest()
subprocess.run(["curl", "-sSf", "-o", X/"_MD5SUM.txt", BASE+"_MD5SUM.txt"], check=True)
files = {}
for l in open(X/"_MD5SUM.txt"):
    m, n = l.split(); 
    if n.startswith("Xp"): a, b = n.split("_")[1].split(".")[0].split("-"); files[n] = (int(a), int(b), m)
cnt = collections.Counter()
for r in csv.DictReader(open(X/"calib.csv")):
    p = int(r["source_id"]) >> 43
    cnt[next(n for n, (a, b, _) in files.items() if a <= p <= b)] += 2 if r["set"] == "calspec" else 1
done = {json.loads(l)["file"] for l in open(X/"bulk.jsonl")} if (X/"bulk.jsonl").exists() else set()
binary = ROOT/"tmp/xp_ingest"; binary.write_bytes(BIN.read_bytes()); binary.chmod(0o755)
for n, c in cnt.most_common(int(sys.argv[1])):
    if n in done: continue
    if (ROOT/"STOP").exists(): break
    gz = ROOT/"tmp"/n; out = X/n.replace(".csv.gz", ".xp"); t = time.time()
    for k in range(5):
        r = subprocess.run(["curl", "-sSf", "--speed-limit", "50000", "--speed-time", "60", "-C", "-", "-o", gz, BASE+n], capture_output=True, text=True)
        if r.returncode == 0:
            if dig(gz, "md5") == files[n][2]: break
            gz.unlink()
        print(n, "attempt", k, r.returncode, r.stderr.strip(), flush=True); time.sleep(10*2**k)
    else: raise SystemExit(f"{n}: gave up")
    r = subprocess.run(["nice", "-n", "10", binary, gz, out], capture_output=True, text=True)
    if r.returncode: raise SystemExit(f"{n}: {r.stderr[-500:]}")
    rec = {"file": n, "md5": files[n][2], "calibrators": c, **json.loads(r.stdout), "bytes": out.stat().st_size, "sha256": dig(out, "sha256")}
    open(X/"bulk.jsonl", "a").write(json.dumps(rec) + "\n"); gz.unlink()
    print(n, rec["rows"], "rows", c, "calibrators", round(time.time()-t, 1), "s", flush=True)
print("FINISHED", flush=True)
