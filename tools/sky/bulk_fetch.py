#!/usr/bin/env python3
"""Stream the whole of gaiadr3.gaia_source through our own parser.

For each of the 3386 bulk files: download from the ESA bulk CDN, compare its MD5
with the archive's _MD5SUM.txt, reduce it with `gaia_ingest` to 72-byte
records under big/sky/raw/, append one JSON line to big/sky/raw/manifest.jsonl
(archive md5, row counts, sha256 of our file), delete the download.  Files
already in the manifest are skipped, so the script can be stopped (touch
big/sky/STOP) and restarted at any time.  At most `connections` at a time.

usage: python3 -I tools/sky/bulk_fetch.py [connections=2] [max_files]
Twice as many niced parsers as connections: parsing takes longer than the download.
"""
import concurrent.futures as cf, hashlib, json, pathlib, subprocess, sys, threading, time

ROOT = pathlib.Path("/home/tobias/neutronstars/refs/data/big/sky")
BASE = "http://cdn.gea.esac.esa.int/Gaia/gdr3/gaia_source/"
INGEST = pathlib.Path(__file__).resolve().parents[2] / "target/release/gaia_ingest"
RAW, TMP, MAN = ROOT / "raw", ROOT / "tmp", ROOT / "raw/manifest.jsonl"
lock = threading.Lock()
waiting = threading.Semaphore(8)

def digest(path, algo):
    with open(path, "rb") as f: return hashlib.file_digest(f, algo).hexdigest()

def fetch(name, md5):
    """Download; the semaphore bounds the files waiting to be parsed."""
    waiting.acquire()
    if (ROOT / "STOP").exists(): return False
    gz = TMP / name
    for attempt in range(6):
        r = subprocess.run(["curl", "-sSf", "--connect-timeout", "20", "--speed-limit", "100000",
                            "--speed-time", "60", "-o", gz, BASE + name], capture_output=True, text=True)
        if r.returncode == 0 and digest(gz, "md5") == md5: return True
        print(f"{name}: attempt {attempt}: curl {r.returncode} {r.stderr.strip()} or md5 mismatch", flush=True)
        time.sleep(15 * 2**attempt)
    raise RuntimeError(f"{name}: giving up after 6 attempts")

def ingest(name, md5, binary, got):
    try:
        if not got.result(): return None
        gz, out = TMP / name, RAW / name.replace(".csv.gz", ".raw")
        return reduce(name, md5, binary, gz, out)
    finally: waiting.release()

def reduce(name, md5, binary, gz, out):
    r = subprocess.run(["nice", "-n", "10", binary, gz, out], capture_output=True, text=True)
    if r.returncode: raise RuntimeError(f"{name}: ingest failed: {r.stderr[-800:]}")
    rec = {"file": name, "md5": md5, **json.loads(r.stdout), "bytes": out.stat().st_size, "sha256": digest(out, "sha256")}
    if rec["bytes"] != 72 * rec["rows"]: raise RuntimeError(f"{name}: size {rec}")
    with lock, open(MAN, "a") as f: f.write(json.dumps(rec) + "\n")
    gz.unlink()
    return rec

def main():
    RAW.mkdir(exist_ok=True); TMP.mkdir(exist_ok=True)
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    binary = TMP / "gaia_ingest"; binary.write_bytes(INGEST.read_bytes()); binary.chmod(0o755)
    sums = TMP / "_MD5SUM.txt"
    subprocess.run(["curl", "-sSf", "-o", sums, BASE + "_MD5SUM.txt"], check=True)
    files = [l.split()[::-1] for l in sums.read_text().splitlines() if l.strip()]
    files = [(n, m) for n, m in files if n.startswith("GaiaSource_")]
    if len(files) != 3386: raise RuntimeError(f"{len(files)} files listed, expected 3386")
    done = {json.loads(l)["file"] for l in open(MAN)} if MAN.exists() else set()
    todo = [f for f in files if f[0] not in done]
    if len(sys.argv) > 2: todo = todo[:int(sys.argv[2])]
    t0, rows, bad = time.time(), 0, 0
    with cf.ThreadPoolExecutor(workers) as net, cf.ThreadPoolExecutor(2 * workers) as cpu:
        futs = [cpu.submit(ingest, n, m, binary, net.submit(fetch, n, m)) for n, m in todo]
        for i, fu in enumerate(cf.as_completed(futs), 1):
            try: rec = fu.result()
            except Exception as e: bad += 1; print("FAILED", e, flush=True); continue
            if rec is None: continue
            rows += rec["rows"]
            if i % 10 == 0: print(f"{time.strftime('%H:%M:%S')} {len(done)+i}/{len(files)} rows+{rows} "
                f"{(time.time()-t0)/i:.2f} s/file eta {(len(todo)-i)*(time.time()-t0)/i/3600:.2f} h bad {bad}", flush=True)
    print("FINISHED", rows, "rows this run,", bad, "failed", flush=True)

if __name__ == "__main__": main()
