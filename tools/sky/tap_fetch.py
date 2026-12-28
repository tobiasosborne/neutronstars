#!/usr/bin/env python3
"""Resumable asynchronous TAP fetcher for the ESA Gaia archive.

Each named query below is one async job.  The query text, job id, row count
and sha256 of the result go to <out>/<name>.job.json, and the result (gzipped
CSV as served) to <out>/<name>.csv.  A query whose result and sidecar already
agree is skipped.  One job at a time, polling with backoff: be polite.

usage: python3 -I tools/sky/tap_fetch.py [name ...]
"""
import hashlib, json, pathlib, sys, time, urllib.parse, urllib.request, urllib.error

TAP = "https://gea.esac.esa.int/tap-server/tap/async"
OUT = pathlib.Path("/home/tobias/neutronstars/refs/data/big/sky/tier0")

GAIA_COLS = ("source_id, ra, dec, parallax, parallax_error, pmra, pmdec, ruwe, "
    "phot_g_mean_flux, phot_bp_mean_flux, phot_rp_mean_flux, "
    "phot_bp_mean_flux_error, phot_rp_mean_flux_error, "
    "phot_bp_rp_excess_factor, nu_eff_used_in_astrometry, pseudocolour, radial_velocity, "
    "astrometric_params_solved, has_xp_continuous, has_xp_sampled, duplicated_source, "
    "in_qso_candidates, in_galaxy_candidates, phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag")

# The anonymous async service truncates silently at 50 000 rows, so every query
# is cut into chunks that stay below it and `run` rejects a result that reaches it.
HIP = [(0, 40000), (40000, 80000), (80000, 200000)]
MAG = [(-9, 6.5), (6.5, 7.2), (7.2, 7.6), (7.6, 7.9), (7.9, 8.15), (8.15, 8.35), (8.35, 8.5)]
QUERIES = {}
for i, (a, b) in enumerate(HIP):
    QUERIES[f"hip2_{i}"] = ("SELECT hip, ra_rad, de_rad, plx, e_plx, pm_ra, pm_de, sn, ntr, f2, hp_mag, b_v, v_i "
        f"FROM public.hipparcos_newreduction WHERE hip > {a} AND hip <= {b}")
    QUERIES[f"hip1_{i}"] = ("SELECT hip, vmag, b_v, v_i, hpmag, btmag, vtmag, plx, ccdm, ncomp, sptype, hd "
        f"FROM public.hipparcos WHERE hip > {a} AND hip <= {b}")
    QUERIES[f"hipx_{i}"] = ("SELECT original_ext_source_id AS hip, source_id, angular_distance, "
        "number_of_neighbours, xm_flag FROM gaiadr3.hipparcos2_best_neighbour "
        f"WHERE original_ext_source_id > {a} AND original_ext_source_id <= {b}")
for i, (a, b) in enumerate(MAG):
    QUERIES[f"gaia_bright_{i}"] = (f"SELECT {GAIA_COLS} FROM gaiadr3.gaia_source "
        f"WHERE phot_g_mean_mag >= {a} AND phot_g_mean_mag < {b}")
QUERIES["gaia_near"] = f"SELECT {GAIA_COLS} FROM gaiadr3.gaia_source WHERE parallax > 50"

class NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, *a, **k): return None

def submit(q):
    data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
                                   "PHASE": "RUN", "QUERY": q}).encode()
    try:
        r = urllib.request.build_opener(NoRedirect).open(TAP, data, timeout=60)
        raise RuntimeError(f"expected a redirect to the job, got {r.status}")
    except urllib.error.HTTPError as e:
        if e.code not in (302, 303): raise RuntimeError(f"{e.code}: {e.read()[:500]}") from e
        return e.headers["Location"]

def get(u, timeout=60):
    for k in range(6):
        try: return urllib.request.urlopen(u, timeout=timeout).read()
        except (urllib.error.URLError, TimeoutError) as e:
            err = e; time.sleep(5 * 2**k)
    raise RuntimeError(f"giving up on {u}: {err}")

def run(name):
    q = QUERIES[name]; res = OUT / f"{name}.csv"; side = OUT / f"{name}.job.json"
    if side.exists() and res.exists():
        s = json.loads(side.read_text())
        if s["query"] == q and s["sha256"] == hashlib.sha256(res.read_bytes()).hexdigest():
            print(f"{name}: already complete, {s['rows']} rows"); return
    job = submit(q).replace("http://", "https://"); print(name, job, flush=True)
    wait = 2
    while True:
        phase = get(job + "/phase").decode().strip()
        if phase == "COMPLETED": break
        if phase in ("ERROR", "ABORTED"): raise RuntimeError(f"{name}: {phase} {get(job + '/error')[:800]}")
        time.sleep(wait); wait = min(wait * 1.5, 30)
    body = get(job + "/results/result", timeout=1800)
    if body[:2] == b"\x1f\x8b":
        import gzip; body = gzip.decompress(body)
    rows = body.count(b"\n") - 1
    if rows <= 0 or rows in (2000, 50000, 3000000):
        raise RuntimeError(f"{name}: {rows} rows looks truncated or empty: {body[:300]!r}")
    tmp = res.with_suffix(".part"); tmp.write_bytes(body); tmp.rename(res)
    side.write_text(json.dumps({"name": name, "service": TAP, "job": job, "query": q, "rows": rows,
        "sha256": hashlib.sha256(body).hexdigest(),
        "fetched": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}, indent=1) + "\n")
    print(f"{name}: {rows} rows, {len(body)/1e6:.1f} MB", flush=True)

if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    for n in (sys.argv[1:] or QUERIES): run(n)
