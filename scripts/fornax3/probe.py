# Lists public and upcoming Hubble and Webb pictures of globular cluster Fornax 3 (NGC 1049), grouped by program, instrument and filter.
import collections, json, os, sys, time
import numpy as np
from astroquery.mast import Observations

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
ra0, dec0 = 39.9508, -34.2572
# Stop after three failed attempts to reach the archive.
for attempt in range(3):
    try:
        obs = Observations.query_region(f"{ra0} {dec0}", radius="0.06 deg")
        break
    except Exception as e:
        print(f"attempt {attempt + 1} failed: {str(e)[:200]}", flush=True)
        if attempt == 2:
            sys.exit("archive not reached after three attempts, stopping")
        time.sleep(20)
obs = obs[np.isin(obs["obs_collection"], ["HST", "JWST", "HLA", "HLSP"])]
print(f"{len(obs)} HST, JWST, HLA and HLSP rows within 3.6 arcmin", flush=True)
cols = ["obs_collection", "obs_id", "proposal_id", "proposal_pi", "target_name", "instrument_name", "filters", "s_ra", "s_dec", "t_min", "t_obs_release", "t_exptime", "calib_level", "intentType", "dataproduct_type", "dataRights", "dataURL", "s_region"]
rows = [{c: (str(o[c]) if c in o.colnames else None) for c in cols} for o in obs]
json.dump(rows, open(os.path.join(out, "rows.json"), "w"), indent=1)
groups = collections.defaultdict(list)
for r in rows:
    if r["dataproduct_type"] == "image" and r["intentType"] == "science":
        groups[(r["obs_collection"], r["proposal_id"], r["instrument_name"], r["calib_level"])].append(r)
for (c, p, ins, lev), rs in sorted(groups.items()):
    fl = collections.defaultdict(float)
    for r in rs:
        fl[r["filters"]] += float(r["t_exptime"]) if r["t_exptime"] not in ("--", "nan", "None") else 0
    d = [3600 * np.hypot((float(r["s_ra"]) - ra0) * np.cos(np.radians(dec0)), float(r["s_dec"]) - dec0) for r in rs]
    print(f"{c} prog {p} {ins} level {lev} n {len(rs)} offset {min(d):.0f}-{max(d):.0f}\" pi {rs[0]['proposal_pi'][:20]} target {sorted(set(r['target_name'] for r in rs))[:3]} mjd {sorted(set(r['t_min'][:5] for r in rs))[:4]} rights {set(r['dataRights'] for r in rs)} filters(s) {dict((k, round(v)) for k, v in fl.items())}", flush=True)
