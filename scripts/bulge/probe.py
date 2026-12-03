# Lists Hubble program 17776's observations (Roman bulge field survey): targets, instruments, filters, positions, exposure and release dates.
import collections, json, os, sys
from astroquery.mast import Observations

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
obs = Observations.query_criteria(obs_collection="HST", proposal_id="17776")
print(f"{len(obs)} rows for program 17776", flush=True)
cols = ["obs_id", "target_name", "instrument_name", "filters", "s_ra", "s_dec", "t_min", "t_exptime", "t_obs_release", "calib_level", "dataproduct_type", "intentType", "dataRights", "dataURL"]
rows = [{c: (str(o[c]) if c in o.colnames else None) for c in cols} for o in obs]
json.dump(rows, open(os.path.join(out, "rows.json"), "w"), indent=1)
groups = collections.defaultdict(list)
for r in rows:
    if r["calib_level"] == "3" and r["dataproduct_type"] == "image":
        groups[(r["target_name"], r["instrument_name"])].append(r)
for (t, ins), rs in sorted(groups.items()):
    fl = collections.Counter(r["filters"] for r in rs)
    ra = sum(float(r["s_ra"]) for r in rs) / len(rs)
    de = sum(float(r["s_dec"]) for r in rs) / len(rs)
    rel = sorted(set(r["t_obs_release"][:7] for r in rs))
    print(f"{t:20s} {ins:12s} ra {ra:.4f} dec {de:.4f} n {len(rs):3d} filters {dict(fl)} rights {set(r['dataRights'] for r in rs)} release {rel}", flush=True)
