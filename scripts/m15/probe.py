# Lists Hubble pictures of globular cluster M15 that cover the planetary nebula Pease 1, grouped by program, instrument and filter.
import collections, json, os, sys
import numpy as np
from astroquery.mast import Observations
from astroquery.simbad import Simbad

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
pos = {}
for name in ["Pease 1", "M15"]:
    try:
        t = Simbad.query_object(name)
        cols = {c.lower(): c for c in t.colnames}
        ra, dec = t[cols.get("ra")][0], t[cols.get("dec")][0]
        pos[name] = [str(ra), str(dec)]
    except Exception as e:
        pos[name] = str(e)
    print(name, pos[name], flush=True)
json.dump(pos, open(os.path.join(out, "positions.json"), "w"), indent=1)
ra0, dec0 = 322.4975, 12.1742
obs = Observations.query_region(f"{ra0} {dec0}", radius="0.05 deg")
obs = obs[(obs["obs_collection"] == "HST") & (obs["dataproduct_type"] == "image")]
print(f"{len(obs)} HST image rows within 3 arcmin", flush=True)
cols = ["obs_id", "proposal_id", "proposal_pi", "target_name", "instrument_name", "filters", "s_ra", "s_dec", "t_min", "t_exptime", "calib_level", "intentType", "dataRights", "dataURL", "s_region"]
rows = [{c: (str(o[c]) if c in o.colnames else None) for c in cols} for o in obs]
json.dump(rows, open(os.path.join(out, "rows.json"), "w"), indent=1)
groups = collections.defaultdict(list)
for r in rows:
    if r["calib_level"] == "3" and r["intentType"] == "science":
        groups[(r["proposal_id"], r["instrument_name"])].append(r)
for (p, ins), rs in sorted(groups.items(), key=lambda kv: -sum(float(r["t_exptime"]) for r in kv[1])):
    fl = collections.defaultdict(float)
    for r in rs:
        fl[r["filters"]] += float(r["t_exptime"])
    d = [3600 * np.hypot((float(r["s_ra"]) - ra0) * np.cos(np.radians(dec0)), float(r["s_dec"]) - dec0) for r in rs]
    yrs = sorted(set(r["t_min"][:5] for r in rs))
    drc = sum(1 for r in rs if r["dataURL"].endswith(("drc.fits", "drz.fits")))
    print(f"prog {p:6s} {ins:12s} n {len(rs):3d} drc/drz {drc:3d} offset {min(d):5.0f}-{max(d):5.0f}\" pi {rs[0]['proposal_pi'][:20]:20s} mjd {yrs[:3]} rights {set(r['dataRights'] for r in rs)} filters(s) {dict((k, round(v)) for k, v in fl.items())}", flush=True)
