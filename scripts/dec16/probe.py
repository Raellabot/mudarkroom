# Lists Hubble data for the Coalsack frEGGs (program 15208) and ESO 480-G11 / SN 2023ono (program 17410), with preview pictures.
import collections, json, os, sys, urllib.request
import numpy as np
from astroquery.mast import Observations

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
cols = ["obs_id", "proposal_id", "proposal_pi", "target_name", "instrument_name", "filters", "s_ra", "s_dec", "t_min", "t_exptime", "calib_level", "intentType", "dataRights", "dataURL", "jpegURL"]
def rows_of(obs):
    return [{c: (str(o[c]) if c in o.colnames else None) for c in cols} for o in obs]
def report(name, rows):
    g = collections.defaultdict(list)
    for r in rows:
        if r["calib_level"] == "3":
            g[(r["target_name"], r["proposal_id"], r["instrument_name"])].append(r)
    for k, rs in sorted(g.items()):
        fl = collections.defaultdict(float)
        for r in rs:
            fl[r["filters"]] += float(r["t_exptime"])
        print(f"{name}: target {k[0]:28s} prog {k[1]} {k[2]:12s} ra {float(rs[0]['s_ra']):.5f} dec {float(rs[0]['s_dec']):.5f} mjd {sorted(set(r['t_min'][:5] for r in rs))} rights {set(r['dataRights'] for r in rs)} filters {dict((a, round(b)) for a, b in fl.items())}", flush=True)
    return g
# frEGGs: whole program 15208
obs = Observations.query_criteria(proposal_id="15208", obs_collection="HST")
fr = rows_of(obs)
json.dump(fr, open(os.path.join(out, "freggs-rows.json"), "w"), indent=1)
g = report("freggs", fr)
os.makedirs(os.path.join(out, "freggs-previews"), exist_ok=True)
for k, rs in g.items():
    for r in rs:
        u = r["jpegURL"] or ""
        if u.startswith("mast:"):
            u = "https://mast.stsci.edu/api/v0.1/Download/file?uri=" + u
        if not u.startswith("http"):
            continue
        fn = os.path.join(out, "freggs-previews", r["obs_id"] + ".jpg")
        try:
            urllib.request.urlretrieve(u, fn)
        except Exception as e:
            print("preview failed", r["obs_id"], e)
# SN 2023ono in ESO 480-G11
ra0, dec0 = 43.6076667, -22.5026194
obs = Observations.query_region(f"{ra0} {dec0}", radius="0.05 deg")
obs = obs[(obs["obs_collection"] == "HST") & (obs["dataproduct_type"] == "image")]
sn = rows_of(obs)
json.dump(sn, open(os.path.join(out, "eso480-rows.json"), "w"), indent=1)
g2 = report("eso480", sn)
os.makedirs(os.path.join(out, "eso480-previews"), exist_ok=True)
for k, rs in g2.items():
    for r in rs:
        u = r["jpegURL"] or ""
        if u.startswith("mast:"):
            u = "https://mast.stsci.edu/api/v0.1/Download/file?uri=" + u
        if not u.startswith("http") or "drc" not in r["dataURL"] and "drz" not in r["dataURL"]:
            continue
        try:
            urllib.request.urlretrieve(u, os.path.join(out, "eso480-previews", r["obs_id"] + ".jpg"))
        except Exception as e:
            print("preview failed", r["obs_id"], e)
