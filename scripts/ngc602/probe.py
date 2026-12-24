# Lists Webb MIRI data of NGC 602 (program 2662) in MAST and saves each combined image's science, error and exposure planes in a compact file.
import json, os, sys, urllib.parse, urllib.request
import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from astroquery.mast import Observations

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
cols = ["obs_id", "proposal_id", "proposal_pi", "target_name", "instrument_name", "filters", "s_ra", "s_dec", "t_min", "t_max", "t_exptime", "t_obs_release", "em_min", "em_max", "calib_level", "dataproduct_type", "intentType", "dataRights", "obs_title", "dataURL"]
obs = Observations.query_criteria(obs_collection="JWST", proposal_id="2662")
rows = [{c: (str(o[c]) if c in o.colnames else None) for c in cols} for o in obs]
rows = [r for r in rows if "MIRI" in r["instrument_name"]]
json.dump(rows, open(os.path.join(out, "rows.json"), "w"), indent=1)
for r in sorted(rows, key=lambda r: (r["calib_level"], r["filters"])):
    d = [Time(float(r[k]), format="mjd").iso[:16] if r[k] not in ("--", "None", "nan") else r[k] for k in ("t_min", "t_max", "t_obs_release")]
    print(r["calib_level"], r["target_name"], r["proposal_pi"], r["instrument_name"], r["filters"], r["obs_id"], "exp", r["t_exptime"], "start", d[0], "end", d[1], "released", d[2], r["dataRights"], r["s_ra"], r["s_dec"], r["em_min"], r["em_max"], r["dataURL"], flush=True)
for r in rows:
    u = r["dataURL"]
    if r["calib_level"] != "3" or r["dataproduct_type"] != "image" or not u.endswith("_i2d.fits"):
        continue
    p = "tmp.fits"
    urllib.request.urlretrieve("https://mast.stsci.edu/api/v0.1/Download/file?uri=" + urllib.parse.quote(u, safe=":/"), p)
    with fits.open(p) as h:
        s = h["SCI"]
        print(os.path.basename(u), os.path.getsize(p) // 10**6, "MB", s.data.shape, "CAL_VER", h[0].header.get("CAL_VER"), "CRDS", h[0].header.get("CRDS_CTX"), "DATE", h[0].header.get("DATE"), "BKGSUB", h[0].header.get("BKGSUB"), "S_BKDSUB", h[0].header.get("S_BKDSUB"), "S_SKYMAT", h[0].header.get("S_SKYMAT"), "NEXP", len(h["HDRTAB"].data) if "HDRTAB" in h else None, flush=True)
        np.savez_compressed(os.path.join(out, r["filters"].replace(";", "-") + "-" + r["obs_id"] + ".npz"), sci=s.data.astype(np.float32), err=h["ERR"].data.astype(np.float16), wht=h["WHT"].data.astype(np.float16), header=s.header.tostring(), primary=h[0].header.tostring())
    os.remove(p)
