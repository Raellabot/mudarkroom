# Detector footprints (level 2) of program 1006 near one LMC position, to pick the fewest visits that close the gaps between detectors; writes OUT/.
import json, os, sys
import numpy as np
from astroquery.mast import MastMissions

OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)
m = MastMissions(mission="roman")
cols = m.get_column_list()
print([str(c) for c in cols["name"]], flush=True)
COLS = ["dataset_category", "productLevel", "fileSetName", "detector", "optical_element", "exposure_start_time", "s_region"]
COLS = [c for c in COLS if c in set(cols["name"])]
got = {}
for f in ["F062", "F213"]:
    for lev in ["2", "2, 3, 4"]:
        try:
            t = m.query_criteria(program="1006", optical_element=f, productLevel=lev, coordinates="79.69 -69.3", radius=20, select_cols=COLS, limit=5000)
        except Exception as e:
            print(f, lev, "failed", repr(e)[:300], flush=True)
            continue
        rows = [{c: str(r[c]) for c in t.colnames} for r in t if str(r["dataset_category"]) != "skycell"]
        print(f, lev, len(t), "rows,", len(rows), "not skycell;", rows[:2], flush=True)
        if rows:
            got[f] = rows
            break
json.dump(got, open(os.path.join(OUT, "rows.json"), "w"))
