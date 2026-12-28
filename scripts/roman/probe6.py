# Detector footprints (level 2) of small programs, to find where dithered visits close the gaps between detectors; writes OUT/.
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
for prog, f in [("1062", "F158"), ("1049", "F062"), ("1049", "F158"), ("1095", "F106"), ("1095", "F158")]:
    try:
        t = m.query_criteria(program=prog, optical_element=f, productLevel="2", select_cols=COLS, limit=5000)
    except Exception as e:
        print(prog, f, "failed", repr(e)[:300], flush=True)
        continue
    rows = [{c: str(r[c]) for c in t.colnames} for r in t if str(r["dataset_category"]) != "skycell"]
    print(prog, f, len(t), "rows,", len(rows), "detector rows", flush=True)
    got[f"{prog}|{f}"] = rows
json.dump(got, open(os.path.join(OUT, "rows.json"), "w"))
