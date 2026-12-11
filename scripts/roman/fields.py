# Lists every public Roman skycell stack (level 3 and 4) in one filter as compact rows; writes OUT/rows-FILTER.json.
import json, os, sys
import numpy as np
from astroquery.mast import MastMissions

OUT, F = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
COLS = ["program", "program_title", "ra", "dec", "exposure_start_time", "skycell_name"]
m = MastMissions(mission="roman")
rows, off = [], 0
while True:
    try:
        t = m.query_criteria(optical_element=F, productLevel="3, 4", dataset_category="skycell", select_cols=COLS, limit=5000, offset=off)
    except Exception as e:
        print(F, "query failed at offset", off, ":", e, flush=True)
        break
    for r in t:
        rows.append([None if np.ma.is_masked(r[c]) else str(r[c]) for c in COLS])
    print(F, "offset", off, "rows", len(t), flush=True)
    if len(t) < 5000:
        break
    off += 5000
json.dump({"cols": COLS, "rows": rows}, open(os.path.join(OUT, f"rows-{F}.json"), "w"))
print(F, "total", len(rows), flush=True)
