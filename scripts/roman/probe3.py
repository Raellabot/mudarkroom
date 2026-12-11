# Inventory of every public Roman stacked image (level 3 and 4) in MAST, grouped into fields by program and position; writes OUT/.
import json, os, sys
from collections import Counter, defaultdict
import numpy as np
from astroquery.mast import MastMissions

OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)
FILTERS = ["F062", "F087", "F106", "F129", "F146", "F158", "F184", "F213", "GRISM", "PRISM"]
COLS = ["fileSetName", "dataset_category", "productLevel", "optical_element", "program", "program_title", "ra", "dec", "exposure_start_time", "skycell_name"]
KNOWN = {"gum-31": ("1059", 159.49, -58.56), "ngc-1433": ("1089", 55.62, -47.31), "galactic-center": ("1054", 267.0, -28.98), "orion": ("1083", 83.82, -5.39), "ngc-300": ("1089", 13.72, -37.68)}
m = MastMissions(mission="roman")


def log(*a):
    print(*a, flush=True)


rows = []
cats = Counter()
for f in FILTERS:
    off = 0
    while True:
        try:
            t = m.query_criteria(optical_element=f, productLevel="3, 4", select_cols=COLS, limit=5000, offset=off)
        except Exception as e:
            log(f, "query failed at offset", off, ":", e)
            break
        for r in t:
            d = dict((c, (None if np.ma.is_masked(r[c]) else (r[c].item() if hasattr(r[c], "item") else r[c]))) for c in t.colnames if c in COLS)
            cats[(str(d.get("dataset_category")), str(d.get("productLevel")))] += 1
            rows.append(d)
        log(f, "offset", off, "rows", len(t))
        if len(t) < 5000:
            break
        off += 5000
log("all rows", len(rows), "categories", dict(cats))
fields = defaultdict(list)
for d in rows:
    if d.get("ra") is None or d.get("dec") is None:
        continue
    fields[(str(d.get("program")), round(float(d["dec"]) / 0.5) * 0.5, round(float(d["ra"]) * np.cos(np.radians(float(d["dec"]))) / 0.5) * 0.5)].append(d)
out = []
for (prog, _, _), rs in fields.items():
    ra = float(np.median([float(r["ra"]) for r in rs])); dec = float(np.median([float(r["dec"]) for r in rs]))
    sky = [r for r in rs if r.get("dataset_category") == "skycell"]
    known = [k for k, (p, a, b) in KNOWN.items() if p == prog and np.hypot((a - ra) * np.cos(np.radians(dec)), b - dec) < 0.8]
    out.append({"program": prog, "title": Counter(str(r.get("program_title")) for r in rs).most_common(2), "ra": round(ra, 3), "dec": round(dec, 3), "rows": len(rs), "skycells_by_filter": dict(Counter(r["optical_element"] for r in sky)), "distinct_skycells": len({r.get("skycell_name") for r in sky}), "dates": sorted({str(r.get("exposure_start_time"))[:10] for r in rs}), "known": known})
out.sort(key=lambda x: (-len(x["skycells_by_filter"]), -x["rows"]))
for o in out:
    log(json.dumps(o))
log("newest exposure date:", max(str(r.get("exposure_start_time"))[:10] for r in rows))
log("programs:", dict(Counter(str(r.get("program")) for r in rows)))
json.dump(out, open(os.path.join(OUT, "fields.json"), "w"), indent=1)
