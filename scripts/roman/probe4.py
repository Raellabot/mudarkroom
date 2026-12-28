# Coverage of the second-round Roman fields: stacks per filter, date and visit, and how many stacks touch each spot of a coarse grid; writes OUT/.
import json, os, re, sys
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from astropy.wcs import WCS
from astroquery.mast import MastMissions
from matplotlib.path import Path

OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)
FILTERS = ["F062", "F087", "F106", "F129", "F146", "F158", "F184", "F213"]
COLS = ["dataset_category", "fileSetName", "optical_element", "ra", "dec", "exposure_start_time", "program_title", "s_region", "skycell_name"]
FIELDS = {"ngc-1316": (["1060"], 50.6738, -37.2082), "abell-3128": (["1061"], 52.68, -52.53), "hltds": (["1062"], 58.90, -49.32), "cosmos": (["1049", "1095"], 150.21, 2.25), "lmc": (["1006", "1008", "1047"], 79.69, -69.3)}
CONE = {"1006": "79.69 -69.3", "1008": "79.69 -69.3", "1047": "79.69 -69.3"}


def rows_of(job):
    prog, f = job
    m, rows, off = MastMissions(mission="roman"), [], 0
    cone = {"coordinates": CONE[prog], "radius": 18} if prog in CONE else {}
    while True:
        try:
            t = m.query_criteria(program=prog, optical_element=f, productLevel="3, 4", dataset_category="skycell", select_cols=COLS, limit=5000, offset=off, **cone)
        except Exception as e:
            print("QUERY FAILED", prog, f, off, repr(e)[:200], flush=True)
            return rows
        rows += [{c: (None if np.ma.is_masked(r[c]) else str(r[c])) for c in COLS} for r in t]
        if len(t) < 5000:
            return rows
        off += 5000


jobs = [(p, f) for ps, _, _ in FIELDS.values() for p in ps for f in FILTERS]
with ThreadPoolExecutor(6) as ex:
    got = dict(zip(jobs, ex.map(rows_of, jobs)))
summary = {}
for name, (progs, ra0, dec0) in FIELDS.items():
    g = WCS(naxis=2)
    g.wcs.ctype, g.wcs.crval, g.wcs.crpix, g.wcs.cdelt = ["RA---TAN", "DEC--TAN"], [ra0, dec0], [30.5, 30.5], [-1 / 60.0, 1 / 60.0]
    yy, xx = np.mgrid[0:60, 0:60]
    pts = np.column_stack([xx.ravel(), yy.ravel()])
    for p in progs:
        for f in FILTERS:
            rs = got[(p, f)]
            if not rs:
                continue
            dates = Counter(r["exposure_start_time"][:10] for r in rs)
            visits = Counter(r["fileSetName"].split("_")[0] for r in rs)
            depth = np.zeros(3600, int)
            for r in rs:
                v = [float(x) for x in re.findall(r"-?\d+\.\d+", str(r["s_region"]))]
                if len(v) >= 6:
                    x, y = g.world_to_pixel_values(np.array(v[0::2]), np.array(v[1::2]))
                    if x.max() > -1 and y.max() > -1 and x.min() < 60 and y.min() < 60:
                        depth += Path(np.column_stack([x, y])).contains_points(pts)
            d = depth.reshape(60, 60)[::-1]
            print(f"== {name} program {p} {f}: {len(rs)} stacks, {len(visits)} name stems, dates {dict(sorted(dates.items()))}, titles {dict(Counter(r['program_title'] for r in rs))}", flush=True)
            print("   sample", rs[0]["fileSetName"], rs[0]["s_region"][:160])
            if f in ("F062", "F158"):
                for row in d[::3, ::2]:
                    print("   " + "".join("." if v == 0 else (str(v) if v < 10 else "+") for v in row))
            summary[f"{name}|{p}|{f}"] = rs
json.dump(summary, open(os.path.join(OUT, "rows.json"), "w"))
