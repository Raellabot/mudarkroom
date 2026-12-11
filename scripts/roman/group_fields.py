# Groups public Roman skycell stacks into fields by program and position and prints each field's filters and dates
import glob, json, sys
from collections import Counter, defaultdict
import numpy as np

KNOWN = {"gum-31": ("1059", 159.49, -58.56), "ngc-1433": ("1089", 55.62, -47.31), "galactic-center": ("1054", 267.0, -28.98), "orion": ("1083", 83.82, -5.39), "ngc-300": ("1089", 13.72, -37.68)}
rows = []
for p in glob.glob(sys.argv[1] + "/rows-*.json"):
    f = p.split("rows-")[1][:-5]
    d = json.load(open(p))
    for r in d["rows"]:
        rows.append(dict(zip(d["cols"], r), filter=f))
print("stacks", len(rows), Counter(r["filter"] for r in rows))
groups = defaultdict(list)
for r in rows:
    ra, dec = float(r["ra"]), float(r["dec"])
    groups[(r["program"], round(dec / 1.0), round(ra * np.cos(np.radians(dec)) / 1.0))].append(r)
out = []
for (prog, _, _), rs in groups.items():
    ra = float(np.median([float(r["ra"]) for r in rs])); dec = float(np.median([float(r["dec"]) for r in rs]))
    ras = [float(r["ra"]) for r in rs]; decs = [float(r["dec"]) for r in rs]
    known = [k for k, (p, a, b) in KNOWN.items() if p == prog and np.hypot((a - ra) * np.cos(np.radians(dec)), b - dec) < 1.0]
    out.append((len(set(r["filter"] for r in rs)), len(rs), prog, Counter(r["program_title"] for r in rs).most_common(1)[0][0], round(ra, 2), round(dec, 2), round((max(ras) - min(ras)) * np.cos(np.radians(dec)), 2), round(max(decs) - min(decs), 2), dict(Counter(r["filter"] for r in rs)), sorted({str(r["exposure_start_time"])[:10] for r in rs}), known))
out.sort(reverse=True)
for o in out:
    print(o[0], "filters |", o[1], "stacks | prog", o[2], "|", o[3][:60], "| ra", o[4], "dec", o[5], "| size", o[6], "x", o[7], "deg |", o[8], "|", o[9][0], "to", o[9][-1], "|", o[10])
print("newest", max(str(r["exposure_start_time"])[:10] for r in rows))
