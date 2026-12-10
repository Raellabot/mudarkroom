# Inventory of Roman per-visit stacked images (skycell coadds) near the five first-mosaic targets, plus a look inside one coadd file; writes OUT/.
import json, os, sys, traceback, urllib.request
from collections import Counter, defaultdict
import numpy as np
from astroquery.mast import MastMissions

OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)
TARGETS = {"gum-31": ("1059", 159.49, -58.56), "ngc-1433": ("1089", 55.62, -47.31), "galactic-center": ("1054", 267.0, -28.98), "orion": ("1083", 83.82, -5.39), "ngc-300": ("1089", 13.72, -37.68)}
FILTERS = ["F062", "F087", "F106", "F129", "F146", "F158", "F184", "F213"]
COLS = ["fileSetName", "dataset_category", "productLevel", "optical_element", "exposure_time", "program", "pass", "segment", "program_title", "ra", "dec", "exposure_start_time", "skycell_name", "visit_id", "visit", "observation", "execution_plan", "image_shape", "pixel_scale", "effective_exposure_time"]
m = MastMissions(mission="roman")


def log(*a):
    print(*a, flush=True)


cats = Counter()
summary = {}
for name, (prog, ra0, dec0) in TARGETS.items():
    rows = []
    for f in FILTERS:
        off = 0
        while True:
            try:
                t = m.query_criteria(program=prog, optical_element=f, productLevel="3, 4", select_cols=COLS, limit=5000, offset=off)
            except Exception as e:
                log(name, f, "query failed:", e)
                break
            for r in t:
                d = dict((c, (None if np.ma.is_masked(r[c]) else (r[c].item() if hasattr(r[c], "item") else r[c]))) for c in t.colnames if c in COLS)
                cats[str(d.get("dataset_category"))] += 1
                ra, dec = float(d["ra"]), float(d["dec"])
                sep = np.hypot((ra - ra0) * np.cos(np.radians(dec0)), dec - dec0)
                if sep <= 0.7:
                    d["sep_deg"] = round(float(sep), 4)
                    rows.append(d)
            if len(t) < 5000:
                break
            off += 5000
    by_f = Counter(r["optical_element"] for r in rows)
    by_title = Counter(r["program_title"] for r in rows)
    by_date = Counter(str(r["exposure_start_time"])[:10] for r in rows)
    within = {f"{rad}": dict(Counter(r["optical_element"] for r in rows if r["sep_deg"] <= rad)) for rad in (0.1, 0.2, 0.3, 0.5, 0.7)}
    cells = {f: len({r["skycell_name"] or r["fileSetName"].split("_")[3] for r in rows if r["optical_element"] == f and r["sep_deg"] <= 0.3}) for f in FILTERS}
    summary[name] = {"rows_0.7deg": len(rows), "by_filter": dict(by_f), "within": within, "distinct_cells_0.3deg": cells, "titles": dict(by_title), "dates": dict(by_date)}
    log(name, json.dumps(summary[name], indent=1))
    json.dump(rows, open(os.path.join(OUT, f"rows-{name}.json"), "w"), indent=0, default=str)
log("dataset categories seen:", cats)
json.dump(summary, open(os.path.join(OUT, "summary.json"), "w"), indent=1)

# Look inside the smallest nearby Gum 31 coadd
try:
    rows = json.load(open(os.path.join(OUT, "rows-gum-31.json")))
    r = sorted(rows, key=lambda r: r["sep_deg"])[0]
    prods = m.get_product_list(r["fileSetName"])
    p = [p for p in prods if str(p["file_suffix"]) == "_coadd"][0]
    log("downloading", p["filename"], p["size"])
    res = m.download_products(prods[[str(x) == "_coadd" for x in prods["file_suffix"]]], download_dir="dl", flat=True)
    log(res)
    path = os.path.join("dl", str(p["filename"]))
    import asdf, roman_datamodels as rdm
    with asdf.open(path) as af:
        log("asdf tree keys:", list(af.tree.keys()))
        rt = af.tree["roman"]
        log("roman keys:", list(rt.keys()))
        for k in rt.keys():
            v = rt[k]
            log(" ", k, type(v).__name__, getattr(v, "shape", ""), getattr(v, "dtype", ""), getattr(v, "unit", ""))
        log("meta keys:", list(rt["meta"].keys()))
        for k in ("wcsinfo", "basic", "photometry", "resample", "coadd_info", "instrument", "exposure"):
            if k in rt["meta"]:
                log("meta", k, str(dict(rt["meta"][k]))[:1500])
    dm = rdm.open(path)
    w = dm.meta.wcs
    log("wcs:", type(w).__name__, str(w)[:800])
    ny, nx = dm.data.shape
    log("corners", w(0, 0), w(nx - 1, ny - 1))
    log("inverse at center", w.invert(*w(nx / 2, ny / 2)))
    d = np.asarray(dm.data)
    wt = np.asarray(dm.weight) if hasattr(dm, "weight") else None
    log("data stats", np.nanpercentile(d, [1, 50, 99, 99.9]), "nan frac", np.isnan(d).mean(), "zero frac", (d == 0).mean())
    if wt is not None:
        log("weight stats", np.nanpercentile(wt, [1, 50, 99]), "zero frac", (wt == 0).mean())
except Exception:
    traceback.print_exc()
