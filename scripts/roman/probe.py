# Lists Roman commissioning data in MAST for the five first-mosaic datasets (programs 1054, 1059, 1083, 1089) and the product files of a few, into OUT/.
import json, os, sys, traceback
from collections import Counter
from astroquery.mast import MastMissions

OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)
PROGRAMS = ["1054", "1059", "1083", "1089"]


def log(*a):
    print(*a, flush=True)


m = None
for name in ("roman", "roman_wfi"):
    try:
        m = MastMissions(mission=name)
        cols = m.get_column_list()
        log("mission", name, "columns:", len(cols))
        cols.write(os.path.join(OUT, f"columns-{name}.csv"), format="ascii.csv", overwrite=True)
        break
    except Exception as e:
        log("mission", name, "failed:", e)
        m = None
if m is None:
    sys.exit(1)

colnames = [str(c) for c in cols["name"]]
log(colnames)
for prog in PROGRAMS:
    for key in ("program", "program_id", "proposal_id"):
        if key not in colnames:
            continue
        try:
            obs = m.query_criteria(**{key: prog}, limit=5000)
        except Exception as e:
            log(prog, key, "query failed:", e)
            continue
        log(f"program {prog}: {len(obs)} rows via {key}")
        obs.write(os.path.join(OUT, f"obs-{prog}.csv"), format="ascii.csv", overwrite=True)
        for c in ("productLevel", "optical_element", "exposure_type", "detector", "visit_id"):
            if c in obs.colnames:
                cnt = Counter(str(v) for v in obs[c])
                log(f"  {c}: {len(cnt)} values; {cnt.most_common(12)}")
        try:
            for row in obs[:2]:
                prods = m.get_product_list(row)
                prods.write(os.path.join(OUT, f"products-{prog}-{row[obs.colnames[0]]}.csv"), format="ascii.csv", overwrite=True)
                log("  products of", row[obs.colnames[0]], len(prods), list(prods.colnames))
                for p in prods[:40]:
                    log("    ", {k: str(p[k]) for k in prods.colnames if k in ("filename", "file_suffix", "size", "product_level", "uri", "dataURI", "category")})
        except Exception:
            traceback.print_exc()
        break
