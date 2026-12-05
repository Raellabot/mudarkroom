# Second approach scout: Juno, Deep Impact (PDS3 indexes), Hayabusa2 (DARTS raw data folders), OSIRIS-REx (OCAMS raw approach folder), DART (PDS4 folder probe), with target range from JPL Horizons.
# usage: approach_scout2.py OUTDIR [JOB,JOB...]
import collections, json, os, re, sys, time, urllib.parse, urllib.request
from approach_scout import day, gaps, get, index_job, listing, save, ts

HORIZONS = "https://ssd.jpl.nasa.gov/api/horizons.api"

INDEX = [
    dict(name="juno-jupiter", roots=["https://planetarydata.jpl.nasa.gov/img/data/juno/", "https://pds-imaging.jpl.nasa.gov/data/juno/"], vol=r"^JNOJNC_00(01|02|04|05|21)$", time1="2016-05-15", time2="2016-07-05", target="599", sc="-61"),
    dict(name="deep-impact", roots=["https://pdssbn.astro.umd.edu/holdings/"], vol=r"(?i)^di[fi]-c-(hriv|mri|its)-(2|3_4)-(nav-)?9p-encounter-v[\d.]+$", time1="2005-04-25", time2="2005-07-05", target="DES=9P;CAP<2006;", sc="-140"),
]
PROBES = [
    dict(name="orex-probe", roots=["https://sbnarchive.psi.edu/pds4/orex/"], follow=r"(?i)^(orex\.ocams|data_raw|data_calibrated|data_reduced|2018.*|polycam|mapcam|samcam|approach.*)$", depth=4),
    dict(name="dart-probe", roots=["https://pdssbn.astro.umd.edu/holdings/pds4-dart-v3.0/", "https://pdssbn.astro.umd.edu/holdings/pds4-dart-v2.0/"], follow=r"(?i)^(data_dracocal|data_dracoraw|data_dracoddp|data|2022.*|20\d\d.*|\d{3}|draco)$", depth=4),
    dict(name="hayabusa2-probe", roots=["https://data.darts.isas.jaxa.jp/pub/hayabusa2/onc_bundle/"], follow=r"(?i)^(data|browse|v03c|l2a|l2b|l2c|document)$", depth=2),
]


# Range from spacecraft to target in km at each UTC time (JPL Horizons quantity 20).
def horizons_km(target, sc, times):
    out = {}
    for i in range(0, len(times), 40):
        part = times[i:i + 40]
        q = {"format": "json", "COMMAND": f"'{target}'", "OBJ_DATA": "NO", "MAKE_EPHEM": "YES", "EPHEM_TYPE": "OBSERVER", "CENTER": f"'500@{sc}'",
             "TLIST": "'" + " ".join(f"{t / 86400 + 2440588.0:.5f}" for t in part) + "'", "TIME_TYPE": "UT", "QUANTITIES": "'20'", "CSV_FORMAT": "YES"}
        try:
            txt = json.load(urllib.request.urlopen(HORIZONS + "?" + urllib.parse.urlencode(q), timeout=120))["result"]
        except Exception as e:
            print("horizons failed", target, sc, e, flush=True)
            continue
        if "$$SOE" not in txt:
            print("no ephemeris", target, sc, txt[:800], flush=True)
            continue
        for t, row in zip(part, txt.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()):
            c = [x.strip() for x in row.split(",")]
            try:
                out[t] = round(float(next(x for x in c[2:] if re.match(r"^\d+\.\d+(E[+-]\d+)?$", x))) * 1.495978707e8, 1)
            except (StopIteration, ValueError):
                print("row?", row, flush=True)
        time.sleep(1)
    return out


def noon_ranges(job, days):
    times = [ts(d) + 43200 for d in days]
    km = horizons_km(job["target"], job["sc"], times)
    return {d: km.get(t) for d, t in zip(days, times)}


def pds3(out, job):
    j = dict(job, horizons="", body="jupiter", cam="dawn-fc")
    import approach_scout
    approach_scout.horizons_sizes = lambda job, days: {}
    rep = index_job(out, j)
    days = [d for d, _ in rep.get("by_day", [])]
    rep["range_km_noon"] = noon_ranges(job, days) if days else {}
    return rep


H2 = "https://data.darts.isas.jaxa.jp/pub/hayabusa2/onc_bundle/"
OREX = "https://sbnarchive.psi.edu/pds4/orex/orex.ocams/data_raw/approach/"


# Finds Hayabusa2 ONC level 2a files from Feb to Jul 2018 under the raw data folder and counts them per day and tag (camera and filter letters after the time).
def hayabusa2(out, job):
    for extra in ("Eventlist.txt", "RyuguViewingConditionRoughEstimate.csv", "Readme.txt"):
        try:
            open(os.path.join(out, "hyb2-" + extra), "wb").write(get(H2 + "data/v03c/" + extra))
        except Exception as e:
            print("cannot get", extra, e, flush=True)
    names, todo, listed = set(), [(H2 + "data/v03c/data_raw_l2a/", 0)], 0
    while todo and listed < 300:
        u, dep = todo.pop(0)
        try:
            ls = listing(u)
        except Exception as e:
            print("cannot list", u, e, flush=True)
            continue
        listed += 1
        dirs = [n.rstrip("/") for n in ls if n.endswith("/") and n.rstrip("/") not in u]
        hits = [n for n in ls if re.match(r"hyb2_onc_2018(0[1-7])\d\d_\d{6}_", n)]
        names.update(hits)
        print("listed", u, len(ls), "dirs", dirs[:15], "hits", len(hits), ls[:6], flush=True)
        if dep < 4:
            for d in dirs:
                m = re.search(r"(20\d\d)(\d\d)?", d)
                if m and not (m.group(1) == "2018" and (m.group(2) is None or "01" <= m.group(2) <= "07")):
                    continue
                todo.append((u + d + "/", dep + 1))
    rows = []
    for n in sorted(names):
        p = n.split("_")
        if p[-1].startswith("l2a") and n.endswith((".fit", ".fits")):
            rows.append(dict(id=n, day=f"{p[2][:4]}-{p[2][4:6]}-{p[2][6:]}", time=p[3], tag=p[4]))
    print("hayabusa2 files", len(names), "images", len(rows), flush=True)
    byday = collections.Counter(r["day"] for r in rows)
    rep = dict(name="hayabusa2-ryugu", files=len(names), observations=len(rows), by_tag=collections.Counter(r["tag"] for r in rows).most_common(),
               by_day_tag={d: dict(collections.Counter(r["tag"] for r in rows if r["day"] == d)) for d in sorted(byday)},
               gaps=gaps([ts(r["day"]) + int(r["time"][:2]) * 3600 + int(r["time"][2:4]) * 60 for r in rows]), sample=sorted(names)[:: max(1, len(names) // 15)])
    rep["range_km_noon"] = noon_ranges(dict(target="162173;", sc="-37"), sorted(byday))
    with open(os.path.join(out, "hayabusa2-ryugu.json"), "w") as f:
        json.dump(rows, f)
    return rep


# Counts OSIRIS-REx OCAMS raw approach frames per day, camera and filter, and MapCam color sets (b, v, w within 10 minutes).
def orex(out, job):
    names = [n for n in listing(OREX) if n.endswith(".fits")]
    rows = []
    for n in names:
        m = re.match(r"(\d{8})T(\d{6})S\d+_([a-z]+)_L0([a-z0-9]+)\.fits", n)
        if m:
            d, t, cam, f = m.groups()
            rows.append(dict(id=n, day=f"{d[:4]}-{d[4:6]}-{d[6:]}", t=ts(f"{d[:4]}-{d[4:6]}-{d[6:]}") + int(t[:2]) * 3600 + int(t[2:4]) * 60 + int(t[4:]), cam=cam, filt=f))
    print("orex files", len(names), "parsed", len(rows), flush=True)
    sets = []
    mp = sorted((r for r in rows if r["cam"] == "map"), key=lambda r: r["t"])
    for i, r in enumerate(mp):
        if r["filt"] != "v":
            continue
        near = {x["filt"]: x for x in mp[max(0, i - 8):i + 8] if abs(x["t"] - r["t"]) < 600}
        if "b" in near and "w" in near:
            sets.append(dict(day=r["day"], t=r["t"]))
    seen, uniq = set(), []
    for s in sets:
        k = s["t"] // 600
        if k not in seen:
            seen.add(k)
            uniq.append(s)
    days = sorted({r["day"] for r in rows})
    rep = dict(name="orex-bennu", files=len(names), frames=len(rows), by_cam_filter=collections.Counter(f"{r['cam']}|{r['filt']}" for r in rows).most_common(),
               by_day_cam={d: dict(collections.Counter(r["cam"] for r in rows if r["day"] == d)) for d in days}, map_color_sets=len(uniq),
               map_color_sets_by_day=dict(sorted(collections.Counter(s["day"] for s in uniq).items())), gaps=gaps([r["t"] for r in rows]), sample=names[:: max(1, len(names) // 15)])
    rep["range_km_noon"] = noon_ranges(dict(target="101955;", sc="-64"), days)
    with open(os.path.join(out, "orex-bennu.json"), "w") as f:
        json.dump(rows, f)
    return rep


# Lists folders breadth first, following names that match FOLLOW, and records counts and samples of what each folder holds.
def probe(out, job):
    seen = {}
    for root in job["roots"]:
        todo = [(root, 0)]
        while todo and len(seen) < 400:
            u, dep = todo.pop(0)
            try:
                names = listing(u)
            except Exception as e:
                seen[u] = dict(error=repr(e))
                print("cannot list", u, e, flush=True)
                continue
            dirs = [n for n in names if n.endswith("/")]
            files = [n for n in names if not n.endswith("/")]
            seen[u] = dict(dirs=len(dirs), files=len(files), dir_sample=dirs[:40] + (dirs[-10:] if len(dirs) > 50 else []), file_sample=files[:25] + (files[-10:] if len(files) > 35 else []),
                           exts=collections.Counter(os.path.splitext(f)[1].lower() for f in files).most_common(8))
            print("listed", u, len(dirs), "dirs", len(files), "files", dirs[:20], files[:8], flush=True)
            if dep < job["depth"]:
                match = [d for d in dirs if re.search(job["follow"], d.rstrip("/"))]
                for d in match[:3] + (match[-3:] if len(match) > 6 else match[3:6]):
                    todo.append((u + d.rstrip("/") + "/", dep + 1))
        if any("error" not in v for k, v in seen.items() if k.startswith(root)):
            break
    return dict(name=job["name"], folders=seen)


def main(out):
    os.makedirs(out, exist_ok=True)
    only = set(sys.argv[2].split(",")) if len(sys.argv) > 2 and sys.argv[2] else None
    report = {}
    jobs = [(j["name"], pds3, j) for j in INDEX] + [("hayabusa2-ryugu", hayabusa2, {}), ("orex-bennu", orex, {})] + [(j["name"], probe, j) for j in PROBES]
    for name, fn, job in jobs:
        if only and name not in only:
            continue
        try:
            report[name] = fn(out, job)
        except Exception as e:
            report[name] = dict(error=repr(e))
            print("FAILED", name, e, flush=True)
        save(out, "report.json", report)
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk in ("frames", "observations", "by_filter", "by_tag", "by_cam_filter", "map_color_sets", "range_km_noon", "error")} for k, v in report.items()}, indent=1, default=str)[:20000], flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
