# Second approach scout: Juno, Deep Impact (PDS3 indexes), Hayabusa2 (DARTS browse folders by day), OSIRIS-REx and DART (PDS4 folder probe), with target range from JPL Horizons.
# usage: approach_scout2.py OUTDIR [JOB,JOB...]
import collections, json, os, re, sys, time, urllib.parse, urllib.request
from approach_scout import day, gaps, get, index_job, listing, save, ts

HORIZONS = "https://ssd.jpl.nasa.gov/api/horizons.api"

INDEX = [
    dict(name="juno-jupiter", roots=["https://planetarydata.jpl.nasa.gov/img/data/juno/", "https://pds-imaging.jpl.nasa.gov/data/juno/"], vol=r"^JNOJNC_00(01|02|04|05|21)$", time1="2016-05-15", time2="2016-07-05", target="599", sc="-61"),
    dict(name="deep-impact", roots=["https://pdssbn.astro.umd.edu/holdings/"], vol=r"(?i)^di[fi]-c-(hriv|mri|its)-(2|3_4)-(nav-)?9p-encounter-v[\d.]+$", time1="2005-04-25", time2="2005-07-05", target="DES=9P;CAP<2006;", sc="-140"),
]
DARTS_BROWSE = "https://data.darts.isas.jaxa.jp/pub/hayabusa2/onc_bundle/browse/"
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


# Counts DARTS browse observations per day and tag (camera and filter letters after the time).
def hayabusa2(out, job):
    vers = [n.rstrip("/") for n in listing(DARTS_BROWSE) if n.endswith("/")]
    print("browse versions", vers, flush=True)
    ver = sorted(vers)[-1]
    base = f"{DARTS_BROWSE}{ver}/"
    days = sorted(n.rstrip("/") for n in listing(base) if re.match(r"^2018(0[1-7])\d\d/?$", n))
    print("days", days, flush=True)
    rows = []
    for d in days:
        try:
            names = listing(base + d + "/")
        except Exception as e:
            print("cannot list", d, e, flush=True)
            continue
        obs = sorted({m.group(0) for n in names for m in [re.search(r"hyb2_onc_\d{8}_\d{6}_[a-z0-9]+", n)] if m})
        for o in obs:
            p = o.split("_")
            rows.append(dict(id=o, day=day(ts(f"{p[2][:4]}-{p[2][4:6]}-{p[2][6:]}")), time=p[3], tag=p[4]))
        print(d, len(obs), collections.Counter(r["tag"] for r in rows if r["day"] == f"{d[:4]}-{d[4:6]}-{d[6:]}").most_common(), flush=True)
        if d == days[-1] or len(rows) < 40:
            print("sample names", d, names[:30], flush=True)
    byday = collections.Counter(r["day"] for r in rows)
    rep = dict(name="hayabusa2-ryugu", version=ver, observations=len(rows), by_tag=collections.Counter(r["tag"] for r in rows).most_common(),
               by_day_tag={d: dict(collections.Counter(r["tag"] for r in rows if r["day"] == d)) for d in sorted(byday)},
               gaps=gaps([ts(r["day"]) + int(r["time"][:2]) * 3600 + int(r["time"][2:4]) * 60 for r in rows]), sample=[r["id"] for r in rows[:: max(1, len(rows) // 12)]])
    rep["range_km_noon"] = noon_ranges(dict(target="162173;", sc="-37"), sorted(byday))
    with open(os.path.join(out, "hayabusa2-ryugu.json"), "w") as f:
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
    jobs = [(j["name"], pds3, j) for j in INDEX] + [("hayabusa2-ryugu", hayabusa2, {})] + [(j["name"], probe, j) for j in PROBES]
    for name, fn, job in jobs:
        if only and name not in only:
            continue
        try:
            report[name] = fn(out, job)
        except Exception as e:
            report[name] = dict(error=repr(e))
            print("FAILED", name, e, flush=True)
        save(out, "report.json", report)
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk in ("frames", "observations", "by_filter", "by_tag", "range_km_noon", "error")} for k, v in report.items()}, indent=1, default=str)[:20000], flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
