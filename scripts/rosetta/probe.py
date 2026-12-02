# Asks ESA's PSA TAP service which NAVCAM and OSIRIS frames Rosetta took on the way in to 67P (Jul 3 - Aug 7, 2014), then opens one product of each to see its files.
# usage: probe.py
import csv, io, urllib.error, urllib.parse, urllib.request, zipfile

UA = "mudarkroom (github.com/Raellabot/mudarkroom)"
TAP = "https://archives.esac.esa.int/psa-tap/tap/sync"
WIN = "time_min > 2456841.5 AND time_min < 2456876.5"
QUERIES = [
    f"SELECT instrument_name, processing_level, granule_gid, COUNT(*) AS n FROM epn_core WHERE {WIN} AND instrument_name IN ('NAVCAM','OSIRIS') GROUP BY instrument_name, processing_level, granule_gid",
    f"SELECT TOP 15 obs_id, granule_gid, time_min, time_exp_min, processing_level, target_name, access_estsize, access_url, thumbnail_url FROM epn_core WHERE {WIN} AND instrument_name = 'NAVCAM' ORDER BY time_min",
    f"SELECT TOP 15 obs_id, granule_gid, time_min, time_exp_min, processing_level, target_name, access_estsize, access_url FROM epn_core WHERE {WIN} AND instrument_name = 'OSIRIS' AND obs_id LIKE 'N%' AND processing_level = 3 ORDER BY time_min",
]


def tap(q):
    url = TAP + "?" + urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q))
    with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": UA}), timeout=600) as r:
        return list(csv.DictReader(io.StringIO(r.read().decode("latin1"))))


def get(url):
    with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": UA}), timeout=600) as r:
        return r.read()


def opened(url):
    b = get(url)
    print(" fetched", len(b), "bytes, starts", b[:40], flush=True)
    try:
        z = zipfile.ZipFile(io.BytesIO(b))
    except zipfile.BadZipFile:
        return
    for n in z.namelist():
        print("  ", n, z.getinfo(n).file_size, flush=True)
        if n.upper().endswith((".LBL", ".IMG")):
            print(z.read(n)[:5000].decode("latin1", "replace").split("\nEND")[0][:5000], flush=True)
            break


def main():
    for q in QUERIES:
        try:
            rows = tap(q)
        except urllib.error.HTTPError as e:
            print("TAP ERR", q, e.code, e.read(800), flush=True)
            continue
        print("\nQ", q, len(rows), "rows", flush=True)
        for r in rows[:80]:
            print(" ", r, flush=True)
        if rows and "access_url" in rows[0]:
            try:
                opened(rows[len(rows) // 2]["access_url"])
            except Exception as e:
                print(" open ERR", repr(e)[:300], flush=True)
    rows = tap(f"SELECT obs_id, time_min, time_exp_min FROM epn_core WHERE {WIN} AND instrument_name = 'OSIRIS' AND obs_id LIKE 'N%' AND processing_level = 3")
    days, filt = {}, {}
    for r in rows:
        f = r["obs_id"].split("F")[-1][:2] if "F" in r["obs_id"] else "?"
        filt[f] = filt.get(f, 0) + 1
    print("\nNAC level 3 rows", len(rows), "filters", sorted(filt.items(), key=lambda x: -x[1])[:20], flush=True)
    for r in rows:
        d = r["obs_id"][1:9]
        days[d] = days.get(d, 0) + 1
    print("NAC per day", sorted(days.items()), flush=True)
    nv = tap(f"SELECT obs_id, time_min, time_exp_min FROM epn_core WHERE {WIN} AND instrument_name = 'NAVCAM'")
    days, exps = {}, {}
    for r in nv:
        d = r["obs_id"].split("_")[-1][:8] if "_" in r["obs_id"] else r["obs_id"][:12]
        days[d] = days.get(d, 0) + 1
    print("NAVCAM per day", sorted(days.items()), flush=True)


if __name__ == "__main__":
    main()
