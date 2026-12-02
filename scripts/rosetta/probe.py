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
            t = z.read(n)[:120000].decode("latin1", "replace").split("\nEND\r")[0].split("\nEND\n")[0]
            print("\n".join(l for l in t.splitlines() if any(k in l for k in ("OBJECT", "LINES", "LINE_SAMPLES", "SAMPLE_TYPE", "SAMPLE_BITS", "FILTER", "EXPOSURE", "^", "RECORD_BYTES", "TARGET_CENTER_DISTANCE", "SC_TARGET", "IMAGE_TIME", "BINNING", "WINDOW"))), flush=True)


def main():
    nac = "RO-C-OSINAC-3-PRL-67PCHURYUMOV-M05-V1.0:DATA', 'RO-C-OSINAC-3-PRL-67PCHURYUMOV-M06-V1.0:DATA"
    rows = tap(f"SELECT obs_id, time_min, access_url, access_estsize FROM epn_core WHERE {WIN} AND granule_gid IN ('{nac}')")
    print("NAC level 3 rows", len(rows), [r["obs_id"] for r in rows[:5]], flush=True)
    filt, days = {}, {}
    for r in rows:
        name = r["obs_id"].rsplit(":", 1)[-1]
        f = name.split("F")[-1][:2] if "F" in name[16:] else "?"
        filt[f] = filt.get(f, 0) + 1
        days.setdefault(name[1:9], {}).setdefault(f, 0)
        days[name[1:9]][f] += 1
    print("filters", sorted(filt.items(), key=lambda x: -x[1]), flush=True)
    for d in sorted(days):
        print(" ", d, days[d], flush=True)
    rows.sort(key=lambda r: r["time_min"])
    for r in (rows[len(rows) // 4], rows[3 * len(rows) // 4]):
        print("\nopen", r["obs_id"], r["access_estsize"], flush=True)
        try:
            opened(r["access_url"])
        except Exception as e:
            print(" open ERR", repr(e)[:300], flush=True)
    nv = tap(f"SELECT TOP 1 obs_id, access_url FROM epn_core WHERE {WIN} AND granule_gid = 'RO-C-NAVCAM-2-PRL-MTP006-V1.1:DATA' ORDER BY time_min DESC")
    print("\nopen NAVCAM V1.1", nv[0]["obs_id"], flush=True)
    opened(nv[0]["access_url"])


if __name__ == "__main__":
    main()
