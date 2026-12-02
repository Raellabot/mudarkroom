# Writes the Rosetta comet 67P approach list (Jul 3 - Aug 6, 2014) from ESA's PSA TAP service: OSIRIS narrow-angle calibrated frames in the orange filters, or with --navcam the navigation camera frames.
# usage: sets_rosetta-67p.py OUT.csv [--navcam]
import csv, io, sys, urllib.parse, urllib.request

UA = "mudarkroom (github.com/Raellabot/mudarkroom)"
TAP = "https://archives.esac.esa.int/psa-tap/tap/sync"
WIN = "time_min > 2456841.5 AND time_min < 2456876.5"
NAC = ("RO-C-OSINAC-3-PRL-67PCHURYUMOV-M05-V1.0:DATA", "RO-C-OSINAC-3-PRL-67PCHURYUMOV-M06-V1.0:DATA")
NAV = ("RO-C-NAVCAM-2-PRL-MTP005-V1.1:DATA", "RO-C-NAVCAM-2-PRL-MTP006-V1.1:DATA")
ORANGE = ("22", "82")


def tap(q):
    url = TAP + "?" + urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q))
    with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": UA}), timeout=600) as r:
        return list(csv.DictReader(io.StringIO(r.read().decode("latin1"))))


def iso(stamp):
    d, t = stamp.split("T")
    return f"{d[:4]}-{d[4:6]}-{d[6:8]}T{t[:2]}:{t[2:4]}:{t[4:6]}" + (f".{t[6:9]}" if len(t) > 6 else "")


def main(out, navcam=False):
    gids = NAV if navcam else NAC
    rows = tap(f"SELECT obs_id, access_url FROM epn_core WHERE {WIN} AND granule_gid IN ('" + "', '".join(gids) + "')")
    sets, filters = {}, {}
    for r in rows:
        name = r["obs_id"].rsplit(":", 1)[-1]
        if navcam:
            stamp, caption = name.split("_")[-1][:15], "Rosetta navigation camera at comet 67P"
        else:
            f = name[-2:]
            filters[f] = filters.get(f, 0) + 1
            if f not in ORANGE:
                continue
            stamp, caption = name[1:19], "Rosetta OSIRIS at comet 67P"
        u = r["access_url"]
        sets[name] = dict(label=name, time=iso(stamp), caption=caption, kind="zip", red=u, green=u, blue=u)
    uniq = sorted(sets.values(), key=lambda r: r["time"])
    print("rows", len(rows), "filters", sorted(filters.items()), "kept", len(uniq), uniq[0]["time"], uniq[-1]["time"], flush=True)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(uniq[0]))
        w.writeheader()
        w.writerows(uniq)


if __name__ == "__main__":
    main(sys.argv[1], "--navcam" in sys.argv[2:])
