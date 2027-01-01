# Lists every Voyager ISS frame (OPUS) and every calibrated Rosetta OSIRIS frame (ESA's table), to find the filter sets around a view.
# usage: lists.py OUT_DIR RELEASE
import gzip, json, os, subprocess, sys, time, urllib.error, urllib.parse, urllib.request

UA = "mudarkroom (github.com/Raellabot/mudarkroom)"
TAP = "https://archives.esac.esa.int/psa-tap/tap/sync"
OPUS = "https://opus.pds-rings.seti.org/opus/api"


def get(url):
    for i in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": UA}), timeout=900) as r:
                return r.read()
        except Exception as e:
            if i == 2 or (isinstance(e, urllib.error.HTTPError) and e.code in (400, 401, 403, 404)):
                raise
            time.sleep(8 * (i + 1))


def osiris(path):
    q = "SELECT granule_uid, target_name, time_min FROM epn_core WHERE instrument_name = 'OSIRIS' AND granule_gid LIKE '%-3-%' AND thumbnail_url IS NOT NULL ORDER BY time_min"
    b = get(TAP + "?" + urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q)))
    with gzip.open(path, "wb") as f:
        f.write(b)
    print("osiris", b.count(b"\n") - 1, flush=True)


def voyager(path):
    with gzip.open(path, "wt") as f:
        for planet in ("Jupiter", "Saturn", "Uranus", "Neptune"):
            at, total = 1, 1
            while at <= total:
                q = urllib.parse.urlencode(dict(instrument="Voyager ISS", planet=planet, limit="1000", startobs=str(at), order="time1,opusid", cols="opusid,time1,target,duration,volumeid,VGISSfilter,VGISScamera"), safe=",")
                d = json.loads(get(f"{OPUS}/data.json?{q}"))
                total = int(d["available"])
                f.writelines(json.dumps(r) + "\n" for r in d["page"])
                if not d["page"]:
                    break
                at += len(d["page"])
                time.sleep(0.4)
            print("voyager", planet, total, flush=True)


if __name__ == "__main__":
    out, release = sys.argv[1:3]
    os.makedirs(out, exist_ok=True)
    for make, name in ((voyager, "all-voyager.jsonl.gz"), (osiris, "all-osiris.csv.gz")):
        try:
            make(f"{out}/{name}")
            subprocess.run(["gh", "release", "upload", release, f"{out}/{name}", "--clobber"], check=True)
        except Exception as e:
            print(name, "failed", repr(e)[:300], flush=True)
