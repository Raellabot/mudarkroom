# Looks at how the archive lays out New Horizons frames: one metadata record, one file list and one label per camera and target; usage: probe.py OUTDIR
import json, os, re, sys, time, urllib.parse, urllib.request

API = "https://opus.pds-rings.seti.org/opus/api"
UA = "cosmic-darkroom (github.com/Raellabot/mudarkroom)"


# Three tries at most, then the run stops and says so.
def get(url, tries=3):
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": UA}), timeout=120) as r:
                return r.read()
        except Exception as e:
            print("try", i + 1, url, repr(e), flush=True)
            if i == tries - 1:
                sys.exit("stopped after three failed tries")
            time.sleep(4 * (i + 1))


def main(out):
    os.makedirs(out, exist_ok=True)
    ids = ["nh-lorri-lor_0299127143"]
    for inst, target in (("New Horizons LORRI", "Io"), ("New Horizons MVIC", "Pluto"), ("New Horizons MVIC", "Jupiter"), ("New Horizons MVIC", "Charon"), ("New Horizons LORRI", "Arrokoth")):
        q = urllib.parse.urlencode({"instrument": inst, "target": target, "limit": 3, "cols": "opusid,time1,observationduration,target"})
        d = json.loads(get(f"{API}/data.json?{q}"))
        print(inst, target, d.get("available"), d.get("page"), flush=True)
        ids += [p[0] for p in d.get("page", [])[:1]]
    for i in ids:
        open(f"{out}/{i}-meta.json", "wb").write(get(f"{API}/metadata/{i}.json"))
        f = get(f"{API}/files/{i}.json")
        open(f"{out}/{i}-files.json", "wb").write(f)
        urls = [u for u in re.findall(r'https:[^"]+', f.decode().replace("\\/", "/")) if u.lower().endswith(".lbl") and "/calibrated/" not in u]
        for u in sorted(set(urls))[:6]:
            open(f"{out}/{i}-{os.path.basename(u)}", "wb").write(get(u))


if __name__ == "__main__":
    main(sys.argv[1])
