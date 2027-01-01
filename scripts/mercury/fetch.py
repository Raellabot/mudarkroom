# Collects MESSENGER map tiles and flyby frame lists from the PDS Imaging Node. Usage: fetch.py index OUT | fetch.py tiles OUT SHARD SHARDS
import csv, io, json, os, sys, time, urllib.request
import numpy as np

B = "https://planetarydata.jpl.nasa.gov/img/data/messenger/"
TRIES = 3
CALORIS = ("H03NW2", "H03SW2", "H04NE2", "H04NW2", "H04SE2", "H04SW2", "H08NE2", "H08NW2")
FLYBYS = ("2008-01-1", "2008-10-0", "2009-09-2", "2009-09-3")


def get(path, size=None):
    # one request at a time per job, three tries, then stop
    for t in range(TRIES):
        try:
            h = {"User-Agent": "mudarkroom-mercury"}
            if size:
                h["Range"] = f"bytes=0-{size - 1}"
            with urllib.request.urlopen(urllib.request.Request(B + path, headers=h), timeout=120) as r:
                d = r.read()
            if size and len(d) != size:
                raise IOError(f"got {len(d)} of {size} bytes")
            return d
        except Exception as e:
            print("try", t + 1, path, repr(e)[:200], flush=True)
            err = e
            time.sleep(10 * (t + 1))
    raise SystemExit(f"stopped after {TRIES} tries: {path}: {err}")


def rows(vol):
    return [[x.strip() for x in r] for r in csv.reader(io.StringIO(get(f"msgrmds_{vol}/INDEX/INDEX.TAB").decode("latin1")))]


def jobs():
    out = [(5001, r, 8) for r in rows(5001) if "064PPD" in r[3] and "_2700_" not in r[3]]
    out += [(6001, r, 3) for r in rows(6001) if r[3].split("_")[3] in CALORIS]
    return out + [(7301, r, 5) for r in rows(7301)]


def tiles(out, k, n):
    for vol, r, bands in sorted(jobs(), key=lambda j: j[1][3])[k::n]:
        h, w = int(r[8]), int(r[9])
        t0 = time.time()
        d = np.frombuffer(get(f"msgrmds_{vol}/{r[1]}{r[3]}.IMG", h * w * 4 * bands), "<f4").reshape(bands, h, w)
        ok = (d > 0) & (d < 0.32)
        a = np.where(ok, np.clip(d, 0, 0.32) * 2e5 + 0.5, 0).astype(np.uint16)
        np.savez_compressed(f"{out}/{r[3]}.npz", a=a, meta=json.dumps(r))
        print(r[3], a.shape, "filled", [round(float(x), 4) for x in ok.mean((1, 2))], "median", [round(float(np.median(b[o])), 4) if o.any() else None for b, o in zip(d, ok)], round(time.time() - t0), "s", flush=True)


def index(out):
    # the full frame index is read as a stream and only flyby rows are kept
    req = urllib.request.Request(B + "msgrmds_2001/INDEX/CUMINDEX.TAB", headers={"User-Agent": "mudarkroom-mercury"})
    n = kept = 0
    with urllib.request.urlopen(req, timeout=120) as r, open(f"{out}/flyby-frames.csv", "wb") as f:
        for line in io.BufferedReader(r, 1 << 20):
            n += 1
            if line[200:209].decode("latin1") in FLYBYS:
                f.write(line)
                kept += 1
    print("rows", n, "kept", kept, flush=True)


if __name__ == "__main__":
    os.makedirs(sys.argv[2], exist_ok=True)
    index(sys.argv[2]) if sys.argv[1] == "index" else tiles(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))
