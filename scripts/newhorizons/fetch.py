# Downloads the calibrated original of each listed New Horizons frame with its label; usage: fetch.py OUTDIR LIST.csv [ids...]. Arrays go to OUTDIR/frames as tar files, labels and the index stay in OUTDIR.
import csv, io, json, os, re, sys, tarfile, threading, time, urllib.error, urllib.request
import numpy as np
from concurrent.futures import ThreadPoolExecutor

API = "https://opus.pds-rings.seti.org/opus/api"
UA = "cosmic-darkroom (github.com/Raellabot/mudarkroom)"
stop = threading.Event()
failed = []


# Three tries at most; an address that is not there (404) is not tried again. Three frames lost to the connection stop the whole run.
def get(url):
    for i in range(3):
        if stop.is_set():
            raise RuntimeError("run stopped")
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": UA}), timeout=180) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404 or i == 2:
                raise
        except Exception:
            if i == 2:
                raise
        time.sleep(4 * (i + 1))


# Every image in a FITS file with its header.
def fits(b):
    pos, out = 0, []
    while pos < len(b):
        hdr, n = {}, 0
        while True:
            card = b[pos + n * 80:pos + n * 80 + 80].decode("latin1")
            n += 1
            if card[:8].strip() == "END":
                break
            if card[8:10] == "= ":
                hdr[card[:8].strip()] = card[10:].split(" /")[0].strip().strip("'").strip()
        pos += -(-n * 80 // 2880) * 2880
        dims = [int(hdr[f"NAXIS{i}"]) for i in range(1, int(hdr.get("NAXIS", 0)) + 1)]
        count = int(np.prod(dims)) if dims else 0
        dt = np.dtype({8: "u1", 16: ">i2", 32: ">i4", -32: ">f4", -64: ">f8"}[int(hdr["BITPIX"])])
        if count:
            x = np.frombuffer(b, dt, count, pos).reshape(dims[::-1])
            out.append((hdr, x * float(hdr.get("BSCALE", 1)) + float(hdr.get("BZERO", 0))))
        pos += -(-count * dt.itemsize // 2880) * 2880
    return out


def one(row, out):
    f = row["frame"]
    oid = f"nh-{'lorri' if f.startswith('lor') else 'mvic'}-{f}"
    rec = {"frame": f, "opusid": oid, "listed": row["archive_target"], "shows": row["really_shows"] or row["archive_target"]}
    try:
        files = json.loads(get(f"{API}/files/{oid}.json"))["data"]
        if not files.get(oid):
            return {**rec, "error": "not in the archive"}
        cal = [u for k, v in files[oid].items() if k.endswith("_calib") for u in v]
        fit, lbl = [u for u in cal if u.endswith(".fit")][0], [u for u in cal if u.endswith(".lbl")][0]
        text = get(lbl).decode("latin1")
        open(f"{out}/labels/{f}.lbl", "w").write(text)
        open(f"{out}/meta/{f}.json", "wb").write(get(f"{API}/metadata/{oid}.json"))
        hdus = fits(get(fit))
        img = np.asarray(hdus[0][1], np.float32)
        q = [x for h, x in hdus[1:] if "QUAL" in h.get("EXTNAME", "").upper()] or [hdus[-1][1] if len(hdus) > 2 else np.zeros(img.shape[-2:])]
        buf = io.BytesIO()
        np.savez_compressed(buf, image=img, quality=q[0].astype(np.int32), header=json.dumps(hdus[0][0]), names=json.dumps([h.get("EXTNAME", "") for h, _ in hdus]))
        rec.update(url=fit, label=lbl, shape=list(img.shape), hdus=[h.get("EXTNAME", "") for h, _ in hdus])
        return {**rec, "npz": buf.getvalue()}
    except Exception as e:
        if not stop.is_set():
            failed.append(f)
            if len(failed) >= 3:
                stop.set()
                print("three frames failed, stopping the run", flush=True)
        return {**rec, "error": repr(e)}


def main(out, listfile, *only):
    for d in ("frames", "labels", "meta"):
        os.makedirs(f"{out}/{d}", exist_ok=True)
    rows = [r for r in csv.DictReader(open(listfile)) if not only or r["frame"] in only]
    index, part, size, tf, t0 = [], 0, 1 << 60, None, time.time()
    with ThreadPoolExecutor(5) as ex:
        for n, rec in enumerate(ex.map(lambda r: one(r, out), rows), 1):
            blob = rec.pop("npz", None)
            index.append(rec)
            if "error" in rec:
                print(rec["frame"], rec["error"], flush=True)
            if blob:
                if size > 150e6:
                    if tf:
                        tf.close()
                    part, size = part + 1, 0
                    tf = tarfile.open(f"{out}/frames/nh-frames-{part:02d}.tar", "w")
                info = tarfile.TarInfo(rec["frame"] + ".npz")
                info.size = len(blob)
                tf.addfile(info, io.BytesIO(blob))
                size += len(blob)
            if n % 25 == 0:
                print(n, "of", len(rows), f"{time.time() - t0:.0f} s", flush=True)
    if tf:
        tf.close()
    json.dump(index, open(f"{out}/index.json", "w"), indent=1)
    print(len(index), "listed;", sum("error" in r for r in index), "with errors", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
