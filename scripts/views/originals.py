# Downloads the original file of each picked frame and keeps the picture (npz), its bad-pixel map and its label text, in tars that go to a release.
# usage: originals.py OUT_DIR RELEASE SOURCE THREADS [NUMBER ...]
import concurrent.futures as cf, csv, io, json, os, re, subprocess, sys, tarfile, threading, time, urllib.error, urllib.request, zipfile
import numpy as np
sys.path.insert(0, "build/scripts/planets")
import frames

UA = "mudarkroom (github.com/Raellabot/mudarkroom)"
PACK, GIVE_UP = 40, 3
failed_in_a_row, lock = 0, threading.Lock()


# Three tries at most; a file the archive refuses or lacks is not asked for again.
def fetch(url):
    for i in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": UA}), timeout=600) as r:
                return r.read()
        except Exception as e:
            if i == 2 or (isinstance(e, urllib.error.HTTPError) and e.code in (400, 401, 403, 404)):
                raise
            time.sleep(8 * (i + 1))


# Every picture in a FITS file, axes as stored.
def hdus(b):
    pos, out = 0, []
    while pos < len(b):
        h, n = {}, 0
        while True:
            c = b[pos + n * 80:pos + n * 80 + 80].decode("latin1")
            n += 1
            if c[:8].strip() == "END":
                break
            if c[8:10] == "= ":
                h[c[:8].strip()] = c[10:].split("/")[0].strip().strip("'").strip()
        pos += -(-n * 80 // 2880) * 2880
        dims = [int(h[f"NAXIS{i}"]) for i in range(1, int(h.get("NAXIS", 0)) + 1)]
        size = int(np.prod(dims)) if dims else 0
        if size:
            dt = np.dtype({8: "u1", 16: ">i2", 32: ">i4", -32: ">f4", -64: ">f8"}[int(h["BITPIX"])])
            x = np.frombuffer(b, dtype=dt, count=size, offset=pos).reshape(dims[::-1])
            out.append(x.astype(np.float32) * float(h.get("BSCALE", 1)) + float(h.get("BZERO", 0)))
        pos += -(-size * abs(int(h["BITPIX"])) // 8 // 2880) * 2880
    return out


# The picture, its label and the names of the files that came with it; rows are kept in the file's own order.
def parse(src, b):
    if src == "voyager":
        x = frames.vicar(b)
        return x, x <= -32000, b[:int(re.match(rb"LBLSIZE=(\d+)", b).group(1))].decode("latin1"), []
    z = zipfile.ZipFile(io.BytesIO(b))
    names = z.namelist()
    img = next(n for n in names if re.search(r"/DATA/.*\.(IMG|PNG|FIT|FITS|TIF)$", n, re.I))
    lbl = next((n for n in names if n.upper() == re.sub(r"\.\w+$", ".LBL", img.upper())), None)
    data = z.read(img)
    text = z.read(lbl).decode("latin1") if lbl else data[:200000].decode("latin1")
    text = text[:text.find("\nEND\r") + 5] if "\nEND\r" in text else text[:60000]
    if src == "vmc":   # color layers first, then the camera's own 8-bit picture, where 255 is overexposed; the last layer kept here is that one
        color, raw = hdus(data)[:2]
        color = color if color.shape[0] == 3 else np.moveaxis(color, int(np.argmin(color.shape)), 0)
        raw = np.squeeze(raw)
        x = np.concatenate([color, raw[None]]).astype(np.float32)
    else:
        x = frames.pds3(data, text if lbl else None)
    return x, ~np.isfinite(x), text, names


def one(row):
    global failed_in_a_row
    if failed_in_a_row >= GIVE_UP:
        return row, None, "stopped"
    try:
        x, bad, text, names = parse(row["src"], fetch(row["url"]))
        x = np.where(bad, 0, x).astype(np.float32 if x.dtype.kind == "f" else x.dtype)
        m = io.BytesIO()
        np.savez_compressed(m, image=x.astype(np.float32) if x.dtype == np.float64 else x, bad=np.packbits(bad))
        time.sleep(0.3)
        with lock:
            failed_in_a_row = 0
        return row, (m.getvalue(), json.dumps(dict(number=row["number"], id=row["id"], shape=x.shape, files=names, label=text))), None
    except Exception as e:
        with lock:
            failed_in_a_row += 1
        return row, None, repr(e)[:300]


def main(out, release, srcs, threads, *only):
    for src in srcs.split(","):   # one camera after the other
        collect(out, release, src, threads, *only)


def collect(out, release, src, threads, *only):
    start = next((int(a[1:]) for a in only if a.startswith("+")), 0)   # +4 starts at the fifth pack
    only = [a for a in only if not a.startswith("+")]
    os.makedirs(out, exist_ok=True)
    rows = [r for r in csv.DictReader(open("catalog/views-strong.csv")) if r["src"] == src and (not only or r["number"] in only)]
    errors = {}
    for p in range(0, len(rows), PACK):
        if not only and p // PACK < start:
            continue
        t, path = time.time(), f"{out}/{'probe' if only else 'originals'}-{src}-{p // PACK:02d}.tar"
        labels = tarfile.open(path.replace(".tar", "-labels.tar.gz"), "w:gz")
        with tarfile.open(path, "w") as tar, labels, cf.ThreadPoolExecutor(int(threads)) as ex:
            for row, got, err in ex.map(one, rows[p:p + PACK]):
                if err:
                    errors[row["number"]] = err
                    print(row["number"], err, flush=True)
                    continue
                for f, name, b in ((tar, f"{int(row['number']):04d}.npz", got[0]), (labels, f"{int(row['number']):04d}.json", got[1].encode())):
                    info = tarfile.TarInfo(name)
                    info.size = len(b)
                    f.addfile(info, io.BytesIO(b))
        subprocess.run(["bash", "scripts/views/room.sh"], check=True)
        subprocess.run(["gh", "release", "upload", release, path, path.replace(".tar", "-labels.tar.gz"), "--clobber"], check=True)
        print(src, min(p + PACK, len(rows)), "of", len(rows), f"{time.time() - t:.0f} s, {os.path.getsize(path) / 1e6:.0f} MB, failed so far {len(errors)}", flush=True)
        os.remove(path)
        if failed_in_a_row >= GIVE_UP:
            raise SystemExit("Three files in a row failed, stopped")
    print("failed", errors)


if __name__ == "__main__":
    main(*sys.argv[1:])
