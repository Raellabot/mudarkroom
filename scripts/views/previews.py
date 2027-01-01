# Fetches the archives' own previews of the listed frames, at most 480 pixels wide, and packs them in tars of 500 that go to a release as they fill.
# usage: previews.py OUT_DIR RELEASE THREADS LIST SOURCE [SOURCE ...]
import concurrent.futures as cf, csv, io, json, os, subprocess, sys, tarfile, threading, time, urllib.error, urllib.request
from PIL import Image

UA = "mudarkroom (github.com/Raellabot/mudarkroom)"
SIDE, PACK, GIVE_UP = 480, 150, 3
failed_in_a_row, lock = 0, threading.Lock()


# Three tries at most; a frame the archive refuses or lacks is not asked for again.
def fetch(url):
    for i in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": UA}), timeout=90) as r:
                return r.read()
        except Exception as e:
            if i == 2 or (isinstance(e, urllib.error.HTTPError) and e.code in (400, 401, 403, 404)):
                raise
            time.sleep(6 * (i + 1))


# Once three frames in a row have failed, the rest of the list is left alone.
def one(row):
    global failed_in_a_row
    if failed_in_a_row >= GIVE_UP:
        return row["key"], None, "stopped"
    try:
        im = Image.open(io.BytesIO(fetch(row["url"]))).convert("RGB")
        im.thumbnail((SIDE, SIDE), Image.LANCZOS)
        m = io.BytesIO()
        im.save(m, "JPEG", quality=86)
        time.sleep(0.15)
        with lock:
            failed_in_a_row = 0
        return row["key"], m.getvalue(), None
    except Exception as e:
        with lock:
            failed_in_a_row += 1
        return row["key"], None, repr(e)[:200]


def main(out, release, threads, listing, *sources):
    os.makedirs(out, exist_ok=True)
    rows, errors = list(csv.DictReader(open(f"catalog/{listing}.csv"))), {}
    for src in sources:
        part = [r for r in rows if r["src"] == src]
        for p in range(0, len(part), PACK):
            path, t = f"{out}/{listing}-{src}-{p // PACK:02d}.tar", time.time()
            with tarfile.open(path, "w") as tar, cf.ThreadPoolExecutor(int(threads)) as ex:
                for key, b, err in ex.map(one, part[p:p + PACK]):
                    if err:
                        errors[key] = err
                        continue
                    info = tarfile.TarInfo(key + ".jpg")
                    info.size = len(b)
                    tar.addfile(info, io.BytesIO(b))
            subprocess.run(["gh", "release", "upload", release, path, "--clobber"], check=True)
            os.remove(path)
            print(src, min(p + PACK, len(part)), "of", len(part), f"{time.time() - t:.0f} s", "failed so far", len(errors), flush=True)
            if failed_in_a_row >= GIVE_UP:
                raise SystemExit(f"Three frames in a row failed, stopped: {list(errors.items())[:4]}")
    path = f"{out}/errors-{listing}-{'-'.join(sources)}.json"
    json.dump(errors, open(path, "w"))
    subprocess.run(["gh", "release", "upload", release, path, "--clobber"], check=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
