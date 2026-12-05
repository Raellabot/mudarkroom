# Writes the Hayabusa2 Ryugu approach list: ONC-T v-filter frames Jun 5 to 27, 2018, from JAXA DARTS. Calibrated (l2c) day bundles are downloaded and unpacked to /tmp/hyb2, and the list points at the local files.
# usage: sets_hayabusa2-ryugu.py OUT.csv
import csv, os, re, sys, tarfile, urllib.request

BASE = "https://data.darts.isas.jaxa.jp/pub/hayabusa2/onc_bundle/data/v03c/"
UA = "mudarkroom (github.com/Raellabot/mudarkroom)"
WORK = "/tmp/hyb2"


def get(url):
    return urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": UA}), timeout=900)


def main(out):
    os.makedirs(WORK, exist_ok=True)
    folder = "data_calibrated_l2c"
    html = get(BASE + folder + "/").read().decode("latin1")
    bundles = sorted(set(b for b in re.findall(r'href="([^"?#/]+\.tgz)"', html) if "20180605" <= b[:8] <= "20180627"))
    print("bundles", bundles, flush=True)
    rows = []
    for b in bundles:
        path = os.path.join(WORK, b)
        with get(BASE + folder + "/" + b) as r, open(path, "wb") as fh:
            while chunk := r.read(1 << 20):
                fh.write(chunk)
        with tarfile.open(path) as tf:
            members = [m for m in tf.getmembers() if m.isfile() and re.search(r"hyb2_onc_\d{8}_\d{6}_tvf_l2c\.fits?$", m.name) and ".." not in m.name and not m.name.startswith("/")]
            for m in members:
                m.name = os.path.basename(m.name)
                tf.extract(m, WORK, filter="data")
                n = m.name
                d, t = n.split("_")[2], n.split("_")[3]
                u = "file://" + os.path.join(WORK, n)
                rows.append(dict(label=n.split("_l2c")[0], time=f"{d[:4]}-{d[4:6]}-{d[6:]}T{t[:2]}:{t[2:4]}:{t[4:]}", caption="Hayabusa2 at Ryugu", kind="fits", red=u, green=u, blue=u))
        os.remove(path)
        print(b, "frames so far", len(rows), flush=True)
    rows.sort(key=lambda r: r["time"])
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print("hayabusa2 frames", len(rows), rows[0]["time"], rows[-1]["time"], flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
