# Downloads the exact spacecraft frames behind the six Cosmicomicosmos story photos and keeps them as small float arrays plus their labels, to look at before building.
# usage: probe.py OUTDIR [quick]  (quick leaves out the search through the Ryugu day bundles)
import gzip, json, os, re, sys, tarfile, urllib.request, zipfile
from datetime import datetime, timedelta
import io
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "approach"))
import movie

OPUS = "https://opus.pds-rings.seti.org/holdings/volumes/"
LORRI = OPUS + "NHxxLO_xxxx/NHPELO_2001/data/20150713_029912/lor_{}_0x630_sci.fit"
FRAMES = {
    "vesta": ("fits", "https://sbnarchive.psi.edu/pds3/dawn/fc/DWNVFC2_1B/DATA/FITS/2011123_APPROACH/2011198_OPNAV_017/FC21B0002986_11198045146F1B.FIT"),
    "comet": ("zip", "https://psa.esa.int/psa-tap/data?retrieval_access=DIRECT&retrieval_type=PRODUCT&tapclient=EPN-TAP&id=RO-C-OSINAC-3-PRL-67PCHURYUMOV-M06-V1.0:DATA:N20140803T131934594ID30F82"),
    "pluto-1": ("fits", LORRI.format("0299127143")),
    "pluto-2": ("fits", LORRI.format("0299127173")),
    "pluto-3": ("fits", LORRI.format("0299127095")),
    "pluto-4": ("fits", LORRI.format("0299127065")),
}
GALILEO = "1990-12-12T00:42"
JAXA = "https://data.darts.isas.jaxa.jp/pub/hayabusa2/onc_bundle/data/v03c/data_calibrated_l2c/"
RYUGU_T0, RYUGU_H = datetime(2018, 6, 23, 11, 12, 50), 7.6326


def keep(out, name, a, head=""):
    with gzip.open(os.path.join(out, name + ".npy.gz"), "wb", 4) as f:
        np.save(f, np.asarray(a, np.float32))
    open(os.path.join(out, name + ".txt"), "w").write(head)
    print(name, a.shape, float(np.nanmin(a)), float(np.nanmax(a)), flush=True)


def ryugu(out):
    req = lambda u: urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": movie.UA}), timeout=900)
    names = sorted(set(re.findall(r'href="([^"?#/]+\.tgz)"', req(JAXA).read().decode("latin1"))))
    seen = []
    for b in [n for n in names if n[:8] in ("20180623", "20180625", "20180628", "20180629", "20180630", "20180701")]:
        path = "/tmp/" + b
        with req(JAXA + b) as r, open(path, "wb") as fh:
            while chunk := r.read(1 << 20):
                fh.write(chunk)
        with tarfile.open(path) as tf:
            for m in tf.getmembers():
                g = re.search(r"hyb2_onc_(\d{8})_(\d{6})_t([a-z0-9]+)f_l2c\.fits?$", m.name)
                if not g or not m.isfile():
                    continue
                t = datetime.strptime(g[1] + g[2], "%Y%m%d%H%M%S")
                turns = (t - RYUGU_T0) / timedelta(hours=RYUGU_H)
                off = turns - round(turns)
                seen.append([m.name.rsplit("/", 1)[-1], g[3], round(off, 3)])
                if g[3] == "v" and abs(off) < 0.045:
                    data = tf.extractfile(m).read()
                    keep(out, "ryugu-" + g[1] + "-" + g[2], movie.fits(data), data[:28800].decode("latin1"))
        os.remove(path)
    json.dump(seen, open(os.path.join(out, "ryugu-list.json"), "w"))


def main(out):
    os.makedirs(out, exist_ok=True)
    for name, (kind, url) in FRAMES.items():
        try:
            _, b = movie.fetch(url)
            head = b[:60000].decode("latin1")
            if kind == "zip":
                z = zipfile.ZipFile(io.BytesIO(b))
                print(name, z.namelist(), flush=True)
                movie.LABEL.clear()
                a = movie.zipped(b)
                head = movie.LABEL.get("text", "")[:60000]
            else:
                a = movie.fits(b)
            keep(out, name, a, head)
        except Exception as e:
            print("FAILED", name, repr(e)[:300], flush=True)
    import csv
    row = next(r for r in csv.DictReader(open(os.path.join(HERE, "..", "..", "catalog", "galileo-earth-1990.csv"))) if r["time"].startswith(GALILEO))
    print(row, flush=True)
    for c in ("red", "green", "blue"):
        try:
            _, b = movie.fetch(row[c])
            keep(out, "earth-" + c, movie.vicar(b), b[:20000].decode("latin1"))
        except Exception as e:
            print("FAILED", c, repr(e)[:300], flush=True)
    if "quick" in sys.argv[2:]:
        return
    try:
        ryugu(out)
    except Exception as e:
        print("FAILED ryugu", repr(e)[:300], flush=True)


main(sys.argv[1])
