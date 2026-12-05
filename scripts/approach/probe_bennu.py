# Looks at a few OSIRIS-REx PolyCam approach frames a day (headers, brightness, blobs, small previews) to see why Oct 23 to Nov 1 frames don't find Bennu.
# usage: probe_bennu.py OUTDIR
import os, re, sys
import numpy as np
from PIL import Image
from scipy import ndimage
sys.path.insert(0, os.path.dirname(__file__))
from movie import get

ROOT = "https://sbnarchive.psi.edu/pds4/orex/orex.ocams/data_calibrated/approach/"
DAYS = ["2018-10-23", "2018-10-25", "2018-10-27", "2018-10-29", "2018-10-31", "2018-11-01", "2018-11-02", "2018-11-28"]


# FITS header cards and the first image array
def read(b):
    pos, cards = 0, []
    while True:
        c = b[pos:pos + 80].decode("latin1")
        cards.append(c)
        pos += 80
        if c[:8].strip() == "END":
            break
    hdr = {c[:8].strip(): c[10:].split("/")[0].strip().strip("'").strip() for c in cards if c[8:10] == "= "}
    pos = -(-pos // 2880) * 2880
    dims = [int(hdr[f"NAXIS{i}"]) for i in range(1, int(hdr["NAXIS"]) + 1)]
    dt = {16: ">i2", 32: ">i4", -32: ">f4", -64: ">f8"}[int(hdr["BITPIX"])]
    x = np.frombuffer(b, dtype=dt, count=int(np.prod(dims)), offset=pos).reshape(dims[::-1]).astype(np.float64)
    return cards, hdr, x


def main(out):
    os.makedirs(out, exist_ok=True)
    names = sorted(set(re.findall(r'href="(\d{8}T\d{6}S\d+_pol_iofL2pan\.fits)"', get(ROOT).decode("latin1"))))
    for day in DAYS:
        d = day.replace("-", "")
        todays = [n for n in names if n.startswith(d)]
        print("\n==", day, len(todays), "frames", flush=True)
        for n in todays[::max(1, len(todays) // 4)][:5]:
            try:
                cards, hdr, x = read(get(ROOT + n))
            except Exception as e:
                print(n, "error", repr(e)[:200])
                continue
            keep = [c.rstrip() for c in cards if re.search(r"EXP|TARGET|DIST|RANGE|FILTER|FOCUS|TFOCUS|INSTRUME|BUNIT|SATUR|POINT|RA_|DEC_|ANG|PHASE|SCALE|CALIB", c[:8])]
            f = np.where(np.isfinite(x), x, 0)
            med = float(np.median(f))
            s = ndimage.gaussian_filter(f - med, 1.5)
            lab, k = ndimage.label(s > 0.3 * s.max())
            sizes = sorted(ndimage.sum(np.ones_like(s), lab, range(1, k + 1)), reverse=True)[:5] if k else []
            print(n, x.shape, "median %.3g p99 %.3g p99.99 %.3g max %.3g" % (med, np.percentile(f, 99), np.percentile(f, 99.99), f.max()), "blobs", k, [int(v) for v in sizes])
            for c in keep:
                print("   ", c)
            v = np.clip((f - med) / max(np.percentile(f, 99.995) - med, 1e-12), 0, 1)
            Image.fromarray((np.sqrt(v) * 255).astype(np.uint8)).resize((256, 256), Image.BILINEAR).save(os.path.join(out, n[:19] + ".png"))


if __name__ == "__main__":
    main(sys.argv[1])
