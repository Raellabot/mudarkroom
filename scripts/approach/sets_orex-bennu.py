# Writes the OSIRIS-REx Bennu approach list: PolyCam calibrated (I/F) frames Oct 23 to Nov 28, 2018, short exposures only (the long ones are satellite searches with Bennu blown out), at most one every 8 minutes; Dec 1 and 2 left out (Bennu overfills the frame).
# usage: sets_orex-bennu.py OUT.csv
import csv, re, sys, time, urllib.request
from concurrent.futures import ThreadPoolExecutor

ROOT = "https://sbnarchive.psi.edu/pds4/orex/orex.ocams/data_calibrated/approach/"
UA = "mudarkroom (github.com/Raellabot/mudarkroom)"
FIRST, LAST, GAP_S = "2018-10-23", "2018-11-29", 480
MAX_EXP_MS = 20  # Bennu frames are 2 to 3 ms; 5 s frames are satellite searches


# Exposure time in ms from the first two FITS header blocks (only those bytes are read)
def exposure(n):
    for i in range(4):
        try:
            req = urllib.request.Request(ROOT + n, headers={"User-Agent": UA, "Range": "bytes=0-8639"})
            with urllib.request.urlopen(req, timeout=120) as r:
                head = r.read(8640).decode("latin1")
            m = re.search(r"EXPTIME\s*=\s*([\d.]+)", head)
            return float(m.group(1)) if m else None
        except Exception:
            time.sleep(3 * (i + 1))
    return None


def main(out):
    html = urllib.request.urlopen(urllib.request.Request(ROOT, headers={"User-Agent": UA}), timeout=600).read().decode("latin1")
    names = sorted(set(re.findall(r'href="(\d{8}T\d{6}S\d+_pol_iofL2pan\.fits)"', html)))
    names = [n for n in names if FIRST <= f"{n[:4]}-{n[4:6]}-{n[6:8]}" < LAST]
    with ThreadPoolExecutor(24) as ex:
        exp = dict(zip(names, ex.map(exposure, names)))
    short = [n for n in names if exp[n] is not None and exp[n] <= MAX_EXP_MS]
    print("in window", len(names), "short exposures", len(short), "unread", sum(v is None for v in exp.values()), flush=True)
    rows, last = [], None
    for n in short:
        d, t = n[:8], n[9:15]
        iso = f"{d[:4]}-{d[4:6]}-{d[6:]}T{t[:2]}:{t[2:4]}:{t[4:]}"
        s = int(t[:2]) * 3600 + int(t[2:4]) * 60 + int(t[4:])
        if last and last[0] == iso[:10] and s - last[1] < GAP_S:
            continue
        last = (iso[:10], s)
        u = ROOT + n
        rows.append(dict(label=n[:19], time=iso, caption="OSIRIS-REx PolyCam at Bennu", kind="fits", red=u, green=u, blue=u))
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print("polycam frames", len(names), "picked", len(rows), rows[0]["time"], rows[-1]["time"], flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
