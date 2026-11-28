# Writes the Dawn Vesta approach list: clear-filter frames from approach up to survey orbit (before Aug 11, 2011), satellite and moon searches left out; calibrated volume first, raw approach volume as fallback.
# usage: sets_dawn-vesta.py OUT.csv
import csv, datetime, re, sys, urllib.error, urllib.request

VOLUMES = ["https://sbnarchive.psi.edu/pds3/dawn/fc/DWNVFC2_1B", "https://sbnarchive.psi.edu/pds3/dawn/fc/DWNVFC2_1A"]
UA = "mudarkroom (github.com/Raellabot/mudarkroom)"
MAX_EXPOSURE_MS = 2000
LAST = "2011-08-11"


def get(url):
    with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": UA}), timeout=300) as r:
        return r.read()


def frames(root):
    lines = get(f"{root}/INDEX/INDEX.TAB").decode("latin1").splitlines()
    head = [h.strip() for h in lines[0].split(",")]
    rows, exps = [], {}
    for line in lines[1:]:
        v = [x.strip().strip('"').strip() for x in next(csv.reader([line]))]
        if len(v) != len(head):
            continue
        r = dict(zip(head, v))
        f = r["FILE_SPECIFICATION_NAME"]
        m = re.search(r"F(\d)[A-Z]\.LBL$", f)
        up = f.upper()
        if not f.startswith("/DATA/FITS/") or not m or m.group(1) != "1" or "_SAT" in up or "MOON" in up:
            continue
        exp = float(r["EXPOSURE_DURATION"].split()[0])  # the calibrated index adds a <millisecond> unit
        exps[round(exp)] = exps.get(round(exp), 0) + 1
        if exp > MAX_EXPOSURE_MS:
            continue
        t = r["START_TIME"]
        y, doy, rest = t[:4], int(t[5:8]), t[9:]
        iso = (datetime.date(int(y), 1, 1) + datetime.timedelta(doy - 1)).isoformat() + "T" + rest
        if iso[:10] >= LAST:
            continue
        name = f[:-4] + ".FIT"
        url = root + ("/DATA/FITS" + f[5:-4] + ".FIT" if root.endswith("_1B") else name)  # the calibrated volume keeps its FITS files one folder deeper (DATA/FITS/FITS/), as at Ceres
        rows.append(dict(label=r["PRODUCT_ID"], time=iso, caption="Dawn at Vesta", kind="fits", red=url, green=url, blue=url, exposure_ms=exp))
    print(root, "exposures ms:count", sorted(exps.items()), flush=True)
    return rows


def main(out):
    rows = []
    for root in VOLUMES:
        try:
            rows = frames(root)
        except urllib.error.HTTPError as e:
            print(root, "unavailable", e.code, flush=True)
            continue
        if rows:
            break
    rows.sort(key=lambda r: r["time"])
    seen, uniq = set(), []
    for r in rows:
        if r["label"] not in seen:
            seen.add(r["label"])
            uniq.append(r)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(uniq[0]))
        w.writeheader()
        w.writerows(uniq)
    print("dawn frames", len(uniq), uniq[0]["time"], uniq[-1]["time"], flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
