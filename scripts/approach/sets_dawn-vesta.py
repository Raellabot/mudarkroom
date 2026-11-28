# Writes the Dawn Vesta approach list: clear-filter frames from approach up to survey orbit (before Aug 11, 2011), satellite and moon searches left out; calibrated volume first, raw approach volume as fallback.
# usage: sets_dawn-vesta.py OUT.csv
import csv, datetime, re, sys, urllib.error, urllib.request

VOLUMES = ["https://sbnarchive.psi.edu/pds3/dawn/fc/DWNVFC2_1B", "https://sbnarchive.psi.edu/pds3/dawn/fc/DWNVFC2_1A"]
UA = "mudarkroom (github.com/Raellabot/mudarkroom)"
MAX_EXPOSURE_MS = 100  # leaves out the 1.5 s navigation frames, where Vesta is overexposed
LAST = "2011-08-11"


def get(url):
    with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": UA}), timeout=300) as r:
        return r.read()


LISTS = {}


# The folder listing, cached; empty when the folder isn't there.
def listing(folder):
    if folder not in LISTS:
        try:
            LISTS[folder] = re.findall(r'href="([^"?#]+)"', get(folder + "/").decode("latin1"))
        except urllib.error.HTTPError:
            LISTS[folder] = []
    return LISTS[folder]


# Finds a frame's FITS file: the index path, or one folder deeper (DATA/FITS/FITS/, as at Ceres), matched by product stem in the folder listing.
def locate(root, f):
    d, stem = f.rsplit("/", 1)
    stem = stem.split("_")[0].upper()
    for folder in (root + d, root + "/DATA/FITS" + d[5:], root + d.replace("/DATA/FITS/", "/DATA/")):
        hits = sorted({l.rsplit("/", 1)[-1] for l in listing(folder) if l.rsplit("/", 1)[-1].upper().startswith(stem) and l.upper().endswith((".FIT", ".FITS", ".FIT.GZ"))})
        if hits:
            return folder + "/" + hits[-1]
    return None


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
        url = locate(root, f)
        if not url:
            continue
        rows.append(dict(label=r["PRODUCT_ID"], time=iso, caption="Dawn at Vesta", kind="fits", red=url, green=url, blue=url, exposure_ms=exp))
    print(root, "exposures ms:count", sorted(exps.items()), "folders found", sum(bool(v) for v in LISTS.values()), "of", len(LISTS), flush=True)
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
