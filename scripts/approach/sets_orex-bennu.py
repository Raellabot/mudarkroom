# Writes the OSIRIS-REx Bennu approach list: PolyCam calibrated (I/F) frames Oct 23 to Nov 28, 2018, at most one every 8 minutes; Dec 1 and 2 left out (Bennu overfills the frame).
# usage: sets_orex-bennu.py OUT.csv
import csv, re, sys, urllib.request

ROOT = "https://sbnarchive.psi.edu/pds4/orex/orex.ocams/data_calibrated/approach/"
UA = "mudarkroom (github.com/Raellabot/mudarkroom)"
FIRST, LAST, GAP_S = "2018-10-23", "2018-11-29", 480


def main(out):
    html = urllib.request.urlopen(urllib.request.Request(ROOT, headers={"User-Agent": UA}), timeout=600).read().decode("latin1")
    names = sorted(set(re.findall(r'href="(\d{8}T\d{6}S\d+_pol_iofL2pan\.fits)"', html)))
    rows, last = [], None
    for n in names:
        d, t = n[:8], n[9:15]
        iso = f"{d[:4]}-{d[4:6]}-{d[6:]}T{t[:2]}:{t[2:4]}:{t[4:]}"
        if not FIRST <= iso[:10] < LAST:
            continue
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
