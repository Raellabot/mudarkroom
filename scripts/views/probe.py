# Looks at how ESA's archive serves files: what a VMC product holds, and whether single files can be read in part.
import csv, io, sys, time, urllib.request, zipfile

UA = "mudarkroom (github.com/Raellabot/mudarkroom)"


def get(url, span=None):
    h = {"User-Agent": UA, **({"Range": f"bytes={span}"} if span else {})}
    t = time.time()
    with urllib.request.urlopen(urllib.request.Request(url, headers=h), timeout=300) as r:
        b = r.read(60_000_000)
        print(r.status, len(b), f"{time.time() - t:.1f} s", url[:200], flush=True)
        return b


rows = {r["number"]: r for r in csv.DictReader(open("catalog/views-strong.csv"))}
for n in ("610", "677"):
    z = zipfile.ZipFile(io.BytesIO(get(rows[n]["url"])))
    for i in z.infolist():
        print("  ", i.filename, i.file_size)
        if i.filename.upper().endswith(".LBL"):
            print(z.read(i).decode("latin1")[:6000])
base = "https://archives.esac.esa.int/psa/ftp/INTERNATIONAL-ROSETTA-MISSION/OSINAC/RO-C-OSINAC-3-ESC3-67PCHURYUMOV-M19-V4.0/DATA/IMG/"
for u, s in ((base, None), (base + "N20150805T120138547ID30F22.IMG", "0-16804351"), (base + "N20150805T120138547ID30F22.IMG", "33581568-37775871")):
    try:
        print(get(u, s)[:300])
    except Exception as e:
        print(u, repr(e))
