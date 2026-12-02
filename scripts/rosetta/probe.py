# Looks around ESA's and NASA's Rosetta archives for the July-August 2014 approach volumes (NAVCAM and OSIRIS) and prints folder layouts, index heads and a sample data header.
# usage: probe.py
import re, sys, urllib.error, urllib.request

UA = "mudarkroom (github.com/Raellabot/mudarkroom)"
ROOTS = ["https://archives.esac.esa.int/psa/ftp/INTERNATIONAL-ROSETTA-MISSION/NAVCAM/", "https://archives.esac.esa.int/psa/ftp/INTERNATIONAL-ROSETTA-MISSION/OSIRIS/", "https://pds-smallbodies.astro.umd.edu/holdings/"]
WANT = re.compile(r"(MTP00[3-6]|-M0[3-6]-|PRL)", re.I)


def get(url, n=None):
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    if n:
        req.add_header("Range", f"bytes=0-{n - 1}")
    with urllib.request.urlopen(req, timeout=120) as r:
        return r.read() if not n else r.read(n)


def links(url):
    try:
        return [l for l in re.findall(r'href="([^"?#]+)"', get(url).decode("latin1")) if not l.startswith(("/", "http", "..")) or l.startswith(url)]
    except Exception as e:
        print("  !", url, repr(e)[:120], flush=True)
        return []


def walk(url, depth, show=8):
    ls = links(url)
    print(f"{url}  ({len(ls)} entries) e.g. {ls[:show]}", flush=True)
    if depth:
        for d in [l for l in ls if l.endswith("/")][:4]:
            walk(url + d.rsplit("/", 2)[-2] + "/" if d.startswith("http") else url + d, depth - 1, show)


def volume(url):
    print("\n=== volume", url, flush=True)
    walk(url, 0, 30)
    for idx in ("INDEX/", "index/"):
        ls = links(url + idx)
        if ls:
            print(" index files", ls, flush=True)
            for f in ls:
                if f.upper().endswith(".LBL"):
                    print(get(url + idx + f, 6000).decode("latin1")[:6000], flush=True)
                if f.upper().endswith(".TAB"):
                    t = get(url + idx + f).decode("latin1").splitlines()
                    print(f" {f}: {len(t)} rows", flush=True)
                    for line in t[:4] + t[-2:]:
                        print("  ", line[:600], flush=True)
            break
    for d in ("DATA/", "data/"):
        if links(url + d):
            walk(url + d, 3)
            first = url + d
            for _ in range(5):
                ls = links(first)
                sub = [l for l in ls if l.endswith("/")]
                files = [l for l in ls if not l.endswith("/")]
                if files:
                    print(" sample files", files[:6], flush=True)
                    for f in files[:3]:
                        try:
                            print(" header of", f, get(first + f, 3000).decode("latin1", "replace")[:3000], flush=True)
                        except Exception as e:
                            print("  !", repr(e)[:120])
                    break
                if not sub:
                    break
                first = first + sub[0]
            break


def main():
    for root in ROOTS:
        ls = links(root)
        print("\n##", root, len(ls), "entries", flush=True)
        hits = [l for l in ls if ("ROSETTA" in root.upper() or "RO-C" in l.upper() or "RO_C" in l.upper()) and (WANT.search(l) or "NAVCAM" in l.upper() or "OSI" in l.upper())]
        print(" candidates", hits[:200], flush=True)
        for h in hits:
            u = h.upper()
            if ("NAVCAM" in root.upper() or "NAVCAM" in u) and ("MTP005" in u or "MTP006" in u):
                volume(root + h if not h.startswith("http") else h)
            elif ("OSIRIS" in root.upper() or "OSINAC" in u) and "NAC" in u and ("-M05-" in u or "-M06-" in u):
                volume(root + h if not h.startswith("http") else h)


if __name__ == "__main__":
    main()
