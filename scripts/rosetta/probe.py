# Tries candidate addresses for the Rosetta approach volumes (ESA PSA over https and ftp, its TAP service, NASA's Small Bodies Node) and prints what each answers.
# usage: probe.py
import re, urllib.error, urllib.parse, urllib.request

UAS = {"tool": "mudarkroom (github.com/Raellabot/mudarkroom)", "browser": "Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/124.0 Safari/537.36"}
NV = "RO-C-NAVCAM-2-PRL-MTP005-V1.0"
URLS = [
    "https://archives.esac.esa.int/psa/ftp/",
    "https://archives.esac.esa.int/psa/ftp/INTERNATIONAL-ROSETTA-MISSION/",
    f"https://archives.esac.esa.int/psa/ftp/INTERNATIONAL-ROSETTA-MISSION/NAVCAM/{NV}/",
    f"ftp://psa.esac.esa.int/pub/mirror/INTERNATIONAL-ROSETTA-MISSION/NAVCAM/",
    f"ftp://psa.esac.esa.int/pub/mirror/INTERNATIONAL-ROSETTA-MISSION/NAVCAM/{NV}/",
    "ftp://psa.esac.esa.int/pub/mirror/INTERNATIONAL-ROSETTA-MISSION/OSIRIS/",
    f"https://pds-smallbodies.astro.umd.edu/holdings/{NV.lower()}/",
    f"https://pdssbn.astro.umd.edu/holdings/{NV.lower()}/",
    "https://sbnarchive.psi.edu/pds3/rosetta/",
    "https://pds-smallbodies.astro.umd.edu/data_sb/missions/rosetta/index.shtml",
]
TAP = "https://archives.esac.esa.int/psa-tap/tap/sync"
QUERIES = [
    "SELECT TOP 3 * FROM epn_core WHERE instrument_name LIKE '%NAVCAM%'",
    "SELECT instrument_name, COUNT(*) AS n FROM epn_core WHERE time_min > 2456842 AND time_min < 2456876 GROUP BY instrument_name",
]


def show(url, ua):
    try:
        req = urllib.request.Request(url, headers={"User-Agent": UAS[ua]})
        with urllib.request.urlopen(req, timeout=120) as r:
            b = r.read(400000).decode("latin1", "replace")
            ls = re.findall(r'href="([^"?#]+)"', b) or b.splitlines()
            print(f"OK  [{ua}] {url} {len(b)}B entries {len(ls)}: {ls[:40]}", flush=True)
            return True
    except urllib.error.HTTPError as e:
        print(f"ERR [{ua}] {url} {e.code} {dict(e.headers).get('WWW-Authenticate', '')} {e.read(300)[:300]!r}", flush=True)
    except Exception as e:
        print(f"ERR [{ua}] {url} {repr(e)[:200]}", flush=True)
    return False


def main():
    for u in URLS:
        if not show(u, "tool"):
            show(u, "browser")
    for q in QUERIES:
        url = TAP + "?" + urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q))
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": UAS["tool"]}), timeout=300) as r:
                print("TAP", q, "\n", r.read(20000).decode("latin1", "replace")[:20000], flush=True)
        except urllib.error.HTTPError as e:
            print("TAP ERR", q, e.code, e.read(800)[:800], flush=True)
        except Exception as e:
            print("TAP ERR", q, repr(e)[:200], flush=True)


if __name__ == "__main__":
    main()
