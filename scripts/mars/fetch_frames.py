# Downloads rover frames listed in a utc,url csv (NASA raw image hosts only) into a folder, numbered in time order.
import csv, os, sys, time, urllib.parse, urllib.request
ALLOWED = {"mars.nasa.gov", "mars.jpl.nasa.gov"}
src, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
rows = sorted(csv.DictReader(open(src)), key=lambda r: r["utc"])
bad = 0
for i, r in enumerate(rows):
    host = urllib.parse.urlparse(r["url"]).hostname
    if host not in ALLOWED:
        sys.exit(f"host not allowed: {host}")
    dest = os.path.join(out, f"{i:03d}.jpg")
    for attempt in range(4):
        try:
            req = urllib.request.Request(r["url"], headers={"User-Agent": "mudarkroom-fetch/1.0"})
            data = urllib.request.urlopen(req, timeout=60).read()
            open(dest, "wb").write(data)
            print(i, r["utc"], len(data), flush=True)
            break
        except Exception as e:
            print(i, "retry", attempt, e, flush=True)
            time.sleep(5 * (attempt + 1))
    else:
        bad += 1
print("failed", bad)
