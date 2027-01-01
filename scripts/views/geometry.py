# Reads what OPUS says about each picked Voyager frame (time, filter, exposure, distances, which bodies are in view), one request at a time.
# usage: geometry.py OUT_DIR RELEASE
import csv, json, os, subprocess, sys, time, urllib.request

out, release = sys.argv[1:3]
os.makedirs(out, exist_ok=True)
rows = [r for r in csv.DictReader(open("catalog/views-strong.csv")) if r["src"] == "voyager"]
miss = 0
with open(f"{out}/voyager-geometry.jsonl", "w") as f:
    for r in rows:
        url = f"https://opus.pds-rings.seti.org/opus/api/metadata/{r['id']}.json"
        for i in range(3):
            try:
                with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "mudarkroom (github.com/Raellabot/mudarkroom)"}), timeout=90) as q:
                    f.write(json.dumps({"number": r["number"], "id": r["id"], "meta": json.load(q)}) + "\n")
                miss = 0
                break
            except Exception as e:
                print(r["number"], r["id"], repr(e)[:200], flush=True)
                time.sleep(5 * (i + 1))
        else:
            miss += 1
            if miss == 3:
                raise SystemExit("Three frames in a row failed, stopped")
        time.sleep(0.3)
subprocess.run(["bash", "scripts/views/room.sh"], check=True)
subprocess.run(["gh", "release", "upload", release, f"{out}/voyager-geometry.jsonl", "--clobber"], check=True)
