# Prints the build matrix: one job per pack of originals, with the target ids and numbers it holds. Packs are 40 frames of one camera in the order of catalog/views-strong.csv.
import csv, json, os, re

PACK = 40
rows, count, where = list(csv.DictReader(open("catalog/views-strong.csv"))), {}, {}
for r in rows:
    i = count.get(r["src"], 0)
    count[r["src"]] = i + 1
    where[int(r["number"])] = f"{r['src']}-{i // PACK:02d}"
packs = {}
for t in os.environ.get("ONLY", "").split() or [l.strip() for l in open(os.environ["BATCH"]) if l.strip() and not l.startswith("#")]:
    assert re.fullmatch(r"[a-z0-9-]+", t), "bad target id: " + t
    n = int(re.match(r"v(\d{4})", json.load(open(f"build/targets/{t}.json"))["source"]["frames"][0]["cache"]).group(1))
    if not os.environ.get("CAMERA") or where[n].startswith(os.environ["CAMERA"]):
        packs.setdefault(where[n], []).append((n, t))
print("matrix=" + json.dumps({"include": [{"pack": p, "numbers": " ".join(str(n) for n, _ in v), "targets": " ".join(t for _, t in v)} for p, v in sorted(packs.items())]}))
