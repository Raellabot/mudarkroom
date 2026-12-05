# Juno's Jupiter approach movie (Jun 12 to 29, 2016): stitches each JunoCam color swath's framelets into a strip of sky, lines up the three colors on Jupiter, crops around it so the moons show, and writes the movies with ffmpeg.
# usage: juno_jupiter.py OUTDIR
import json, os, re, subprocess, sys, time, urllib.error, urllib.request
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime
import io
import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scout"))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "voyager"))
from approach_scout import parse_label
from approach import font, movie
from movie import pds3

VOL = "https://planetarydata.jpl.nasa.gov/img/data/juno/JNOJNC_0001/"
UA = "mudarkroom (github.com/Raellabot/mudarkroom)"
H = 128  # framelet height in rows
CCD_ROW = {"BLUE": 291, "GREEN": 457, "RED": 631, "METHANE": 1158}  # first row of each filter strip on the detector (rough; colors are lined up on Jupiter afterwards)
CANVAS, CLOSE, FPS = 1080, 160, 12
FIRST, LAST = "2016-06-12", "2016-06-30"


def get(url, tries=4):
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": UA}), timeout=300) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404 or i == tries - 1:
                raise
            time.sleep(5 * (i + 1))
        except Exception:
            if i == tries - 1:
                raise
            time.sleep(5 * (i + 1))


# Color RDR swaths in the window, from the volume's index table.
def products():
    table, recbytes, cols = parse_label(get(VOL + "INDEX/INDEX.LBL").decode("latin-1"))
    rows = []
    for line in get(VOL + "INDEX/" + (table or "INDEX.TAB")).decode("latin-1").splitlines():
        r = {c["NAME"]: line[c["START_BYTE"] - 1:c["START_BYTE"] - 1 + c["BYTES"]].strip().strip('"').strip() for c in cols if "START_BYTE" in c}
        if r.get("STANDARD_DATA_PRODUCT_ID") == "JUNOCAM-RDR" and re.search(r"_\d\dC\d+_", r.get("PRODUCT_ID", "")) and FIRST <= r["START_TIME"][:10] < LAST:
            rows.append(dict(pid=r["PRODUCT_ID"], time=r["START_TIME"], lbl=VOL + r["FILE_SPECIFICATION_NAME"]))
    return sorted(rows, key=lambda r: r["time"])


# Framelets of one swath: {filter: array (frames, 128, 1648)} and the label values used.
def framelets(p):
    text = get(p["lbl"]).decode("latin-1")
    filt = re.findall(r"(BLUE|GREEN|RED|METHANE)", re.search(r"FILTER_NAME\s*=\s*[({]([^)}]*)[)}]", text).group(1))
    delay = float((re.search(r"INTERFRAME_DELAY\s*=\s*([\d.]+)", text) or [0, "nan"])[1])
    m = re.search(r'\^IMAGE\s*=\s*\(?\s*"([^"]+)"', text)
    img = p["lbl"].rsplit("/", 1)[0] + "/" + (m.group(1) if m else p["pid"] + ".IMG")
    a = raw16(get(img), text)
    n = a.shape[0] // (H * len(filt))
    a = a[:n * H * len(filt)].reshape(n, len(filt), H, a.shape[1])
    return {f: a[:, i] - np.median(a[:, i], axis=0) for i, f in enumerate(filt)}, dict(  # each pixel's median over the swath taken out: sky level and hot pixels go, Jupiter and moons (in a few framelets) stay
        filters=filt, delay=delay, frames=n, width=a.shape[-1])


# The detached 16-bit image; byte order picked by which reading has a dark sky (the label's type doesn't say for sure).
def raw16(b, text):
    nl = int(re.search(r"\bLINES\s*=\s*(\d+)", text).group(1))
    ns = int(re.search(r"LINE_SAMPLES\s*=\s*(\d+)", text).group(1))
    big = np.frombuffer(b, dtype=">u2", count=nl * ns).reshape(nl, ns)
    little = big.byteswap().view(">u2")
    a = big if np.median(big) <= np.median(little) else little
    return a.astype(np.float32)


# Jupiter in one filter: the framelet holding most of the brightest blob, and the blob's centroid row and column in it.
def find(fr):
    s = ndimage.gaussian_filter(fr, (0, 1.5, 1.5))
    peak = s.reshape(len(fr), -1).max(1)
    k = int(np.argmax(peak))
    m = s[k] > 0.3 * peak[k]
    lab, nb = ndimage.label(m)
    if nb == 0:
        return None
    sizes = ndimage.sum(m, lab, range(1, nb + 1))
    keep = lab == 1 + int(np.argmax(sizes))
    r, c = ndimage.center_of_mass(np.where(keep, fr[k], 0))
    return dict(k=k, r=float(r), c=float(c), peak=float(peak[k]), area=int(keep.sum()))


# Step between frames in rows, from Jupiter showing up in two neighboring framelets of one filter (positive: the scene moves toward lower rows).
def overlap_step(fr, j):
    best = []
    c0, c1 = max(0, int(j["c"]) - 40), int(j["c"]) + 40
    for k in (j["k"] - 1, j["k"]):
        if k < 0 or k + 1 >= len(fr):
            continue
        a, b = fr[k][:, c0:c1], fr[k + 1][:, c0:c1]
        for s in list(range(80, 128)) + list(range(-127, -79)):
            x, y = (a[s:], b[:H - s]) if s > 0 else (a[:H + s], b[-s:])
            if x.size < 200 or max(x.max(), y.max()) < 0.2 * j["peak"]:
                continue
            x, y = x.ravel() - x.mean(), y.ravel() - y.mean()
            cc = float((x * y).sum() / (np.sqrt((x * x).sum() * (y * y).sum()) + 1e-9))
            best.append((cc, s))
    if not best:
        return None
    cc, s = max(best)
    return s if cc > 0.8 else None


def measure(p):
    try:
        fr, info = framelets(p)
        js = {f: find(fr[f]) for f in ("BLUE", "GREEN", "RED")}
        steps = [overlap_step(fr[f], js[f]) for f in js if js[f]]
        return dict(pid=p["pid"], delay=info["delay"], js=js, steps=[s for s in steps if s is not None], frames=info["frames"])
    except Exception as e:
        return dict(pid=p["pid"], error=repr(e)[:300])


# Lays one filter's framelets onto rows of sky (row = detector row + frame number x step), averaging where neighbors overlap.
def strip(fr, step, ccd):
    n, _, w = fr.shape
    off = [int(round(ccd + k * step)) for k in range(n)]
    lo, hi = min(off), max(off) + H
    acc, cnt = np.zeros((hi - lo, w), np.float32), np.zeros((hi - lo, 1), np.float32)
    for k in range(n):
        acc[off[k] - lo:off[k] - lo + H] += fr[k]
        cnt[off[k] - lo:off[k] - lo + H] += 1
    return acc / np.maximum(cnt, 1), lo


# Red and blue moved onto green by the sub-pixel shift that best matches Jupiter (centroids alone leave colored fringes on a half-lit disk).
def register(cube, win=48):
    c = CANVAS // 2
    g = cube[c - win:c + win, c - win:c + win, 1]
    for i in (0, 2):
        x = cube[c - win:c + win, c - win:c + win, i]
        best, by, bx = -1e30, 0, 0
        cc = np.zeros((9, 9))
        for dy in range(-4, 5):
            for dx in range(-4, 5):
                v = float((np.roll(x, (dy, dx), (0, 1)) * g).sum())
                cc[dy + 4, dx + 4] = v
                if v > best:
                    best, by, bx = v, dy, dx
        fy = fx = 0.0
        if 0 < by + 4 < 8:  # parabola through the peak and its neighbors
            a, b, d = cc[by + 3, bx + 4], cc[by + 4, bx + 4], cc[by + 5, bx + 4]
            fy = 0.5 * (a - d) / (a - 2 * b + d) if a - 2 * b + d else 0.0
        if 0 < bx + 4 < 8:
            a, b, d = cc[by + 4, bx + 3], cc[by + 4, bx + 4], cc[by + 4, bx + 5]
            fx = 0.5 * (a - d) / (a - 2 * b + d) if a - 2 * b + d else 0.0
        cube[..., i] = ndimage.shift(cube[..., i], (by + fy, bx + fx), order=1, mode="constant")
    return cube


def build(args):
    p, step, out = args
    try:
        fr, info = framelets(p)
        planes, centers = {}, {}
        for f in ("RED", "GREEN", "BLUE"):
            s, lo = strip(fr[f], step, CCD_ROW[f])
            sm = ndimage.gaussian_filter(s, 1.5)
            m = sm > 0.3 * sm.max()
            lab, nb = ndimage.label(m)
            keep = lab == 1 + int(np.argmax(ndimage.sum(m, lab, range(1, nb + 1))))
            cy, cx = ndimage.center_of_mass(np.where(keep, s, 0))
            planes[f], centers[f] = s, (cy, cx)
        half = CANVAS // 2
        cube = np.zeros((CANVAS, CANVAS, 3), np.float32)
        for i, f in enumerate(("RED", "GREEN", "BLUE")):
            s = planes[f]
            cy, cx = centers[f]
            y0, x0 = int(round(cy)) - half, int(round(cx)) - half
            sy0, sx0 = max(0, y0), max(0, x0)
            sy1, sx1 = min(s.shape[0], y0 + CANVAS), min(s.shape[1], x0 + CANVAS)
            cube[sy0 - y0:sy1 - y0, sx0 - x0:sx1 - x0, i] = s[sy0:sy1, sx0:sx1]
        cube = register(cube)
        disk = ndimage.gaussian_filter(cube[..., 1], 1.5) > 0.3 * ndimage.gaussian_filter(cube[..., 1], 1.5).max()
        diam = float(2 * np.sqrt(disk.sum() / np.pi))
        jup = {f: float(np.median(cube[..., i][disk])) for i, f in enumerate(("RED", "GREEN", "BLUE"))}
        top = float(np.percentile(cube[..., 1][disk], 99)) if disk.any() else 0.0
        np.savez_compressed(os.path.join(out, "cubes", p["pid"] + ".npz"), cube=cube.astype(np.float16))
        return dict(pid=p["pid"], time=p["time"], diam=diam, jupiter=jup, top=top, frames=info["frames"], delay=info["delay"])
    except Exception as e:
        return dict(pid=p["pid"], time=p["time"], error=repr(e)[:300])


def render(cube, top, gain):
    x = np.clip(cube * gain / top, 0, None)
    a = 0.08  # soft stretch: Jupiter stays bright, the moons (a pixel or two) still show
    y = np.arcsinh(x / a) / np.arcsinh(1 / a)
    return (np.clip(y, 0, 1) * 255).astype(np.uint8)


# The moons: everything away from Jupiter's disk on a much harder stretch in gray (sky noise floor taken out first), Jupiter on the soft one in color.
def render_moons(cube, top, gain, boost=12.0):
    x = np.clip(cube * gain / top, 0, None)
    lum = x.mean(-1)
    disk = ndimage.binary_dilation(ndimage.gaussian_filter(lum, 1.5) > 0.3, iterations=4)
    g = x[..., 1]  # moons drawn from green alone: the filters see them a few pixels apart, so color would split each into dots
    sky = g[~ndimage.binary_dilation(disk, iterations=20)]
    floor = float(np.median(sky) + 4 * 1.4826 * np.median(np.abs(sky - np.median(sky)))) if sky.size else 0.0
    xs = np.repeat(np.clip((g - floor) * boost, 0, None)[..., None], 3, -1)
    a = 0.08
    y = np.arcsinh(x / a) / np.arcsinh(1 / a)
    ys = np.arcsinh(xs / a) / np.arcsinh(1 / a)
    w = ndimage.gaussian_filter(disk.astype(np.float32), 3)[..., None]
    return (np.clip(w * y + (1 - w) * ys, 0, 1) * 255).astype(np.uint8)


def write(rows, out, name, top, gain, close):
    d = os.path.join(out, "frames-" + name)
    os.makedirs(d, exist_ok=True)
    for i, r in enumerate(rows):
        cube = np.load(os.path.join(out, "cubes", r["pid"] + ".npz"))["cube"].astype(np.float32)
        if close:
            c = CANVAS // 2
            cube = cube[c - CLOSE // 2:c + CLOSE // 2, c - CLOSE // 2:c + CLOSE // 2]
        pic = Image.fromarray(render(cube, top, gain))
        if close:
            pic = pic.resize((CANVAS, CANVAS), Image.LANCZOS)
        when = datetime.fromisoformat(r["time"][:19])
        ImageDraw.Draw(pic).text((28, CANVAS - 56), "Juno JunoCam approaching Jupiter  ·  " + when.strftime("%B %-d, %Y  %H:%M UTC"), fill=(235, 235, 235), font=font(26))
        pic.save(os.path.join(d, f"{i:04d}.png"))
    movie(d, os.path.join(out, name + ".mp4"), FPS)
    subprocess.run(["rm", "-rf", d])
    return len(rows)


def main(out):
    os.makedirs(os.path.join(out, "cubes"), exist_ok=True)
    ps = products()
    print("color swaths", len(ps), ps[0]["time"] if ps else None, ps[-1]["time"] if ps else None, flush=True)
    sample = ps[:: max(1, len(ps) // 60)]
    with ProcessPoolExecutor(8) as ex:
        ms = list(ex.map(measure, sample))
    good = [m for m in ms if "error" not in m]
    print("measure errors", [m["error"] for m in ms if "error" in m][:3], flush=True)
    steps = [s for m in good for s in m["steps"]]
    est = []
    for m in good:
        js = m["js"]
        for a, b in (("BLUE", "GREEN"), ("GREEN", "RED")):
            if js.get(a) and js.get(b) and js[a]["k"] != js[b]["k"]:
                est.append((CCD_ROW[b] + js[b]["r"] - CCD_ROW[a] - js[a]["r"]) / (js[a]["k"] - js[b]["k"]))
    print("overlap steps", sorted(steps), flush=True)
    print("offset-based steps", sorted(round(e, 1) for e in est), flush=True)
    print("delays", sorted({m["delay"] for m in good}), "framelets per swath", sorted({m["frames"] for m in good}), flush=True)
    step = float(np.median(steps)) if len(steps) >= 8 else float(np.median(est))
    print("step used", step, "from", "overlaps" if len(steps) >= 8 else "filter offsets", flush=True)
    with ProcessPoolExecutor(8) as ex:
        rows = list(ex.map(build, [(p, step, out) for p in ps], chunksize=2))
    with open(os.path.join(out, "frames.jsonl"), "w") as f:
        for r in rows:
            f.write(json.dumps(r) + "\n")
    ok = [r for r in rows if "error" not in r and r["top"] > 0 and r["diam"] > 4]
    print("built", len(ok), "of", len(rows), "errors", [r["error"] for r in rows if "error" in r][:5], flush=True)
    ratio = {f: float(np.median([r["jupiter"][f] / max(r["jupiter"]["GREEN"], 1e-9) for r in ok])) for f in ("RED", "BLUE")}
    gain = np.array([1 / ratio["RED"], 1.0, 1 / ratio["BLUE"]], np.float32)  # Jupiter's average color set to neutral
    tops = [r["top"] for r in ok]
    keep = [r for r in ok if 0.4 < r["top"] / np.median(tops) < 2.5]
    keep.sort(key=lambda r: r["time"])
    top = float(np.median([r["top"] for r in keep]))
    counts = dict(swaths=len(ps), built=len(ok), used=len(keep), first=keep[0]["time"], last=keep[-1]["time"], diam_first=round(keep[0]["diam"], 1), diam_last=round(keep[-1]["diam"], 1),
                  step=step, step_from="overlaps" if len(steps) >= 8 else "filter offsets", ratios=ratio, gain=[round(float(g), 4) for g in gain])
    print(json.dumps(counts), flush=True)
    counts["approach"] = write(keep, out, "approach", top, gain, False)
    counts["close"] = write(keep, out, "close", top, gain, True)
    json.dump(counts, open(os.path.join(out, "summary.json"), "w"), indent=1)
    print(json.dumps(counts, indent=1), flush=True)
    subprocess.run(["rm", "-rf", os.path.join(out, "cubes")])


if __name__ == "__main__":
    main(sys.argv[1])
