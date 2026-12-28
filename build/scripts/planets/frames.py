# Single spacecraft frames for the darkroom: downloads each named frame (FITS, PDS3, VICAR, a zipped PDS3 product, a day bundle, or a raw JPEG), takes off the dark sky, lines the layers up, crops around the body and returns linear channels.
import io, re, tarfile, time, urllib.error, urllib.parse, urllib.request, zipfile
import numpy as np
from PIL import Image
from scipy import ndimage

UA = "cosmic-darkroom (github.com/Raellabot/cosmic-darkroom)"
HOSTS = ("sbnarchive.psi.edu", "opus.pds-rings.seti.org", "psa.esa.int", "data.darts.isas.jaxa.jp", "mars.nasa.gov")
EDGE = 4


def get(url, tries=4):
    if urllib.parse.urlparse(url).hostname not in HOSTS:
        raise ValueError("host not on the list: " + url)
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": UA}), timeout=600) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404 or i == tries - 1:
                raise
            time.sleep(5 * (i + 1))
        except Exception:
            if i == tries - 1:
                raise
            time.sleep(5 * (i + 1))


def vicar(b):
    lbl = int(re.match(rb"LBLSIZE=(\d+)", b).group(1))
    items = {}
    for k, v in re.findall(r"(\w+)=('(?:[^']|'')*'|\([^)]*\)|[^\s]+)", b[:lbl].decode("latin1")):
        items.setdefault(k, v.strip("'"))
    ns, nl, nbb, nlb = int(items["NS"]), int(items["NL"]), int(items.get("NBB", 0)), int(items.get("NLB", 0))
    dt = {"REAL": "<f4", "HALF": "<i2", "BYTE": "u1", "FULL": "<i4"}[items["FORMAT"]]
    size = np.dtype(dt).itemsize
    rec = int(items.get("RECSIZE", nbb + ns * size))
    raw = np.frombuffer(b, dtype="u1", count=nl * rec, offset=lbl + nlb * rec).reshape(nl, rec)
    return np.ascontiguousarray(raw[:, nbb:nbb + ns * size]).view(dt).reshape(nl, ns)


# PDS3 image with an attached label, or with a detached label passed as text.
def pds3(b, text=None):
    if text is None:
        text = b[:min(len(b), 200000)].decode("latin1")
    end = re.search(r"\nEND[ \t]*\r?\n", text)
    text = text[:end.end()] if end else text
    rec = int(re.search(r"RECORD_BYTES\s*=\s*(\d+)", text).group(1))
    m = re.search(r"\^IMAGE\s*=\s*\(?\s*(?:\"[^\"]+\"\s*,\s*)?(\d+)\s*\)?(\s*<BYTES>)?", text)
    off = int(m.group(1)) - 1 if m.group(2) else (int(m.group(1)) - 1) * rec
    obj = re.search(r"OBJECT\s*=\s*IMAGE\b(.*?)END_OBJECT\s*=\s*IMAGE\b", text, re.S).group(1)
    val = lambda k, d=None: (re.search(rf"\b{k}\s*=\s*\"?([^\s\"]+)", obj) or [None, d])[1]
    nl, ns, bits = int(val("LINES")), int(val("LINE_SAMPLES")), int(val("SAMPLE_BITS"))
    st = val("SAMPLE_TYPE", "UNSIGNED_INTEGER").upper()
    lead = int(val("LINE_PREFIX_BYTES", 0))
    msb = st.startswith(("MSB", "IEEE", "SUN", "MAC")) or st in ("INTEGER", "UNSIGNED_INTEGER", "REAL")
    dt = np.dtype((">" if msb else "<") + ("f" if "REAL" in st else "u" if "UNSIGNED" in st else "i") + str(bits // 8))
    row = lead + ns * dt.itemsize + int(val("LINE_SUFFIX_BYTES", 0))
    raw = np.frombuffer(b, dtype="u1", count=nl * row, offset=off).reshape(nl, row)
    x = np.ascontiguousarray(raw[:, lead:lead + ns * dt.itemsize]).view(dt).reshape(nl, ns)
    return x * float(val("SCALING_FACTOR", 1)) + float(val("OFFSET", 0))


# First image in a FITS file.
def fits(b):
    pos = 0
    while pos < len(b):
        hdr, cards = {}, 0
        while True:
            card = b[pos + cards * 80:pos + cards * 80 + 80].decode("latin1")
            cards += 1
            if card[:8].strip() == "END":
                break
            if card[8:10] == "= ":
                hdr[card[:8].strip()] = card[10:].split("/")[0].strip().strip("'").strip()
        pos += -(-cards * 80 // 2880) * 2880
        dims = [int(hdr[f"NAXIS{i}"]) for i in range(1, int(hdr.get("NAXIS", 0)) + 1)]
        n = int(np.prod(dims)) if dims else 0
        if len(dims) >= 2:
            dt = np.dtype({8: "u1", 16: ">i2", 32: ">i4", -32: ">f4", -64: ">f8"}[int(hdr["BITPIX"])])
            x = np.frombuffer(b, dtype=dt, count=n, offset=pos).reshape(dims[::-1])
            while x.ndim > 2:
                x = x[0]
            return x.astype(np.float64) * float(hdr.get("BSCALE", 1)) + float(hdr.get("BZERO", 0))
        pos += -(-n * abs(int(hdr["BITPIX"])) // 8 // 2880) * 2880
    raise ValueError("no image in the FITS file")


# A zipped PDS3 product, as ESA's PSA serves them.
def zipped(b):
    z = zipfile.ZipFile(io.BytesIO(b))
    names = [n for n in z.namelist() if "/DATA/" in n.upper()]
    for n in names:
        if n.upper().endswith(".IMG") and z.read(n)[:14] == b"PDS_VERSION_ID":
            return pds3(z.read(n))
    raise ValueError("no image in " + ", ".join(names)[:200])


# One frame out of a gzipped tar of a day's frames, as JAXA serves them; the tar is read as it comes in and dropped once the frame is found.
def bundled(url, member):
    if urllib.parse.urlparse(url).hostname not in HOSTS:
        raise ValueError("host not on the list: " + url)
    with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": UA}), timeout=900) as r, tarfile.open(fileobj=r, mode="r|gz") as tf:
        for m in tf:
            if m.isfile() and m.name.rsplit("/", 1)[-1] == member:
                return fits(tf.extractfile(m).read())
    raise ValueError(member + " is not in the bundle")


def jpeg(b):
    return np.asarray(Image.open(io.BytesIO(b)).convert("L")).astype(np.float32)


def read(frame):
    kind = frame["format"]
    a = bundled(frame["url"], frame["member"]) if kind == "tgz" else {"fits": fits, "jpeg": jpeg, "pds3": pds3, "vicar": vicar, "zip": zipped}[kind](get(frame["url"]))
    a = np.asarray(a, np.float32)
    bad = ~np.isfinite(a) | (np.abs(a) >= 1e30)
    if kind == "vicar":
        bad |= a == 0   # raw byte frames mark lost data with zero
    return np.where(bad, 0, a) * float(frame.get("scale", 1)), bad


# Bad pixels take the median of the good ones around them; single-pixel spikes well above their neighbors (hot pixels, cosmic rays) too.
def clean(x, bad, spike=None):
    x = x.copy()
    if bad.any():
        med = ndimage.median_filter(x, 5)
        x[bad] = med[bad]
    n = 0
    if spike:
        ring = np.ones((3, 3), bool)
        ring[1, 1] = False
        med = ndimage.median_filter(x, footprint=ring)
        rough = ndimage.median_filter(np.abs(x - med), 15)
        hot = np.abs(x - med) > spike * 1.4826 * rough + 0.015 * np.percentile(x, 99.5)   # the second part keeps smooth, coarsely coded sky from counting as spikes
        x[hot] = med[hot]
        n = int(hot.sum())
    return x, n


# The body: everything brighter than a small part of its bright level, holes filled. Keeps the largest piece and any lit piece near it, because shadow can cut a lumpy body into islands.
def body(x, frac):
    s = ndimage.gaussian_filter(x, 1.0)
    lab, n = ndimage.label(s > frac * np.percentile(s, 99.5))
    if n == 0:
        raise ValueError("no body found")
    sizes = ndimage.sum(np.ones_like(s), lab, range(1, n + 1))
    keep = np.array([1 + int(np.argmax(sizes))])
    ys, xs = np.where(lab == keep[0])
    reach = 0.35 * max(np.ptp(ys), np.ptp(xs))
    for _ in range(4):   # small pieces count when they sit close to what is already kept; lone specks farther out are cosmic rays
        near = ndimage.minimum(ndimage.distance_transform_edt(~np.isin(lab, keep)), lab, range(1, n + 1))
        keep = 1 + np.where(((sizes >= 12) & (near <= reach / 6)) | ((sizes >= 200) & (near <= reach)))[0]
    return ndimage.binary_fill_holes(np.isin(lab, keep))


# Shift (with a sub-pixel part) that lines mov up with ref: phase correlation of the edge maps, then a search around it.
def shift_to(ref, mov, limit=80):
    def edges(x):
        s = ndimage.gaussian_filter(x, 1.2)
        return np.hypot(ndimage.sobel(s, 0), ndimage.sobel(s, 1))
    a, b = edges(ref), edges(mov)
    f = np.fft.fft2(a) * np.conj(np.fft.fft2(b))
    c = np.fft.fftshift(np.real(np.fft.ifft2(f)))
    cy, cx = c.shape[0] // 2, c.shape[1] // 2
    sub = c[cy - limit:cy + limit + 1, cx - limit:cx + limit + 1]
    y, x = np.unravel_index(np.argmax(sub), sub.shape)
    part = lambda m, k, p: 0.0 if m - 2 * k + p >= 0 else float(np.clip(0.5 * (m - p) / (m - 2 * k + p), -0.5, 0.5))
    if 0 < y < 2 * limit and 0 < x < 2 * limit:
        return y - limit + part(sub[y - 1, x], sub[y, x], sub[y + 1, x]), x - limit + part(sub[y, x - 1], sub[y, x], sub[y, x + 1])
    raise ValueError("the frames are too far apart to line up")


# Small local shifts that are left after the whole-frame one, because the body turns between exposures: matched tile by tile, smoothed, and taken out with a gentle warp.
def warp_to(ref, mov, mask, tile=48, step=24, reach=4):
    def flat(x):
        s = ndimage.gaussian_filter(x, 0.8)
        d = s - ndimage.gaussian_filter(x, 8)
        return d / (np.sqrt(ndimage.gaussian_filter(d * d, 12)) + 1e-9) * mask
    a, b = flat(ref), flat(mov)
    ys, xs = range(tile // 2, ref.shape[0] - tile // 2, step), range(tile // 2, ref.shape[1] - tile // 2, step)
    dy, dx, wt = (np.zeros((len(ys), len(xs))) for _ in range(3))
    win = np.outer(np.hanning(tile), np.hanning(tile))
    h = tile // 2
    for i, y in enumerate(ys):
        for j, x in enumerate(xs):
            if mask[y - h:y + h, x - h:x + h].mean() < 0.3:
                continue
            p, q = a[y - h:y + h, x - h:x + h] * win, b[y - h:y + h, x - h:x + h] * win
            c = np.fft.fftshift(np.real(np.fft.ifft2(np.fft.fft2(p) * np.conj(np.fft.fft2(q)))))
            sub = c[h - reach - 1:h + reach + 2, h - reach - 1:h + reach + 2] / (np.sqrt((p * p).sum() * (q * q).sum()) + 1e-9)
            v, u = np.unravel_index(np.argmax(sub[1:-1, 1:-1]), (2 * reach + 1, 2 * reach + 1))
            v, u = v + 1, u + 1
            part = lambda m, k, n: float(np.clip(0.5 * (m - n) / (m - 2 * k + n - 1e-12), -0.5, 0.5))
            if sub[v, u] > 0.35:
                dy[i, j] = v - reach - 1 + part(sub[v - 1, u], sub[v, u], sub[v + 1, u])
                dx[i, j] = u - reach - 1 + part(sub[v, u - 1], sub[v, u], sub[v, u + 1])
                wt[i, j] = sub[v, u] ** 2
    good = wt > 0
    for d in (dy, dx):   # tiles that disagree with their neighborhood are dropped
        med = ndimage.generic_filter(np.where(good, d, np.nan), lambda v: np.nanmedian(v) if np.isfinite(v).any() else np.nan, 5, mode="nearest")
        good &= np.abs(d - np.nan_to_num(med)) < 1.2
    wt = wt * good
    field = []
    for d in (dy, dx):
        f = ndimage.gaussian_filter(d * wt, 1.2, mode="nearest") / (ndimage.gaussian_filter(wt, 1.2, mode="nearest") + 1e-4)
        yy, xx = np.mgrid[:ref.shape[0], :ref.shape[1]].astype(np.float32)
        field.append(ndimage.map_coordinates(f, [(yy - tile // 2) / step, (xx - tile // 2) / step], order=3, mode="nearest"))
    out = ndimage.map_coordinates(mov, [yy - field[0], xx - field[1]], order=3, mode="constant", cval=0)
    return out, [round(float(np.abs(f[mask]).mean()), 2) for f in field]


# Blemishes in one layer only: a spot that stands out from its surroundings in one filter and in none of the others takes the others' local contrast instead.
def blemishes(chans, mask, limit=0.12):
    tops = [np.percentile(x[mask], 99) for x in chans]
    meds = [ndimage.median_filter(x, 7) for x in chans]
    rel = [ndimage.gaussian_filter(x - m, 0.5) / (m + 0.08 * t) for x, m, t in zip(chans, meds, tops)]
    out, n = [], []
    for i, x in enumerate(chans):
        others = [r for j, r in enumerate(rel) if j != i]
        lone = np.logical_and.reduce([np.abs(rel[i] - r) > limit for r in others]) & (np.abs(rel[i]) > 1.5 * np.maximum.reduce([np.abs(r) for r in others])) & (np.abs(others[0] - others[1]) < limit)
        spot = ndimage.binary_dilation(lone, iterations=1) & mask
        out.append(np.where(spot, meds[i] + np.mean(others, axis=0) * (meds[i] + 0.08 * tops[i]), x))
        n.append(int(lone.sum()))
    return out, n


# Returns the layers' arrays, the body mask (None for a whole-frame view) and notes. src["view"] is "body" (crop around it with src["margin"]) or "frame" (keep the whole picture).
def layers(src):
    chans, notes = [], {"spikes": []}
    for fr in src["frames"]:
        x, bad = read(fr)
        x, bad = x[EDGE:-EDGE, EDGE:-EDGE], bad[EDGE:-EDGE, EDGE:-EDGE]
        x, n = clean(x, bad, src.get("spike"))
        notes["spikes"].append(n)
        chans.append(x)
    return develop(chans, src, notes)


def develop(chans, src, notes):
    mask = None
    if src["view"] == "body":
        frac = src.get("mask", 0.05)
        out = []
        for x in chans:
            x = x - float(np.median(x))
            sky = ~ndimage.binary_dilation(body(x, frac), iterations=20)
            level = float(np.median(x[sky]))
            noise = 1.4826 * float(np.median(np.abs(x[sky] - level)))
            out.append(x - level - src.get("sky_sigma", 2.0) * noise)
        chans = out
        ref = len(chans) // 2
        if len(chans) > 1:
            notes["shifts"] = []
            for i, x in enumerate(chans):
                if i != ref:
                    d = shift_to(chans[ref], x)
                    notes["shifts"].append([round(float(v), 2) for v in d])
                    chans[i] = ndimage.shift(x, d, order=3, mode="constant", cval=0)
        mask = body(np.maximum.reduce(chans), frac)
        if len(chans) > 1 and src.get("warp"):
            notes["warp"] = []
            for i in range(len(chans)):
                if i != ref:
                    for _ in range(2):
                        chans[i], left = warp_to(chans[ref], chans[i], mask)
                        notes["warp"].append(left)
        if len(chans) == 3 and src.get("blemishes"):
            chans, notes["blemishes"] = blemishes(chans, mask)
        ys, xs = np.where(mask)
        side = max(np.ptp(ys), np.ptp(xs)) * (1 + 2 * src.get("margin", 0.12))
        cy, cx = (ys.min() + ys.max()) / 2, (xs.min() + xs.max()) / 2
        aspect = src.get("aspect", 1.0)
        half_h, half_w = int(round(side / 2 / max(aspect, 1))), int(round(side / 2 * min(aspect, 1)))
        y0, x0 = int(round(cy)) - half_h, int(round(cx)) - half_w
        notes["body_px"] = [int(np.ptp(ys)) + 1, int(np.ptp(xs)) + 1]
        take = lambda a: np.pad(a, max(half_h, half_w))[y0 + max(half_h, half_w):y0 + 2 * half_h + max(half_h, half_w), x0 + max(half_h, half_w):x0 + 2 * half_w + max(half_h, half_w)]
        fade = np.clip(1 - ndimage.distance_transform_edt(~mask) / src.get("halo", 12), 0, 1)   # the sky just outside the body fades to black, so no cut edge shows
        chans = [take(x * fade) for x in chans]
        mask = take(mask)
    k = int(src.get("upscale", 1))
    if k > 1:
        chans = [ndimage.zoom(x, k, order=3) for x in chans]
        mask = ndimage.zoom(mask.astype(np.float32), k, order=1) > 0.5 if mask is not None else None
    return [np.clip(x, 0, None).astype(np.float32) for x in chans], mask, notes
