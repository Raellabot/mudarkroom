# Builds a multi-archive subject (Hubble and Roman from MAST, Spitzer SEIP mosaics from IRSA), resampled onto one sky grid, then exported like any target.
# usage: export_composite.py part targets/<id>.json PARTDIR LAYER_INDEX   (one layer onto the grid, saved as PARTDIR/<i>.npz)
#        export_composite.py build targets/<id>.json PARTDIR OUTDIR      (all saved layers into a manifest)
import gzip, json, os, re, shutil, sys, time, urllib.parse, urllib.request, warnings
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from numpy.lib.stride_tricks import sliding_window_view
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from scipy.ndimage import binary_closing, binary_dilation, binary_erosion, binary_opening, binary_propagation, distance_transform_edt, find_objects, gaussian_filter, label, map_coordinates, maximum_filter, median_filter, minimum_filter, percentile_filter, rotate, uniform_filter
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import lsqr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "mast"))
import export_target as ex
import color

warnings.simplefilter("ignore", FITSFixedWarning)
UA = os.environ.get("CONTACT_INFO") or "cosmic-darkroom builder"
WORK = os.environ.get("WORK_DIR", "work")
MAST_DL = "https://mast.stsci.edu/api/v0.1/Download/file?uri="
ROMAN_DL = "https://mast.stsci.edu/search/roman/api/v0.1/retrieve_product?product_name="
ROMAN_PX = 0.055
IRSA_SEIP = "https://irsa.ipac.caltech.edu/data/SPITZER/Enhanced/SEIP/images/{a}/{b}/{aor}/{c}/{tile}/{aor}.{tile}{short}.IRAC.{band}.mosaic.fits"


def grid_wcs(src):
    ra, dec = src["center"]
    w, h = src["size_px"]
    s = src["arcsec_per_pixel"] / 3600.0
    g = WCS(naxis=2)
    g.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    g.wcs.crval = [ra, dec]
    g.wcs.crpix = [(w + 1) / 2.0, (h + 1) / 2.0]
    g.wcs.cdelt = [-s, s]
    # a roll in degrees turns the grid to sit square with the camera, so a tilted mosaic keeps its corners; without one, north is up
    t = np.radians(src.get("roll", 0))
    g.wcs.pc = [[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]]
    return g, (h, w)


def sky_of_grid(g, shape, nudge=(0, 0)):
    # nudge moves a picture by that many grid pixels (x, y), for one whose stars sit off from the other filters' stars
    h, w = shape
    yy, xx = np.mgrid[0:h, 0:w]
    return g.pixel_to_world_values(xx.astype(np.float64) - nudge[0], yy.astype(np.float64) - nudge[1])


def block_reduce(data, k, zero_empty):
    # Mean over k x k blocks, read a band of rows at a time so a large memory-mapped mosaic is never loaded whole; a block needs half its pixels to count.
    H, W = data.shape
    h, w = H // k, W // k
    out = np.full((h, w), np.nan, dtype=np.float32)
    for r in range(0, h, 64):
        r1 = min(h, r + 64)
        band = np.asarray(data[r * k:r1 * k, :w * k], dtype=np.float32)
        bad = ~np.isfinite(band)
        if zero_empty:
            bad |= band == 0
        v = np.where(bad, 0, band).reshape(r1 - r, k, w, k).sum(axis=(1, 3))
        n = (~bad).reshape(r1 - r, k, w, k).sum(axis=(1, 3))
        out[r:r1] = np.where(n >= 0.5 * k * k, v / np.maximum(n, 1), np.nan)
    return out


def resample(path, ra, dec, out_scale, zero_empty):
    # Puts one mosaic onto the grid (positions given as RA, Dec of every grid pixel); returns NaN where the mosaic has no data.
    with fits.open(path, memmap=True) as hd:
        hdu = next((x for x in hd if x.data is not None and getattr(x.data, "ndim", 0) == 2), None)
        if hdu is None:
            print(f"  {os.path.basename(path)}: no 2-D image inside; skipped", flush=True)
            return None
        w = WCS(hdu.header).celestial
        data = hdu.data
        in_scale = color.scale_of(w)
        k = max(1, int(round(out_scale / in_scale)))
        red = block_reduce(data, k, zero_empty) if k > 1 else np.asarray(data, dtype=np.float32)
        if k == 1 and zero_empty:
            red = np.where(red == 0, np.nan, red)
        x, y = w.world_to_pixel_values(ra, dec)
        xr, yr = (x - (k - 1) / 2.0) / k, (y - (k - 1) / 2.0) / k
        inside = (xr >= 0) & (yr >= 0) & (xr <= red.shape[1] - 1) & (yr <= red.shape[0] - 1)
        out = np.full(ra.shape, np.nan, dtype=np.float32)
        if inside.any():
            m = np.isfinite(red)
            vals = map_coordinates(np.where(m, red, 0), [yr[inside], xr[inside]], order=1, mode="nearest")
            cover = map_coordinates(m.astype(np.float32), [yr[inside], xr[inside]], order=1, mode="nearest")
            out[inside] = np.where(cover > 0.99, vals, np.nan)
        print(f"  {os.path.basename(path)}: {data.shape[1]}x{data.shape[0]} px at {in_scale:.3f}\", block {k}, covers {np.isfinite(out).mean() * 100:.1f}% of the grid", flush=True)
        return out


def fetch(url, path):
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=300) as r, open(path + ".part", "wb") as f:
                shutil.copyfileobj(r, f, 1 << 22)
            with open(path + ".part", "rb") as f:
                head = f.read(300)
            if head.startswith(b"\x1f\x8b"):
                with gzip.open(path + ".part", "rb") as g, open(path + ".unz", "wb") as f:
                    shutil.copyfileobj(g, f, 1 << 22)
                os.replace(path + ".unz", path + ".part")
                with open(path + ".part", "rb") as f:
                    head = f.read(300)
            if not head.startswith(b"SIMPLE"):
                raise RuntimeError("not a FITS file, starts with " + repr(head[:200]))
            os.replace(path + ".part", path)
            return path
        except Exception as e:
            print(f"  retry {attempt + 1} for {url}: {e}", flush=True)
            time.sleep(10 * (attempt + 1))
    raise RuntimeError("could not download " + url)


def hubble_files(src, filt, lay=None):
    # The program's own calibrated, combined Hubble images (one per pointing) for this filter, from MAST's standard HST collection; a layer's own "hubble" settings (program, instrument) override the subject's.
    from astroquery.mast import Observations
    h = dict(src["hubble"], **((lay or {}).get("hubble") or {}))
    ra0, dec0 = src["center"]
    obs = Observations.query_criteria(obs_collection="HST", proposal_id=h["program"], instrument_name=h["instrument"], filters=filt)
    keep = []
    for o in obs:
        url = str(o["dataURL"])
        if str(o["dataproduct_type"]) != "image" or int(o["calib_level"]) != 3 or not url.endswith(".fits") or str(o["intentType"]) != "science":
            continue
        d = np.hypot((float(o["s_ra"]) - ra0) * np.cos(np.radians(dec0)), float(o["s_dec"]) - dec0)
        if d > h.get("radius_deg", 0.45):
            continue
        if h.get("product_match") and not re.search(h["product_match"], os.path.basename(url)):
            continue
        keep.append((os.path.basename(url), url))
    print(f"{filt}: {len(obs)} rows in MAST, {len(keep)} combined images near the grid", flush=True)
    return keep


def crop_piece(a):
    # Smallest box holding a piece's data, so hundreds of pieces fit in one file.
    m = np.isfinite(a)
    if not m.any():
        return None
    ys, xs = np.where(m.any(axis=1))[0], np.where(m.any(axis=0))[0]
    y0, y1, x0, x1 = ys[0], ys[-1] + 1, xs[0], xs[-1] + 1
    return int(y0), int(x0), a[y0:y1, x0:x1].astype(np.float32)


def collect(items, getter, ra, dec, scale, zero_empty, nudge=None, sky=None):
    pieces, ids = [], []
    for name, ref in items:
        path = os.path.join(WORK, name)
        getter(ref, path)
        by = next((v for k, v in (nudge or {}).items() if name.startswith(k)), None)
        r, d = sky(by) if by else (ra, dec)
        if by:
            print(f"  {name}: moved by {by[0]}, {by[1]} grid pixels to line its stars up", flush=True)
        a = resample(path, r, d, scale, zero_empty)
        os.remove(path)
        c = None if a is None else crop_piece(a)
        if c is not None:
            pieces.append(c)
            ids.append(name.replace(".fits", ""))
    return pieces, ids


def save_pieces(path, pieces, ids, shape, extra=None):
    d = {"shape": np.array(shape), "ids": json.dumps(ids), "n": np.array(len(pieces))}
    for k, (y0, x0, c) in enumerate(pieces):
        d[f"o{k}"] = np.array([y0, x0])
        d[f"p{k}"] = c.astype(np.float16) if np.nanmax(np.abs(c)) < 6e4 else c
    d.update(extra or {})
    np.savez_compressed(path, **d)


def load_pieces(path):
    z = np.load(path)
    n = int(z["n"])
    return [(int(z[f"o{k}"][0]), int(z[f"o{k}"][1]), z[f"p{k}"].astype(np.float32)) for k in range(n)], json.loads(str(z["ids"])), tuple(int(v) for v in z["shape"]), z


def level_pieces(pieces, shape, edge=1, min_overlap=400, keep_cores=False, core_rim=30, spare=(), weights=None):
    # Hubble pointings were taken at different times with different sky levels; finds one offset per pointing (least squares over every overlap) so the seams vanish, then averages.
    full = []
    for y0, x0, c in pieces:
        m = np.isfinite(c)
        if edge:
            m = binary_erosion(m, iterations=edge)
        full.append((y0, x0, np.where(m, c, np.nan)))
    n = len(full)
    rows, diffs = [], []
    for i in range(n):
        yi, xi, ci = full[i]
        for j in range(i + 1, n):
            yj, xj, cj = full[j]
            ya, yb = max(yi, yj), min(yi + ci.shape[0], yj + cj.shape[0])
            xa, xb = max(xi, xj), min(xi + ci.shape[1], xj + cj.shape[1])
            if yb - ya < 10 or xb - xa < 10:
                continue
            a = ci[ya - yi:yb - yi, xa - xi:xb - xi]
            b = cj[ya - yj:yb - yj, xa - xj:xb - xj]
            m = np.isfinite(a) & np.isfinite(b)
            if m.sum() < min_overlap:
                continue
            rows.append((i, j))
            diffs.append(float(np.median(a[m] - b[m])))
    off = np.zeros(n)
    if rows:
        A = lil_matrix((len(rows) + 1, n))
        for k, (i, j) in enumerate(rows):
            A[k, i], A[k, j] = 1, -1
        A[len(rows), :] = 1
        off = lsqr(A.tocsr(), np.array(diffs + [0.0]))[0]
    print(f"  leveled {n} pieces over {len(rows)} overlaps; offsets span {np.ptp(off):.4g}", flush=True)
    linked = {k for r in rows for k in r}
    if keep_cores and linked and len(linked) < n:
        # a scrap of a Roman stack too small to be leveled shows as a bright or dark triangle; it is left out where leveled stacks cover the same spot
        seen = np.zeros(shape, bool)
        for k in linked:
            y0, x0, c = full[k]
            seen[y0:y0 + c.shape[0], x0:x0 + c.shape[1]] |= np.isfinite(c)
        for k in set(range(n)) - linked:
            y0, x0, c = full[k]
            c[seen[y0:y0 + c.shape[0], x0:x0 + c.shape[1]]] = np.nan
        print(f"  left out {n - len(linked)} scraps too small to level", flush=True)
    tot = np.zeros(shape, np.float64)
    cnt = np.zeros(shape, np.float32)
    hi = np.full(shape, -np.inf, np.float32)
    for (y0, x0, c), o in zip(full, off):
        m = np.isfinite(c)
        sl = (slice(y0, y0 + c.shape[0]), slice(x0, x0 + c.shape[1]))
        tot[sl][m] += c[m] - o
        cnt[sl][m] += 1
        hi[sl][m] = np.maximum(hi[sl][m], c[m] - o)
    out = np.where(cnt > 0, tot / np.maximum(cnt, 1), np.nan).astype(np.float32)
    # where pointings overlap and one is far brighter than the rest (a bleed trail or satellite in that exposure only), leave it out
    rest = np.where(cnt > 1, (tot - hi) / np.maximum(cnt - 1, 1), np.nan)
    fin = np.isfinite(out)
    noise = 1.4826 * np.median(np.abs(out[fin] - np.median(out[fin])))
    odd = (cnt > 1) & (hi - rest > np.maximum(0.5 * np.abs(rest), 5 * noise))
    odd = binary_dilation(odd, iterations=1) & (cnt > 1)
    for x, y, rad in spare:
        # a bright star's spikes turn with the telescope from visit to visit, so there they are light and not outliers
        odd[max(0, int(y - rad)):int(y + rad) + 1, max(0, int(x - rad)):int(x + rad) + 1] = False
    if weights:
        # deeper pictures count for more, now that the outliers are known
        num, den = np.zeros(shape, np.float64), np.zeros(shape, np.float32)
        for (y0, x0, c), o, q in zip(full, off, weights):
            m = np.isfinite(c)
            sl = (slice(y0, y0 + c.shape[0]), slice(x0, x0 + c.shape[1]))
            num[sl][m] += q * (c[m] - o)
            den[sl][m] += q
        out = np.where(den > 0, num / np.maximum(den, 1e-9), np.nan)
    out = np.where(odd, rest, out).astype(np.float32)
    print(f"  left out one pointing's outliers at {odd.mean() * 100:.2f}% of the pixels", flush=True)
    lo = np.nanpercentile(out, 0.5)
    return fill_thin_gaps(out - min(lo, 0), keep_cores=keep_cores, core_rim=core_rim)


def fill_thin_gaps(a, width=21, keep_cores=False, core_rim=30):
    # The gap between the two detectors of a camera, and a few slivers between pointings, leave narrow strips where no pointing looked; those take the level from either side. Wider empty areas stay empty.
    empty = ~np.isfinite(a)
    thin = empty & ~binary_opening(empty, structure=np.ones((width, width), bool))
    if keep_cores:
        # small holes with bright light all around are saturated star and galaxy cores, not gaps; they stay empty here, to be filled from another filter
        lab, n = label(thin)
        sky = np.nanmedian(a)
        noise = 1.4826 * np.nanmedian(np.abs(a - sky))
        for k, sl in enumerate(find_objects(lab), 1):
            if max(sl[0].stop - sl[0].start, sl[1].stop - sl[1].start) > width + 4:
                continue
            big = tuple(slice(max(q.start - 3, 0), q.stop + 3) for q in sl)
            rim = binary_dilation(lab[big] == k, iterations=2) & ~empty[big]
            if rim.any() and np.median(a[big][rim]) > sky + core_rim * noise:
                thin[sl][lab[sl] == k] = False
    if not thin.any():
        return a
    f = np.where(empty, 0.0, a)
    w = (~empty).astype(np.float32)
    out = a.copy()
    for sig in (1.5, 3, 6, 12):
        num, den = gaussian_filter(f, sig), gaussian_filter(w, sig)
        todo = thin & ~np.isfinite(out) & (den > 0.05)
        out[todo] = num[todo] / den[todo]
    print(f"  filled {thin.sum()} pixels of thin gaps between detectors", flush=True)
    return out


def line_footprint(length, angle_deg):
    k = np.zeros((length, length), bool)
    t = np.radians(angle_deg)
    for s in np.linspace(-(length - 1) / 2, (length - 1) / 2, 4 * length):
        k[int(round((length - 1) / 2 - s * np.sin(t))), int(round((length - 1) / 2 + s * np.cos(t)))] = True
    return k


def trail_mask(a, angle_deg, length=15, k=6.0, width=9):
    # Saturated stars bleed into long thin trails along the detector columns; a pixel far above the band across the trail but just as bright along it is part of a trail
    fin = np.isfinite(a)
    f = np.where(fin, a, np.nanmedian(a))
    across = median_filter(f, footprint=line_footprint(width, angle_deg + 90))
    r = f - across
    sig = 1.4826 * np.median(np.abs(r[fin] - np.median(r[fin]))) or 1e-6
    along = minimum_filter(r, footprint=line_footprint(length, angle_deg))
    # only where the whole band across the trail has data, so a detector edge (which runs along the columns too) is not taken for a trail
    inside = minimum_filter(fin, footprint=line_footprint(width // 2 | 1, angle_deg + 90)) & minimum_filter(fin, footprint=line_footprint(length, angle_deg))
    return (along > k * sig) & inside, f, across, r, along, sig


def destreak(a, angle_deg, length=15, k=6.0, width=9, grow=1, quiet=False):
    m0, f, across, r, along, sig = trail_mask(a, angle_deg, length, k, width)
    # a trail's brightness flickers along it, so join the dashes left between detected stretches
    m0 = binary_closing(m0, structure=line_footprint(2 * length + 1, angle_deg))
    m = binary_dilation(m0, iterations=grow) & np.isfinite(a)
    if not quiet:
        print(f"  removed trails from {m.mean() * 100:.2f}% of the pixels", flush=True)
    # a star sitting on a trail stands far above the trail's level along it; it keeps its light less that level, everything else takes the level across the trail
    lvl = maximum_filter(np.where(m0, along, 0), size=2 * grow + 1)
    star = binary_dilation((r > 6 * np.maximum(lvl, 0)) & (r > 50 * sig) & m, iterations=2) & m
    return np.where(m, np.where(star, np.maximum(a - lvl, across), across), a)


def edge_angle(c):
    # ACS chip edges run along the detector columns, the same way as the bleed trails, so the footprint's near-horizontal edge gives the trail angle
    fin = np.isfinite(c)
    ys, xs = np.nonzero(fin & ~binary_erosion(fin))
    def score(t):
        d = ys * np.cos(np.radians(t)) - xs * np.sin(np.radians(t))
        return float((np.bincount((d - d.min()).astype(int)) ** 2).sum())
    return max(np.arange(-15, 15.01, 0.05), key=score)


def window_stat(a, size, axis, fn, min_count):
    # nan-aware statistic over a line window along one axis
    pad = [(0, 0), (0, 0)]
    pad[axis] = (size // 2, size // 2)
    v = sliding_window_view(np.pad(a, pad, constant_values=np.nan), size, axis=axis)
    out = fn(v, axis=-1)
    return np.where(np.isfinite(v).sum(axis=-1) >= min_count, out, np.nan)


def clean_rows(f, k=5.0):
    # trails run along rows here: far above the level across them, staying high along them, and thin
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        across = window_stat(f, 15, 0, np.nanmedian, 5)
        r = f - across
        fin = np.isfinite(r)
        sig = 1.4826 * np.median(np.abs(r[fin] - np.median(r[fin]))) or 1e-6
        along = np.where(uniform_filter(fin.astype(np.float32), size=(1, 31)) * 31 >= 10, percentile_filter(np.nan_to_num(r), 25, size=(1, 31)), np.nan)
    rz, az = np.nan_to_num(r), np.nan_to_num(along)
    thin = (np.roll(rz, 3, 0) < 2 * sig) | (np.roll(rz, -3, 0) < 2 * sig)
    seed = (az > k * sig) & thin
    m = binary_propagation(seed, structure=np.array([[0, 0, 0], [1, 1, 1], [0, 0, 0]], bool), mask=rz > 2 * sig)
    m = binary_dilation(m, structure=np.array([[0, 1, 0], [0, 1, 0], [0, 1, 0]], bool)) & fin
    # a star on a trail stands far above the trail's level; it keeps its light less that level
    lvl = np.maximum(maximum_filter(np.where(seed, az, 0), size=(3, 31)), 0)
    star = binary_dilation((rz > 4 * lvl) & (rz > 10 * sig) & m, iterations=2) & m
    fill = np.where(star, np.nan_to_num(across) + np.maximum(rz - lvl, 0), np.nan_to_num(across))
    return m, fill


def round_star(a, x, y, r):
    # a very bright star's short bleed sits inside its own glow, where trail cleaning keeps it as starlight; inside radius r, each pixel takes the median of the ring at its distance from the star, blended back to the original over the outer quarter so no edge shows
    yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
    d = np.rint(np.hypot(yy, xx)).astype(int)
    y0, x0 = int(round(y)), int(round(x))
    if y0 - r < 0 or x0 - r < 0 or y0 + r >= a.shape[0] or x0 + r >= a.shape[1]:
        return a
    sub = a[y0 - r:y0 + r + 1, x0 - r:x0 + r + 1]
    out = sub.copy()
    for k in range(r + 1):
        ring = d == k
        v = sub[ring]
        if np.isfinite(v).any():
            w = float(np.clip((r - k) / max(0.25 * r, 1), 0, 1))
            out[ring] = w * np.nanmedian(v) + (1 - w) * v
    a = a.copy()
    a[y0 - r:y0 + r + 1, x0 - r:x0 + r + 1] = out
    return a


def destreak_pieces(pieces, ids, angle=None):
    # each Hubble visit has its own roll: take the trail angle from the chip edges (median per visit), or the layer's own trail_angle when the pieces show no chip edge, turn the piece so trails are rows, clean, and put only the changed pixels back
    angles = [edge_angle(c) if angle is None else float(angle) for _, _, c in pieces]
    visit = {}
    for i, t in zip(ids, angles):
        visit.setdefault(i[:6], []).append(t)
    vmed = {v: float(np.median(ts)) for v, ts in visit.items()}
    out, frac = [], []
    for (y0, x0, c), i in zip(pieces, ids):
        t = vmed[i[:6]]
        fin = np.isfinite(c)
        rf = rotate(np.where(fin, c, 0), t, order=1, reshape=True, cval=0)
        rw = rotate(fin.astype(np.float32), t, order=1, reshape=True, cval=0)
        rot = np.where(rw > 0.99, rf / np.maximum(rw, 1e-6), np.nan)
        m, fill = clean_rows(rot)
        back = lambda x, order: rotate(x, -t, order=order, reshape=True, cval=0)
        bm, bf = back(m.astype(np.float32), 0), back(np.where(m, fill, 0), 1)
        dy, dx = (bm.shape[0] - c.shape[0]) // 2, (bm.shape[1] - c.shape[1]) // 2
        bm, bf = bm[dy:dy + c.shape[0], dx:dx + c.shape[1]] > 0.5, bf[dy:dy + c.shape[0], dx:dx + c.shape[1]]
        bm &= fin
        frac.append(bm.mean())
        out.append((y0, x0, np.where(bm, bf, c)))
    print(f"  cleaned trails per visit ({len(vmed)} visits, angles {min(vmed.values()):.1f} to {max(vmed.values()):.1f}); {np.mean(frac) * 100:.2f}% of piece pixels", flush=True)
    return out


def mast_get(uri, path):
    print(f"  fetching {uri}", flush=True)
    fetch(MAST_DL + urllib.parse.quote(uri, safe=":/"), path)


def roman_files(src, filt, g, shape):
    # Roman's per-visit stacked images (skycell coadds) in this filter whose footprint touches the grid, from MAST's Roman search; a title or date list keeps one commissioning activity, and one_per_cell keeps one visit per sky cell for a quick preview.
    r = src["roman"]
    if r.get("list") and r.get("sequence"):
        # the same pointings were taken in every filter, so a list saved from one filter names the others' files without asking the catalog
        names = [x.strip().format(seq=r["sequence"], filter=filt.lower()) for x in open(os.path.join(HERE, "..", r["list"])) if x.strip()]
        print(f"{filt}: {len(names)} Roman stacks touch the grid (from the saved list)", flush=True)
        return [(n + "_coadd.asdf", n) for n in names]
    from astroquery.mast import MastMissions
    m = MastMissions(mission="roman")
    h, w = shape
    keep, n, off, seen = [], 0, 0, set()
    # a program with very many stacks is searched only around the subject (radius in arcminutes), since MAST refuses to page far into a long list
    near = {"coordinates": f"{src['center'][0]} {src['center'][1]}", "radius": r["radius"]} if r.get("radius") else {}
    while True:
        t = m.query_criteria(program=r["program"], optical_element=filt, productLevel="3, 4", select_cols=["dataset_category", "fileSetName", "ra", "dec", "exposure_start_time", "program_title", "s_region"], limit=5000, offset=off, **near)
        for row in t:
            if str(row["dataset_category"]) != "skycell":
                continue
            n += 1
            if r.get("title") and not re.search(r["title"], str(row["program_title"])):
                continue
            if r.get("dates") and str(row["exposure_start_time"])[:10] not in r["dates"]:
                continue
            if r.get("exposures"):
                # chosen dither positions, as visit-exposure ("01002001-010"); the digits between them number the filter
                e = re.search(r"_v(\d{8})\d{3}(\d{3})_", str(row["fileSetName"]))
                if not e or f"{e.group(1)}-{e.group(2)}" not in r["exposures"]:
                    continue
            v = [float(x) for x in re.findall(r"-?\d+\.\d+", str(row["s_region"]))]
            ras, decs = np.array(v[0::2]), np.array(v[1::2])
            if not ras.size:
                ras, decs = np.array([float(row["ra"])]), np.array([float(row["dec"])])
            x, y = g.world_to_pixel_values(ras, decs)
            if x.max() < 0 or y.max() < 0 or x.min() > w - 1 or y.min() > h - 1:
                continue
            if r.get("one_per_cell"):
                cell = str(row["s_region"])
                if cell in seen:
                    continue
                seen.add(cell)
            keep.append((str(row["fileSetName"]) + "_coadd.asdf", str(row["fileSetName"])))
        if len(t) < 5000:
            break
        off += 5000
    keep = sorted(set(keep))
    print(f"{filt}: {n} Roman stacks in the program, {len(keep)} touch the grid", flush=True)
    return keep


def roman_get(fs, path):
    url = ROMAN_DL + urllib.parse.quote(f"{fs}/{fs}_coadd.asdf", safe="")
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=90) as r, open(path + ".part", "wb") as f:
                # a download that crawls (under a quarter megabyte a second after two minutes) is dropped and asked for again
                t0, got = time.time(), 0
                while chunk := r.read(1 << 20):
                    f.write(chunk)
                    got += len(chunk)
                    if time.time() - t0 > 120 and got / (time.time() - t0) < 250000:
                        raise RuntimeError("download too slow")
            with open(path + ".part", "rb") as f:
                head = f.read(20)
            if not head.startswith(b"#ASDF"):
                raise RuntimeError("not an ASDF file, starts with " + repr(head))
            os.replace(path + ".part", path)
            return path
        except Exception as e:
            if getattr(e, "code", None) in (401, 403):
                raise PermissionError(f"the archive refused {fs}: {e}")
            print(f"  retry {attempt + 1} for {fs}: {e}", flush=True)
            time.sleep(10 * (attempt + 1))
    raise RuntimeError("could not download " + fs)


def roman_piece(path, g, shape, scale):
    # One Roman stack onto the grid: weight-aware block mean down to the grid scale, then each grid pixel looked up through the stack's own sky coordinates.
    import roman_datamodels as rdm
    with rdm.open(path) as dm:
        d = np.array(dm.data, dtype=np.float32)
        wt = np.array(dm.weight, dtype=np.float32)
        w = dm.meta.wcs
    good = np.isfinite(d) & (wt > 0)
    if not good.any():
        return None
    good &= wt >= 0.02 * np.median(wt[good])
    ny, nx = d.shape
    k = max(1, int(round(scale / ROMAN_PX)))
    hh, ww = ny // k, nx // k
    v = np.where(good, d, 0)[:hh * k, :ww * k].reshape(hh, k, ww, k).sum(axis=(1, 3))
    c = good[:hh * k, :ww * k].reshape(hh, k, ww, k).sum(axis=(1, 3))
    red = np.where(c >= 0.5 * k * k, v / np.maximum(c, 1), np.nan).astype(np.float32)
    cx = np.array([0, nx - 1, nx - 1, 0, nx / 2.0])
    cy = np.array([0, 0, ny - 1, ny - 1, ny / 2.0])
    cra, cdec = w(cx, cy, with_bounding_box=False)
    gx, gy = g.world_to_pixel_values(np.asarray(cra), np.asarray(cdec))
    if not (np.isfinite(gx).all() and np.isfinite(gy).all()):
        return None
    h, wd = shape
    x0, x1 = max(0, int(np.floor(gx.min())) - 2), min(wd, int(np.ceil(gx.max())) + 3)
    y0, y1 = max(0, int(np.floor(gy.min())) - 2), min(h, int(np.ceil(gy.max())) + 3)
    if x1 <= x0 or y1 <= y0:
        return None
    yy, xx = np.mgrid[y0:y1, x0:x1]
    ra, dec = g.pixel_to_world_values(xx.astype(np.float64), yy.astype(np.float64))
    px, py = w.invert(ra, dec, with_bounding_box=False)
    xr, yr = (np.asarray(px) - (k - 1) / 2.0) / k, (np.asarray(py) - (k - 1) / 2.0) / k
    inside = np.isfinite(xr) & np.isfinite(yr) & (xr >= 0) & (yr >= 0) & (xr <= ww - 1) & (yr <= hh - 1)
    out = np.full(ra.shape, np.nan, dtype=np.float32)
    if inside.any():
        mm = np.isfinite(red)
        vals = map_coordinates(np.where(mm, red, 0), [yr[inside], xr[inside]], order=1, mode="nearest")
        cover = map_coordinates(mm.astype(np.float32), [yr[inside], xr[inside]], order=1, mode="nearest")
        out[inside] = np.where(cover > 0.99, vals, np.nan)
    piece = crop_piece(out)
    if piece is None:
        return None
    return (piece[0] + y0, piece[1] + x0, piece[2])


def roman_band(src, filt, g, shape, scale):
    pieces, ids, missed, refused = [], [], [], []
    files = roman_files(src, filt, g, shape)
    # two downloads run ahead while a stack is being resampled
    pool, jobs = ThreadPoolExecutor(2), {}
    for k, (name, fs) in enumerate(files):
        for n2, f2 in files[k:k + 3]:
            if f2 not in jobs:
                jobs[f2] = pool.submit(roman_get, f2, os.path.join(WORK, n2))
        path = os.path.join(WORK, name)
        try:
            jobs.pop(fs).result()
        except PermissionError as e:
            # a refusal is not retried, and three of them end the layer
            refused.append(fs)
            print("  refused:", e, flush=True)
            if len(refused) >= 3:
                pool.shutdown(cancel_futures=True)
                raise
            continue
        except RuntimeError as e:
            missed.append(fs)
            print("  skipped:", e, flush=True)
            if len(missed) > max(3, len(files) // 5):
                raise
            continue
        p = roman_piece(path, g, shape, scale)
        os.remove(path)
        if p is not None:
            pieces.append(p)
            ids.append(fs)
        if k % 10 == 0 or k == len(files) - 1:
            print(f"  {k + 1} of {len(files)} stacks read, {len(pieces)} kept", flush=True)
    return pieces, ids


def spitzer_band(src, band, ra, dec, scale):
    # Long- and short-exposure (HDR) mosaics of each tile, kept apart so the build decides how to join them.
    s = src["spitzer"]
    pieces, ids = [], []
    for tile in s["tiles"]:
        aor, sub = tile.split("-")
        for short in ("", "-short"):
            url = IRSA_SEIP.format(a=aor[0], b=aor[1:5], aor=aor, c=sub[-1], tile=tile, short=short, band=band)
            path = os.path.join(WORK, os.path.basename(url))
            fetch(url, path)
            a = resample(path, ra, dec, scale, False)
            os.remove(path)
            c = crop_piece(a)
            if c is not None:
                pieces.append(c)
                ids.append(f"SEIP {tile}{short} IRAC{band}")
    return pieces, ids


def spitzer_join(pieces, ids, shape, mode):
    # mode "short": the short exposures alone, which stay unsaturated over the bright nebula; tiles are leveled to each other like Hubble pointings.
    keep = [p for p, i in zip(pieces, ids) if ("-short" in i) == (mode == "short")]
    return fill_saturated(level_pieces(keep, shape, edge=3, min_overlap=2000))


def fill_saturated(a):
    # Even the short exposures saturate on the Trapezium at 5.8 and 8.0 microns, leaving pixels far below their bright surroundings; those few are filled smoothly from the pixels around them.
    f = np.nan_to_num(a)
    big = median_filter(f, size=41)
    hole = (f < 0.5 * big) & (big > np.nanpercentile(a, 97))
    if not hole.any():
        return a
    hole = binary_dilation(hole, iterations=2)
    good = ~hole & np.isfinite(a)
    v, w = np.where(good, f, 0.0), good.astype(np.float32)
    out = f.copy()
    for sig in (2, 4, 8, 16, 32):
        num, den = gaussian_filter(v, sig), gaussian_filter(w, sig)
        todo = hole & (den > 0.05) & (out == f)
        out[todo] = num[todo] / den[todo]
    print(f"  filled {hole.sum()} saturated pixels from their surroundings", flush=True)
    return np.where(hole, out, a).astype(np.float32)


def part(cfg_path, partdir, i):
    cfg = json.load(open(cfg_path))
    src = cfg["source"]
    lay = src["layers"][i]
    os.makedirs(WORK, exist_ok=True)
    os.makedirs(partdir, exist_ok=True)
    g, shape = grid_wcs(src)
    ra, dec = sky_of_grid(g, shape) if lay["mission"] != "Roman" else (None, None)
    scale = src["arcsec_per_pixel"]
    print(f"== layer {i}: {lay['mission']} {lay['label']} onto a {shape[1]}x{shape[0]} grid at {scale}\"", flush=True)
    if lay["mission"] == "HST":
        pieces, ids = collect(hubble_files(src, lay["filter"], lay), mast_get, ra, dec, scale, True, (lay.get("hubble") or {}).get("nudge"), lambda n: sky_of_grid(g, shape, n))
    elif lay["mission"] == "Roman":
        # a layer's own "roman" block (say, another program for that filter) overrides the subject's
        pieces, ids = roman_band({**src, "roman": {**src["roman"], **lay.get("roman", {})}}, lay["filter"], g, shape, scale)
    else:
        pieces, ids = spitzer_band(src, lay["band"], ra, dec, scale)
    print(f"layer {i}: {len(pieces)} pieces kept", flush=True)
    save_pieces(os.path.join(partdir, f"{i}.npz"), pieces, ids, shape)


def block_median(a, k):
    h, w = a.shape[0] // k, a.shape[1] // k
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return np.nanmedian(a[:h * k, :w * k].reshape(h, k, w, k).transpose(0, 2, 1, 3).reshape(h, w, -1), axis=2)


def grow_blocks(c, k, shape):
    # A block grid back to full size, smoothly, with the last rows and columns repeated where the blocks don't reach.
    yy, xx = (np.arange(shape[0]) - (k - 1) / 2) / k, (np.arange(shape[1]) - (k - 1) / 2) / k
    return map_coordinates(c, np.meshgrid(yy, xx, indexing="ij"), order=1, mode="nearest").astype(np.float32)


def roman_seams(a, angle=None, k=4, wide=25, reach=70, step=10):
    # The dithered exposures inside a Roman stack sit at slightly different sky levels, which leaves long faint straight seams along the detector edges; finds their angle (unless given one), then takes out the part of the sky's small-scale unevenness that stays the same along it (and across it).
    b = block_median(a, k)
    fin = np.isfinite(b)
    f = np.where(fin, b, np.nanmedian(b))
    r = f - median_filter(f, size=wide)
    s = 1.4826 * np.median(np.abs(r[fin]))
    r = np.where(fin & (np.abs(r) < 4 * s), r, np.nan)
    turn = lambda q, t, order: rotate(q, t, order=order, reshape=True, cval=0)

    def strength(t):
        q, n = turn(np.nan_to_num(r), t, 1).sum(0), turn(np.isfinite(r).astype(np.float32), t, 1).sum(0)
        return float((np.where(n > 60, q / np.maximum(n, 1), 0) ** 2).sum())
    best = angle
    if best is None:
        best = max(np.arange(-45, 45, 1.0), key=strength)
        best = max(np.arange(best - 1, best + 1.01, 0.1), key=strength)
    fix = np.zeros(b.shape, np.float32)
    for t in (best, best - 90, best):
        w = turn(np.isfinite(r).astype(np.float32), t, 1)
        q = np.where(w > 0.9, turn(np.nan_to_num(r - fix), t, 1), np.nan)
        rows = np.arange(0, q.shape[0], step)
        c = np.zeros((rows.size, q.shape[1]), np.float32)
        for j, y in enumerate(rows):
            v = q[max(0, y - reach):y + reach + 1]
            n = np.isfinite(v).sum(0)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                c[j] = np.where(n >= 25, np.nan_to_num(np.nanmedian(v, axis=0)), 0)
        full = map_coordinates(c, np.meshgrid(np.arange(q.shape[0]) / step, np.arange(q.shape[1]), indexing="ij"), order=1, mode="nearest")
        back = turn(full, -t, 1)
        dy, dx = (back.shape[0] - b.shape[0]) // 2, (back.shape[1] - b.shape[1]) // 2
        fix += back[dy:dy + b.shape[0], dx:dx + b.shape[1]]
    print(f"  seams at {best:.1f} degrees: took out up to {np.percentile(np.abs(fix[fin]), 99.5) / s:.1f} times the sky's own unevenness", flush=True)
    return a - grow_blocks(fix, k, a.shape)


def roman_level_sky(a, g, away=None, order=1, k=16):
    # Takes out the sky's tilt (order 1) or broad unevenness (higher orders), as a smooth surface fitted to the quieter sky farther than away[2] arcseconds from the place away[0], away[1] (or everywhere, without one).
    b = block_median(a, k)
    H, W = b.shape
    Y, X = np.meshgrid(np.linspace(-1, 1, H), np.linspace(-1, 1, W), indexing="ij")
    use = np.isfinite(b)
    if away:
        x0, y0 = g.all_world2pix([[away[0], away[1]]], 0)[0]
        use &= np.hypot((Y + 1) / 2 * (H - 1) * k - y0, (X + 1) / 2 * (W - 1) * k - x0) * abs(g.wcs.cdelt[0]) * 3600 > away[2]
    terms = np.stack([Y ** i * X ** j for i in range(order + 1) for j in range(order + 1 - i)], axis=-1)
    A, v, keep = terms[use], b[use], np.ones(use.sum(), bool)
    for _ in range(15):
        p = np.linalg.lstsq(A[keep], v[keep], rcond=None)[0]
        d = v - A @ p
        m = np.median(d[keep])
        s = 1.4826 * np.median(np.abs(d[keep] - m))
        keep = (d < m + 2 * s) & (d > m - 3 * s)
    p[0] = 0
    sky = terms @ p
    print(f"  leveled a sky unevenness of {np.ptp(sky[np.isfinite(b)]):.4g} (order {order}, {s:.2g} scatter)", flush=True)
    return (a - grow_blocks(sky, k, a.shape)).astype(np.float32)


def roman_sky_mesh(a, cell, k=8):
    # For fields with nothing larger than a few arcminutes: measures the quiet sky in cells of this many pixels, ignoring stars and galaxies, and takes out what is left of the uneven sky level between them.
    b = block_median(a, k)
    H, W = b.shape
    n = max(4, int(round(cell / k)))
    ys, xs = np.arange(0, H, n // 2), np.arange(0, W, n // 2)
    c = np.full((ys.size, xs.size), np.nan, np.float32)
    for i, y in enumerate(ys):
        for j, x in enumerate(xs):
            v = b[max(0, y - n // 2):y + n // 2 + 1, max(0, x - n // 2):x + n // 2 + 1]
            v = v[np.isfinite(v)]
            if v.size < n * n // 10:
                continue
            for _ in range(6):
                m = np.median(v)
                sd = 1.4826 * np.median(np.abs(v - m)) or 1e-9
                v = v[(v < m + 1.5 * sd) & (v > m - 3 * sd)]
            c[i, j] = np.median(v)
    known = np.isfinite(c)
    f, w = np.where(known, c, 0), known.astype(np.float32)
    fill = c.copy()
    for sig in (1, 2, 4, 8, 16, 32):
        num, den = gaussian_filter(f, sig), gaussian_filter(w, sig)
        todo = ~np.isfinite(fill) & (den > 0.01)
        fill[todo] = num[todo] / den[todo]
    fill = np.nan_to_num(fill, nan=float(np.nanmedian(c)))
    fill = gaussian_filter(median_filter(fill, size=3), 0.7)
    fill -= np.median(fill[known])
    yy, xx = ((np.arange(m) - (k - 1) / 2) / k / (n // 2) for m in a.shape)
    print(f"  evened out the sky between {cell} pixel cells, by up to {np.abs(fill[known]).max():.3g}", flush=True)
    return (a - map_coordinates(fill, np.meshgrid(yy, xx, indexing="ij"), order=1, mode="nearest")).astype(np.float32)


def roman_star_arc(a, x, y, r):
    # Around the very brightest stars the Roman pipeline leaves part of a ring too dark, at a different distance in each filter (a colored arc once combined); inside radius r, pixels well below the brighter part of the ring at their distance from the star are raised to it.
    x0, y0 = int(round(x)), int(round(y))
    near = a[y0 - 15:y0 + 16, x0 - 15:x0 + 16]
    core = ~np.isfinite(near) | (near >= np.nanpercentile(near, 97))
    cy, cx = np.argwhere(core).mean(axis=0)
    y0, x0 = int(round(y0 - 15 + cy)), int(round(x0 - 15 + cx))
    if min(y0, x0) - r < 0 or y0 + r >= a.shape[0] or x0 + r >= a.shape[1]:
        return a
    yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
    d = np.hypot(yy, xx)
    sub = a[y0 - r:y0 + r + 1, x0 - r:x0 + r + 1]
    level = np.array([np.nanpercentile(sub[np.abs(d - k) < 1.5], 70) for k in range(r + 1)])
    want = np.interp(d, np.arange(r + 1), level)
    low = binary_opening(np.isfinite(sub) & (d > 4) & (d <= r) & (median_filter(np.nan_to_num(sub), size=3) < 0.93 * want), iterations=1)
    low = binary_closing(low, iterations=3) & np.isfinite(sub) & (d <= r)
    w = gaussian_filter(binary_dilation(low, iterations=2).astype(np.float32), 1.2)
    a = a.copy()
    a[y0 - r:y0 + r + 1, x0 - r:x0 + r + 1] = np.where(np.isfinite(sub), np.maximum(sub, w * want + (1 - w) * np.nan_to_num(sub)), sub)
    print(f"  evened out a dark arc around the bright star at grid {x0}, {y0} ({low.sum()} pixels)", flush=True)
    return a


def chip_level(piece, box, soft=3):
    # WFPC2's small sharp chip sits at a slightly different sky level than its three wide chips; takes the measured step off inside its box (grid x0, x1, y0, y1, step), eased in over a few pixels.
    if not box:
        return piece
    y0, x0, c = piece
    yy, xx = np.mgrid[y0:y0 + c.shape[0], x0:x0 + c.shape[1]]
    inside = (xx >= box[0]) & (xx < box[1]) & (yy >= box[2]) & (yy < box[3])
    print(f"  took a sky step of {box[4]:.3g} off the sharp chip", flush=True)
    return y0, x0, (c - box[4] * gaussian_filter(inside.astype(np.float32), soft)).astype(np.float32)


def drop_boxes(piece, boxes):
    # leaves out grid boxes (x0, x1, y0, y1) of one picture, like strips that only a single short exposure reached
    y0, x0, c = piece
    for b in boxes or []:
        c = c.copy()
        if isinstance(b[0], list):
            from PIL import Image, ImageDraw
            im = Image.new("1", (c.shape[1], c.shape[0]))
            ImageDraw.Draw(im).polygon([(x - x0, y - y0) for x, y in b], fill=1)
            c[np.array(im)] = np.nan
            continue
        c[max(b[2] - y0, 0):max(b[3] - y0, 0), max(b[0] - x0, 0):max(b[1] - x0, 0)] = np.nan
    return y0, x0, c


def blur_known(a, sigma):
    # a gentle blur that ignores empty pixels, to give a sharper filter's stars the same width as the others' (unequal widths leave rings of color around bright stars)
    fin = np.isfinite(a)
    v = gaussian_filter(np.where(fin, a, 0), sigma) / np.maximum(gaussian_filter(fin.astype(np.float32), sigma), 1e-3)
    return np.where(fin, v, np.nan).astype(np.float32)


def quiet_sky(a, k=64, smooth=4.0, lo=3.0, hi=5.5):
    # Between the stars, where light sits within the noise, the picture is smoothed more; stars keep their sharpness. The noise is measured block by block, since shallower corners are noisier.
    fin = np.isfinite(a)
    f = np.where(fin, a, 0)
    d = np.where(fin, a - blur_known(a, 2.0), np.nan)
    nb = block_median(np.abs(d), k) * 1.4826
    nb = median_filter(np.where(np.isfinite(nb), nb, np.nanmedian(nb)), size=3)
    noise = np.maximum(grow_blocks(nb, k, a.shape), 1e-12)
    b = blur_known(a, smooth)
    sky = grow_blocks(median_filter(np.nan_to_num(block_median(a, k), nan=float(np.nanmedian(a))), size=3), k, a.shape)
    near = blur_known(a, 1.2)
    w = np.clip((maximum_filter(np.nan_to_num((near - np.minimum(sky, b)) / noise), size=3) - lo) / (hi - lo), 0, 1)
    # the smoothed sky leaves the stars out, or their light would spill into a faint ring around each one
    star = maximum_filter(w, size=5) > 0.02
    b2 = np.where(star | ~fin, np.nan, a)
    for sig in (smooth, 2 * smooth, 4 * smooth):
        cover = gaussian_filter((~star & fin).astype(np.float32), sig)
        with np.errstate(all="ignore"):
            v = gaussian_filter(np.where(star | ~fin, 0, a), sig) / np.maximum(cover, 1e-6)
        fill = ~np.isfinite(b2) if sig > smooth else np.ones(a.shape, bool)
        b2 = np.where(fill, np.where(cover > 0.05, v, np.nan), b2)
    b = np.where(np.isfinite(b2), b2, b)
    w = gaussian_filter(maximum_filter(w, size=3).astype(np.float32), 1.0)
    return np.where(fin, w * f + (1 - w) * np.nan_to_num(b), np.nan).astype(np.float32)


def match_light(b, a, gain=None, wide=6):
    # Scale and level that turn picture b into picture a's units, from smoothed starlight where both have data.
    both = np.isfinite(a) & np.isfinite(b)
    sa, sb = blur_known(np.where(both, a, np.nan), wide)[both][::7], blur_known(np.where(both, b, np.nan), wide)[both][::7]
    if gain is not None:
        low = sa < np.percentile(sa, 50)
        return gain, float(np.median((sa - gain * sb)[low]))
    lo, hi = np.percentile(sa, [60, 99.8])
    use = (sa > lo) & (sa < hi)
    gain = float(np.median((sa[use] - np.percentile(sa, 30)) / np.maximum(sb[use] - np.percentile(sb, 30), 1e-9)))
    for _ in range(6):
        off = float(np.median(sa - gain * sb))
        r = sa - gain * sb - off
        keep = use & (np.abs(r) < 3 * 1.4826 * np.median(np.abs(r[use])))
        gain = float(np.sum((sa[keep] - off) * sb[keep]) / np.sum(sb[keep] ** 2)) if keep.sum() > 100 else gain
    return gain, float(np.median(sa - gain * sb))


def feather(a, b, soft=8):
    # a where it has data, b elsewhere, eased over a few pixels at the seam
    w = np.clip(distance_transform_edt(np.isfinite(a)) / soft, 0, 1)
    w = np.where(np.isfinite(b), w, np.isfinite(a).astype(float))
    out = w * np.nan_to_num(a) + (1 - w) * np.nan_to_num(b)
    return np.where(np.isfinite(a) | np.isfinite(b), out, np.nan).astype(np.float32)


ZONES = {}


def join_backup(a, piece, shape, zone=None):
    # A shallower picture in the same filter, used only where the deeper ones have no data.
    y0, x0, c = piece
    b = np.full(shape, np.nan, np.float32)
    b[y0:y0 + c.shape[0], x0:x0 + c.shape[1]] = c
    b = np.where(binary_erosion(np.isfinite(b), iterations=6), b, np.nan)
    a = np.where(binary_erosion(np.isfinite(a), iterations=20, border_value=1), a, np.nan)
    if zone is not None:
        zone[~np.isfinite(a) & np.isfinite(b)] = zone.max() + 1
    gain, off = match_light(b, a, 1.0)
    print(f"  backup picture scaled by {gain:.3g} fills {(np.isfinite(b) & ~np.isfinite(a)).mean() * 100:.1f}% of the grid", flush=True)
    return feather(a, gain * b + off)


def even_zones(a, ref, zone, k=50):
    # Each source picture (and each camera chip) carries its own sky level; compares the light between the stars with one unbroken reference picture, block by block, and takes out the difference inside each zone separately so no seam is smeared.
    lo = lambda q: np.nanpercentile(q[:q.shape[0] // k * k, :q.shape[1] // k * k].reshape(q.shape[0] // k, k, q.shape[1] // k, k).transpose(0, 2, 1, 3).reshape(q.shape[0] // k, q.shape[1] // k, -1), 35, axis=2)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = lo(ref)
        blocks = [lo(np.where(zone == z, a, np.nan)) for z in range(zone.max() + 1)]
        full = [np.isfinite(np.where(zone == z, a, np.nan))[:a.shape[0] // k * k, :a.shape[1] // k * k].reshape(a.shape[0] // k, k, a.shape[1] // k, k).mean(axis=(1, 3)) for z in range(zone.max() + 1)]
    b0 = np.where(full[0] > 0.9, blocks[0], np.nan)
    m = np.isfinite(b0) & np.isfinite(r)
    use = np.ones(m.sum(), bool)
    for _ in range(8):
        p = np.polyfit(r[m][use], b0[m][use], 1)
        d = b0[m] - np.polyval(p, r[m])
        use = np.abs(d) < 3 * 1.4826 * np.median(np.abs(d[use]))
    out = a.copy()
    for z, (b, f) in enumerate(zip(blocks, full)):
        d = np.where((f > 0.3) & np.isfinite(r), b - np.polyval(p, r), np.nan)
        if not np.isfinite(d).any():
            continue
        med = float(np.nanmedian(d))
        spread = 1.4826 * float(np.nanmedian(np.abs(d - med))) + 1e-12
        d = np.where(np.abs(d - med) < 4 * spread, d, np.nan)
        sm = blur_known(d, 2.5)
        have = np.isfinite(sm)
        near = distance_transform_edt(~have, return_distances=False, return_indices=True)
        sm = sm[tuple(near)]
        sel = zone == z
        out[sel] -= grow_blocks(sm, k, a.shape)[sel]
        print(f"  zone {z}: sky off by {med:.3g}, evened out", flush=True)
    return out


def fill_layers(raw, src):
    # Joins a wide field from pictures that don't all reach the same corners; each step is named in the subject's config.
    lab = [l["label"] for l in src["layers"]]
    for f in src.get("lone_hits", []):
        # cosmic-ray hits: sharp spikes in one filter with nothing there in the filters it is checked against
        i = lab.index(f["layer"])
        o = [lab.index(x) for x in f["against"]]
        a = raw[i]
        z = lambda q, n: (np.nan_to_num(q) - median_filter(np.nan_to_num(q), size=5)) / n
        nz = [1.4826 * np.nanmedian(np.abs(raw[j] - blur_known(raw[j], 2))) for j in o]
        quiet = np.all([maximum_filter(gaussian_filter(z(raw[j], n), 0.7), size=3) < f.get("quiet", 3) for j, n in zip(o, nz)], axis=0) & np.isfinite(raw[o[-1]])
        k = 64
        nb = block_median(np.abs(a - blur_known(a, 2)), k) * 1.4826
        nb = median_filter(np.where(np.isfinite(nb), nb, np.nanmedian(nb)), size=5)
        spike = z(a, np.maximum(grow_blocks(nb, k, a.shape), 1e-12)) > f.get("k", 4)
        # nor can a real star be far brighter in this filter, next to the first one it is checked against, than the bluest stars are
        v = raw[o[0]] - np.nanpercentile(raw[o[0]], 30)
        near = maximum_filter(np.nan_to_num(gaussian_filter(np.nan_to_num(v), 0.8)), size=5)
        u = np.nan_to_num(a) - np.nanpercentile(a, 30)
        stars = np.isfinite(v) & (near > np.percentile(near, 99)) & np.isfinite(a)
        top = float(np.percentile(u[stars] / near[stars], 99.5))
        hit = spike & (quiet | (np.isfinite(raw[o[0]]) & (u > f.get("excess", 1.5) * top * near)))
        hit = binary_dilation(hit, iterations=2) & np.isfinite(a)
        raw[i] = np.where(hit, np.nan_to_num(blur_known(np.where(hit, np.nan, a), 3)), a).astype(np.float32)
        print(f"{f['layer']}: took out cosmic-ray hits at {hit.mean() * 100:.2f}% of the pixels", flush=True)
    for l in src["layers"]:
        if l.get("blur"):
            raw[lab.index(l["label"])] = blur_known(raw[lab.index(l["label"])], l["blur"])
    for f in src.get("even_zones", []):
        i = lab.index(f["layer"])
        print(f"{f['layer']}: evening out the sky against {f['against']}", flush=True)
        raw[i] = even_zones(raw[i], raw[lab.index(f["against"])], ZONES[f["layer"]])
    for l in src["layers"]:
        if l.get("quiet_sky") is not None:
            raw[lab.index(l["label"])] = quiet_sky(raw[lab.index(l["label"])], **l["quiet_sky"])
    base = {}
    for f in src.get("pan_fill", []):
        # one filter's missing corner, from a helper filter that saw it: the helper gives each star's light, and a sharper filter there gives the fine detail (its own picture divided by itself blurred to the helper's sharpness)
        i, h = lab.index(f["layer"]), lab.index(f["from"])
        a = np.where(binary_erosion(np.isfinite(raw[i]), iterations=20, border_value=1), raw[i], np.nan)
        b = raw[h]
        gain, off = match_light(b, a, f.get("gain"))
        b = gain * b + off
        det = np.full(b.shape, np.nan, np.float32)
        for s in f["sharp"]:
            c = raw[lab.index(s)]
            c = np.where(binary_erosion(np.isfinite(c), iterations=20, border_value=1), c, np.nan)
            low = blur_known(c, f["sigma"])
            sky = np.nanpercentile(low, 30)
            soft = f.get("floor", 4) * 1.4826 * np.nanmedian(np.abs(c - low))
            q = (np.clip(c - sky, 0, None) + soft) / (np.clip(low - sky, 0, None) + soft)
            det = np.where(np.isfinite(det), det, q)
        sb = np.nanpercentile(b, 30)
        est = np.where(np.isfinite(b), sb + (b - sb) * np.nan_to_num(det, nan=1.0), np.nan)
        print(f"{f['layer']}: {(np.isfinite(est) & ~np.isfinite(a)).mean() * 100:.1f}% of the grid filled from {f['from']} (scale {gain:.3g})", flush=True)
        raw[i] = feather(a, est)
    for f in src.get("mix_fill", []):
        # a patch that no picture in this filter reached, estimated from the filters on either side of it, fitted on stars where all three have data
        i, j, k = lab.index(f["layer"]), *[lab.index(x) for x in f["from"]]
        a = np.where(binary_erosion(np.isfinite(raw[i]), iterations=20, border_value=1), raw[i], np.nan)
        sky = [np.nanpercentile(raw[q], 30) for q in (i, j, k)]
        v, b, c = [blur_known(q, 1.5) - t for q, t in zip((a, raw[j], raw[k]), sky)]
        m = np.isfinite(v) & np.isfinite(b) & np.isfinite(c)
        m &= v > np.nanpercentile(v, 95)
        w = 1 / np.sqrt(v[m])
        p = np.linalg.lstsq(np.stack([b[m] * w, c[m] * w], axis=1), v[m] * w, rcond=None)[0]
        est = np.maximum(p[0], 0) * (raw[j] - sky[1]) + np.maximum(p[1], 0) * (raw[k] - sky[2]) + sky[0]
        print(f"{f['layer']}: {(np.isfinite(est) & ~np.isfinite(a)).mean() * 100:.1f}% of the grid estimated as {p[0]:.3g} x {f['from'][0]} + {p[1]:.3g} x {f['from'][1]}", flush=True)
        raw[i] = feather(a, est)
    return raw


def combine(src, i, partdir):
    lay = src["layers"][i]
    # "part" names the saved piece file when the layer list has changed since the download
    pieces, ids, shape, _ = load_pieces(os.path.join(partdir, f"{lay.get('part', i)}.npz"))
    print(f"== layer {i}: {lay['label']} from {len(pieces)} pieces", flush=True)
    if lay["mission"] == "HST":
        lb = (lay.get("hubble") or {}).get("level_box") or {}
        pieces = [chip_level(p, next((v for k, v in lb.items() if n.startswith(k)), None)) for p, n in zip(pieces, ids)]
        db = (lay.get("hubble") or {}).get("drop_box") or {}
        pieces = [drop_boxes(p, next((v for k, v in db.items() if n.startswith(k)), None)) for p, n in zip(pieces, ids)]
        gn = (lay.get("hubble") or {}).get("gain") or {}
        pieces = [(p[0], p[1], p[2] * next((v for k, v in gn.items() if n.startswith(k)), 1)) for p, n in zip(pieces, ids)]
        wt = (lay.get("hubble") or {}).get("weight") or {}
        bk = tuple((lay.get("hubble") or {}).get("backup") or [])
        spare = [p for b in bk for p, n in zip(pieces, ids) if n.startswith(b)]
        wt = [next((v for k, v in wt.items() if n.startswith(k)), 1) for n in ids if not (bk and n.startswith(bk))] if wt else None
        pieces = [p for p, n in zip(pieces, ids) if not (bk and n.startswith(bk))]
        if src.get("hubble", {}).get("trail_pieces"):
            pieces = destreak_pieces(pieces, ids, (lay.get("hubble") or {}).get("trail_angle"))
        a = level_pieces(pieces, shape, weights=wt)
        zone = np.zeros(shape, np.uint8)
        for b in list(lb.values())[:1]:
            zone[max(b[2], 0):b[3], max(b[0], 0):b[1]] = 1
        for p in spare:
            a = join_backup(a, p, shape, zone)
        ZONES[lay["label"]] = zone
        rs = (lay.get("hubble") or {}).get("round_stars") or src.get("hubble", {}).get("round_stars")
        if rs:
            g, _ = grid_wcs(src)
            for ra, dec, r in rs:
                sx, sy = g.all_world2pix([[ra, dec]], 0)[0]
                a = round_star(a, float(sx), float(sy), int(r))
                print(f"  rounded the bright star at {ra:.5f} {dec:+.5f} (radius {int(r)} px)", flush=True)
        for t in src.get("hubble", {}).get("trails", []):
            a = destreak(a, t["angle"], length=t.get("length", 15), k=t.get("k", 6.0), width=t.get("width", 9), grow=t.get("grow", 1))
        ids = [x for x in ids]
    elif lay["mission"] == "Roman":
        near = [(*grid_wcs(src)[0].all_world2pix([[ra, dec]], 0)[0], r) for ra, dec, r in src["roman"].get("keep_spikes", [])]
        a = level_pieces(pieces, shape, edge=src["roman"].get("edge", 2), min_overlap=2000, keep_cores=bool(src["roman"].get("fill_holes")), core_rim=src["roman"].get("core_rim", 30), spare=near)
        for ra, dec, r in src["roman"].get("star_arcs", []):
            sx, sy = grid_wcs(src)[0].all_world2pix([[ra, dec]], 0)[0]
            a = roman_star_arc(a, float(sx), float(sy), int(r))
        if src["roman"].get("level_sky"):
            a = roman_level_sky(a, grid_wcs(src)[0], **src["roman"]["level_sky"])
        if src["roman"].get("wide_seams"):
            # broad stripes, taken out before the sky is evened cell by cell
            for opt in src["roman"]["wide_seams"]:
                a = roman_seams(a, **opt)
        if src["roman"].get("sky_mesh"):
            a = roman_sky_mesh(a, src["roman"]["sky_mesh"])
        if "seams" in src["roman"]:
            a = roman_seams(a, None if src["roman"]["seams"] is True else float(src["roman"]["seams"]))
    else:
        a = spitzer_join(pieces, ids, shape, src["spitzer"].get("join", "short"))
        ids = [x for x in ids if ("-short" in x) == (src["spitzer"].get("join", "short") == "short")]
    return a, ids


def longest_run(v):
    # Start and length of the longest run of True in a 1-D array.
    d = np.diff(np.concatenate([[0], v.astype(np.int8), [0]]))
    starts, ends = np.where(d == 1)[0], np.where(d == -1)[0]
    if not starts.size:
        return 0, 0
    k = int(np.argmax(ends - starts))
    return int(starts[k]), int(ends[k] - starts[k])


def best_box(cover, aspect=(0.75, 1.34), middle=0.3, focus=None):
    # Largest upright rectangle where every layer has data, the shape stays near square and the subject's center (focus as grid pixel x, y, else the grid center) sits in the middle part, found on a coarse grid.
    f = 8
    h, w = cover.shape[0] // f, cover.shape[1] // f
    c = cover[:h * f, :w * f].reshape(h, f, w, f).mean(axis=(1, 3)) >= 0.995
    cy, cx = (h / 2.0, w / 2.0) if focus is None else (focus[1] / f, focus[0] / f)
    lo, hi = 0.5 - middle / 2, 0.5 + middle / 2
    best = (0, 0, 0, 0, 0)
    for y0 in range(h):
        run = c[y0].copy()
        for y1 in range(y0, h):
            run &= c[y1]
            if not run.any():
                break
            x0, wd = longest_run(run)
            ht = y1 - y0 + 1
            if not lo <= (cy - y0) / ht <= hi:
                continue
            wd = min(wd, int(ht * aspect[1]))
            if wd < ht * aspect[0]:
                continue
            # slide the box sideways so the center sits in its middle part, if the run allows
            xs = int(round(cx - wd / 2.0))
            x0 = min(max(x0, xs), x0 + max(0, longest_run(run)[1] - wd))
            if not lo <= (cx - x0) / wd <= hi:
                continue
            if wd * ht > best[0]:
                best = (wd * ht, y0, y1 + 1, x0, x0 + wd)
    _, y0, y1, x0, x1 = best
    return y0 * f, y1 * f, x0 * f, x1 * f


def gap_band(raw, f=16, ratio=1.45, grow=10):
    # Where the camera's detector gap left fewer exposures, pixel-to-pixel noise runs well above the rest of the picture; finds that band from block noise in any layer.
    m = np.zeros(raw[0].shape, bool)
    for a in raw:
        d = np.abs(np.diff(a, axis=1, append=np.nan))
        H, W = d.shape[0] // f * f, d.shape[1] // f * f
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            s = np.nanmedian(d[:H, :W].reshape(H // f, f, W // f, f).transpose(0, 2, 1, 3).reshape(H // f, W // f, -1), axis=2)
        b = median_filter(np.nan_to_num(s) > ratio * np.nanmedian(s), size=(9, 3))
        m[:H, :W] |= np.kron(b, np.ones((f, f), bool))
    return binary_dilation(m, iterations=grow)


def clean_hits(raw, where, k=3.0, quiet=3.0, only=None):
    # Replaces sharp spikes that show in one filter while every other filter is quiet at that spot (cosmic-ray hits) with the local median, inside `where`.
    meds = [median_filter(np.nan_to_num(a), size=5) for a in raw]
    z = []
    for a, m in zip(raw, meds):
        r = np.nan_to_num(a) - m
        v = r[where & np.isfinite(a)]
        z.append(r / (1.4826 * np.median(np.abs(v - np.median(v))) or 1e-6))
    zmax = [maximum_filter(x, size=3) for x in z]
    out = list(raw)
    for i in range(len(raw)):
        if only is not None and i not in only:
            continue
        others = np.all([zmax[j] < quiet for j in range(len(raw)) if j != i], axis=0)
        hit = binary_dilation((z[i] > k) & others & where, iterations=2) & where & np.isfinite(raw[i])
        print(f"layer {i}: replaced {100 * hit.sum() / max(where.sum(), 1):.2f}% of the cleaned area as cosmic-ray hits", flush=True)
        out[i] = np.where(hit, meds[i], raw[i]).astype(raw[i].dtype)
    return out


def deghost(a, box, size=9, feather=30):
    # Takes out a smooth reflection inside a box (grid y0, y1, x0, x1): subtracts the median-smoothed light above the box's sky level, filling star cores from around them so stars stay.
    y0, y1, x0, x1 = box
    s = np.nan_to_num(a[y0:y1, x0:x1]).astype(np.float32)
    sm = median_filter(s, size=size)
    edge = np.ones(s.shape, bool)
    edge[feather:-feather, feather:-feather] = False
    sky = np.median(sm[edge])
    sd = 1.4826 * np.median(np.abs(s - np.median(s)))
    d = gaussian_filter(sm - sky, 3)
    g = np.clip(d - 1.4826 * np.median(np.abs(d[edge] - np.median(d[edge]))), 0, None)
    star = binary_dilation(s - sm > 6 * sd, iterations=3)
    g = np.where(star, gaussian_filter(np.where(star, 0, g), 6) / np.maximum(gaussian_filter((~star).astype(np.float32), 6), 1e-3), g)
    w = np.zeros_like(s)
    w[feather:-feather, feather:-feather] = 1
    w = gaussian_filter(w, feather / 2)
    out = a.copy()
    out[y0:y1, x0:x1] = np.where(np.isfinite(a[y0:y1, x0:x1]), s - g * w, np.nan)
    return out


def finish_manifest(cfg, outdir):
    src = cfg["source"]
    target_dir = os.path.join(outdir, cfg["id"])
    mpath = os.path.join(target_dir, "manifest.json")
    m = json.load(open(mpath))
    m["credits"] = {"line": src["credit"], "made_by": "RRR + Claude"}
    m["sources"] = src["sources"]
    for layer, lay in zip(m["layers"], src["layers"]):
        layer["primary_source"] = lay["primary_source"]
        if layer.get("exposure_s") is None:
            layer.pop("exposure_s", None)
    if src.get("extra_preset"):
        p = dict(m["presets"][0])
        ep = src["extra_preset"]
        by_label = {l["label"]: l["id"] for l in m["layers"]}
        p["id"], p["name"] = ep["id"], ep["name"]
        p["colors"] = {by_label[k]: v for k, v in ep["colors"].items()}
        p["weights"] = {lid: ep.get("weights", {}).get(lab, m["presets"][0]["weights"][lid]) for lab, lid in by_label.items()}
        for k in ("black_point", "saturation", "stretch", "white_point"):
            if k in ep:
                p[k] = ep[k]
        m["presets"].insert(0, p) if ep.get("first") else m["presets"].append(p)
    with open(mpath, "w") as f:
        json.dump(m, f, indent=1)


def roman_fill_holes(raw, src):
    # Roman's commissioning visits left some detectors empty in one filter and saturated the brightest star cores in all; a hole another filter saw is filled from the nearest-wavelength filter, scaled to match around the hole, and a hole no filter saw is filled smoothly from its edge. Holes touching the grid's edge stay empty.
    nm = [lay["center_nm"] for lay in src["layers"]]
    fin = [np.isfinite(a) for a in raw]
    for i, a in enumerate(raw):
        lab, n = label(~fin[i])
        if not n:
            continue
        edge = set(np.unique(np.concatenate([lab[0], lab[-1], lab[:, 0], lab[:, -1]]))) - {0}
        sl = find_objects(lab)
        by_ratio = smooth = 0
        for k in range(1, n + 1):
            if k in edge:
                continue
            ys, xs = sl[k - 1]
            ys = slice(max(ys.start - 40, 0), ys.stop + 40)
            xs = slice(max(xs.start - 40, 0), xs.stop + 40)
            hole = lab[ys, xs] == k
            ring = binary_dilation(hole, iterations=15) & ~hole & fin[i][ys, xs]
            if ring.sum() < 50:
                continue
            left = hole.copy()
            for j in sorted(range(len(raw)), key=lambda j: abs(nm[j] - nm[i])):
                # a star or galaxy core too bright for this filter often shows most of the way in through another, so each filter in turn fills what it can
                seen = left & fin[j][ys, xs]
                if j == i or seen.sum() < 0.2 * hole.sum():
                    continue
                both = ring & fin[j][ys, xs]
                if both.sum() < 50:
                    continue
                near = both & binary_dilation(hole, iterations=5)
                both = near if near.sum() >= 50 else both
                aa, bb = np.polyfit(raw[j][ys, xs][both], a[ys, xs][both], 1)
                a[ys, xs][seen] = (raw[j][ys, xs] * aa + bb)[seen]
                left &= ~seen
                by_ratio += int(seen.sum())
                if not left.any():
                    break
            if left.any():
                now = np.isfinite(a[ys, xs])
                f = np.where(now, a[ys, xs], 0.0)
                w = now.astype(np.float32)
                out = a[ys, xs]
                for sig in (2, 4, 8, 16, 32, 64):
                    num, den = gaussian_filter(f, sig), gaussian_filter(w, sig)
                    todo = left & ~np.isfinite(out) & (den > 0.05)
                    out[todo] = num[todo] / den[todo]
                # the very middle of a core is at least as bright as its rim
                rim = binary_dilation(left, iterations=2) & now
                if rim.any() and hole.sum() < 2000:
                    out[left] = np.maximum(out[left], np.median(out[rim]))
                    if src["roman"].get("round_cores"):
                        # every filter was blinded here, so a flat fill would leave a dull disk; the light climbs toward the middle the way a star's does
                        gy, gx = np.nonzero(left)
                        r2 = (gy - gy.mean()) ** 2 + (gx - gx.mean()) ** 2
                        out[left] *= np.clip((left.sum() / np.pi + 1) / (r2 + 1), 1, 40)
                smooth += int(left.sum())
        print(f"  {src['layers'][i]['label']}: filled {by_ratio} pixels from a neighboring filter and {smooth} saturated pixels from their edge", flush=True)
    return raw


def build(cfg_path, partdir, outdir):
    cfg = json.load(open(cfg_path))
    src = cfg["source"]
    g, shape = grid_wcs(src)
    raw, chosen = [], []
    for i, lay in enumerate(src["layers"]):
        a, ids = combine(src, i, partdir)
        raw.append(a)
        c = lay["center_nm"]
        chosen.append({"obs_collection": lay["mission"], "filters": lay["label"], "instrument_name": lay["instrument"], "em_min": c, "em_max": c,
                       "obs_id": ids[0] if ids else lay["label"], "tiles": [{"obs_id": t} for t in ids], "t_exptime": None})
    if os.environ.get("SAVE_RAW"):
        np.savez(os.environ["SAVE_RAW"], *raw, **{"z_" + k: v for k, v in ZONES.items()})
    if src.get("pan_fill") or src.get("mix_fill"):
        raw = fill_layers(raw, src)
    keep = [i for i, l in enumerate(src["layers"]) if not l.get("helper")]
    if len(keep) < len(raw):
        # a helper layer only fills others in; it is not a layer of the finished subject
        raw, chosen = [raw[i] for i in keep], [chosen[i] for i in keep]
        src["layers"] = [src["layers"][i] for i in keep]
    cl = src.get("clean") or {}
    if cl.get("gap_band"):
        band = gap_band(raw)
        print(f"detector-gap band covers {100 * band.mean():.1f}% of the grid", flush=True)
        for _ in range(cl.get("rounds", 2)):
            raw = clean_hits(raw, band, cl.get("k", 3.0), cl.get("quiet", 3.0))
    for lab in cl.get("smooth_band", []):
        # the band's extra noise in a faint narrowband layer shows as streaks once that layer is brightened, so there its spikes are clipped and its noise scaled down to match the rest, faded in at the band's edges
        i = [l["label"] for l in src["layers"]].index(lab)
        a = np.nan_to_num(raw[i])
        med = median_filter(a, size=9)
        r = a - med
        fin = np.isfinite(raw[i])
        sf = 1.4826 * np.median(np.abs(r[~band & fin]))
        sb = 1.4826 * np.median(np.abs(r[band & fin]))
        tamed = med + np.clip(r, -3 * sb, 3 * sb) * (sf / max(sb, 1e-9))
        print(f"{lab}: band noise {sb / max(sf, 1e-9):.1f} times the rest; scaled down to match", flush=True)
        w = gaussian_filter(band.astype(np.float32), 8)
        raw[i] = np.where(fin, w * tamed + (1 - w) * raw[i], np.nan).astype(raw[i].dtype)
    for lab in cl.get("everywhere", []):
        i = [l["label"] for l in src["layers"]].index(lab)
        raw = clean_hits(raw, np.ones(raw[0].shape, bool), cl.get("k_everywhere", 4.5), cl.get("quiet", 3.0), only=[i])
    for gb in cl.get("ghosts", []):
        print(f"taking out a reflection in box {gb}", flush=True)
        raw = [deghost(a, gb) for a in raw]
    if src.get("roman", {}).get("fill_holes"):
        raw = roman_fill_holes(raw, src)
    cover = np.all([np.isfinite(a) for a in raw], axis=0)
    if src.get("edge_trim"):
        # keeps the crop this many pixels clear of the noisy outermost rows of any picture
        cover &= binary_erosion(binary_closing(cover, iterations=12, border_value=0) | cover, iterations=src["edge_trim"])
    focus = None
    if src.get("focus"):
        fx, fy = g.all_world2pix([[src["focus"]["ra"], src["focus"]["dec"]]], 0)[0]
        focus = (float(fx), float(fy))
        print(f"keeping {src['focus'].get('name', 'the focus')} near the middle (grid x {fx:.0f}, y {fy:.0f})", flush=True)
    # box_aspect lets a tall or wide subject pick a crop shape outside the near-square default (width over height, min and max)
    y0, y1, x0, x1 = best_box(cover, aspect=tuple(src.get("box_aspect", (0.75, 1.34))), focus=focus, middle=src.get("focus", {}).get("middle", 0.3))
    if src.get("frame"):
        # a frame chosen by eye, in grid pixels
        x0, x1, y0, y1 = src["frame"]
    if src.get("box_arcsec"):
        # a fixed crop in arcseconds around the focus or grid center, keeping places a layer doesn't reach as empty (black) sky
        bw, bh = [int(round(v / src["arcsec_per_pixel"])) for v in src["box_arcsec"]]
        cx, cy = focus if focus else (shape[1] / 2.0, shape[0] / 2.0)
        x0, y0 = max(0, int(round(cx - bw / 2.0))), max(0, int(round(cy - bh / 2.0)))
        x1, y1 = min(shape[1], x0 + bw), min(shape[0], y0 + bh)
        print(f"keeping a fixed {src['box_arcsec'][0]} x {src['box_arcsec'][1]} arcsec box; {100 * cover[y0:y1, x0:x1].mean():.0f}% of it has every layer", flush=True)
    print(f"every layer covers the box x {x0}-{x1}, y {y0}-{y1} ({(x1 - x0) * src['arcsec_per_pixel'] / 60:.1f} x {(y1 - y0) * src['arcsec_per_pixel'] / 60:.1f} arcmin)", flush=True)
    raw = [a[y0:y1, x0:x1] for a in raw]
    g.wcs.crpix = [g.wcs.crpix[0] - x0, g.wcs.crpix[1] - y0]
    if os.environ.get("SAVE_COMBINED"):
        np.savez_compressed(os.environ["SAVE_COMBINED"], *raw)
    grid = {"arcsec_per_pixel": src["arcsec_per_pixel"], "wcs": g.to_header().tostring()}
    fin = cfg.get("finish") or None
    manifest = ex.build(cfg, chosen, raw, grid, None, None, outdir, fin)
    finish_manifest(cfg, outdir)
    print(f"done: {len(manifest['layers'])} layers for {cfg['id']}", flush=True)


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "part":
        part(sys.argv[2], sys.argv[3], int(sys.argv[4]))
    else:
        build(sys.argv[2], sys.argv[3], sys.argv[4])
