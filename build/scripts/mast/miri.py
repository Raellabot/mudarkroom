# Cleaning steps for Webb MIRI mosaics whose filters share one pixel grid: a quarter turn, steps between tiles, lines along the detector rows of bright stars, uneven background in the longest filter, and noise finer than a filter can resolve.
import warnings
import numpy as np
from scipy.ndimage import gaussian_filter, gaussian_filter1d, map_coordinates, median_filter

BLOCK = 10


def log(*a):
    print(*a, flush=True)


def blocks(a, b=BLOCK, pct=40):
    H, W = a.shape[0] // b * b, a.shape[1] // b * b
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return np.nanpercentile(a[:H, :W].reshape(H // b, b, W // b, b).transpose(0, 2, 1, 3).reshape(H // b, W // b, -1), pct, axis=2)


def unblock(m, shape, b=BLOCK):
    # smooth block map back to full size, block centers kept in place
    y = np.clip((np.arange(shape[0]) + 0.5) / b - 0.5, 0, m.shape[0] - 1)
    x = np.clip((np.arange(shape[1]) + 0.5) / b - 0.5, 0, m.shape[1] - 1)
    return map_coordinates(m, np.meshgrid(y, x, indexing="ij"), order=1).astype(np.float32)


def smoothstep(t):
    t = np.clip(t, 0, 1)
    return t * t * (3 - 2 * t)


def tile_step(a, starts, ends, along, jump, reach=260, fade=120, axis=1):
    # Two neighboring tiles that disagree by `jump` (first minus second): the second tile's dithers begin at `starts` and the first tile's end at `ends`, so where they overlap the step comes in parts. Each side takes half of it, fading out `reach` pixels from the overlap and past the ends of `along`.
    if axis == 0:
        return tile_step(a.T, starts, ends, along, jump, reach, fade, 1).T
    n = np.arange(a.shape[1], dtype=np.float32)
    second = sum(np.clip(n - s + 0.5, 0, 1) for s in starts)
    first = sum(np.clip(e - n + 0.5, 0, 1) for e in ends)
    prof = (0.5 - second / (first + second)) * smoothstep(1 - np.maximum(np.maximum(starts[0] - n, n - ends[-1]), 0) / reach)
    r = np.arange(a.shape[0], dtype=np.float32)
    past = smoothstep((r - along[0]) / fade + 1) * smoothstep((along[1] - r) / fade + 1)
    return a - (jump * past[:, None] * prof[None, :]).astype(np.float32)


def star_line(a, pos, span, half=9, win=121, axis=1, limit=None, trust=None):
    # Takes out the thin line a very bright star leaves along its detector rows: in the few rows around `pos`, what stands above or below the rows on either side, averaged along the row over `win` pixels, is subtracted. `span` leaves out the star itself; past the stretch in `trust` (where a galaxy or cloud sits on the line) the line keeps its last trusted brightness.
    if axis == 0:
        return star_line(a.T, pos, span, half, win, 1, limit, trust).T
    out = a.copy()
    y0, y1 = pos - half, pos + half + 1
    pad = 3 * half
    s = a[y0 - pad:y1 + pad, span[0]:span[1]]
    yy = np.arange(s.shape[0], dtype=np.float32)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        lo, hi = np.nanmedian(s[:pad], axis=0), np.nanmedian(s[-pad:], axis=0)
    f = (yy / (s.shape[0] - 1))[:, None]
    d = np.nan_to_num(s - (lo * (1 - f) + hi * f))[pad:-pad]
    sd = 1.4826 * np.median(np.abs(d)) or 1e-6
    line = np.stack([gaussian_filter1d(median_filter(np.clip(r, -4 * sd, 4 * sd), size=win, mode="nearest"), win / 6) for r in d])
    if trust:
        t0, t1 = max(trust[0] - span[0], 0), min(trust[1] - span[0], line.shape[1])
        line = np.pad(line[:, t0:t1], ((0, 0), (t0, line.shape[1] - t1)), mode="edge")
    if limit == "dark":
        line = np.minimum(line, 0)
    if limit == "bright":
        line = np.maximum(line, 0)
    line *= smoothstep(np.minimum(np.arange(len(line)) + 1, len(line) - np.arange(len(line))) / 3)[:, None]
    out[pos - half:pos + half + 1, span[0]:span[1]] -= line.astype(np.float32)
    log(f"  star line at {pos}: up to {np.abs(line).max():.3g} taken out over {span[1] - span[0]} px")
    return out


def even_background(a, ref, faint=70, sigma=12, passes=6):
    # Large uneven patches in a filter's faint sky (a detector effect) are taken out by comparing it, over areas far larger than any star, with the next filter; only blocks faint in the next filter count and the correction is smooth, so nothing smaller than a few arcseconds changes.
    m, r = blocks(a), blocks(ref)
    ok = np.isfinite(m) & np.isfinite(r)
    use = ok & (r < np.percentile(r[ok], faint))
    ratio, base = np.polyfit(r[use], m[use], 1)
    use2 = use.copy()
    for _ in range(passes):
        res = m - (ratio * r + base)
        s = 1.4826 * np.median(np.abs(res[use2] - np.median(res[use2])))
        use2 = use & (np.abs(res - np.median(res[use2])) < 4 * s)
        ratio, base = np.polyfit(r[use2], m[use2], 1)
    ratio = max(ratio, 0)
    res = np.where(use, m - (ratio * r + base), 0)
    w = gaussian_filter(use.astype(np.float32), sigma)
    corr = gaussian_filter(res, sigma) / np.maximum(w, 0.02)
    log(f"  background evened out: ratio to the next filter {ratio:.2f}, correction from {corr.min():.2f} to {corr.max():.2f}")
    return a - unblock(corr, a.shape)


def clean(raw, names, opt):
    a = [np.where(x == 0, np.nan, x) for x in raw]
    if opt.get("turn") == "cw":   # a quarter turn moves pixels without resampling (rows run bottom to top here)
        a = [x.T[::-1] for x in a]
    for s in opt.get("steps", []):
        i = names.index(s["filter"])
        a[i] = tile_step(a[i], s["starts"], s["ends"], s["along"], s["jump"], s.get("reach", 260), s.get("fade", 120), s.get("axis", 1))
    for s in opt.get("lines", []):
        for f in s["filters"]:
            i = names.index(f)
            a[i] = star_line(a[i], s["pos"], s["span"], s.get("half", 9), s.get("win", 121), s.get("axis", 1), s.get("limit"), s.get("trust"))
    for f, g in opt.get("even", {}).items():
        a[names.index(f)] = even_background(a[names.index(f)], a[names.index(g)], **opt.get("even_with", {}))
    for f, s in opt.get("smooth", {}).items():   # below the filter's own resolution, so only noise goes
        i = names.index(f)
        m = np.isfinite(a[i])
        a[i] = np.where(m, gaussian_filter(np.where(m, a[i], 0), s) / np.maximum(gaussian_filter(m.astype(np.float32), s), 1e-3), np.nan).astype(np.float32)
    if opt.get("crop"):
        y0, y1, x0, x1 = opt["crop"]
        a = [x[y0:y1, x0:x1] for x in a]
        log(f"  cropped to {x1 - x0}x{y1 - y0} px; {100 * np.mean([np.isfinite(x).mean() for x in a]):.2f}% filled")
    if opt.get("cap"):   # star cores hundreds of times brighter than the dust are held at one ceiling in every filter, so a core shows as one solid point instead of rings of single colors
        for i, x in enumerate(a):
            lo = np.nanpercentile(x, 1)
            top = np.nanpercentile(x - lo, 99.7)
            c = opt["cap"] * top
            v = x - lo
            a[i] = (lo + np.where(v > c / 2, c - (c / 2) * np.exp(-(v - c / 2) / (c / 2)), v)).astype(np.float32)
    return a
