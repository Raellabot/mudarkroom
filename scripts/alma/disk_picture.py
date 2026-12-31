# Pictures of protoplanetary disks from the DSHARP continuum images in the ALMA archive, in one color (pink); usage: disk_picture.py OUTDIR [PROGRAM] [NAME ...]  (no names = all)
import io, json, os, re, sys, tarfile, time, urllib.parse, urllib.request
import numpy as np
from astropy.io import fits
from PIL import Image, ImageDraw, ImageFont
from scipy.ndimage import gaussian_filter, label

ROOT = "https://almascience.eso.org/almadata/lp/DSHARP/"
DV = "https://dataverse.harvard.edu/api/access/datafile/"
SV = "https://almascience.eso.org/almadata/sciver/"
# exoALMA continuum images on Harvard Dataverse (doi:10.7910/DVN/6HWZWA): disk name and file id.
EXOALMA = {"AA Tau": 11118867, "CQ Tau": 11118851, "DM Tau": 11118844, "HD 135344B": 11118863, "HD 143006": 11118860, "HD 34282": 11118864, "J1604-2130": 11118843, "J1615-3255": 11118855,
           "J1842-3532": 11118853, "J1852-3700": 11118869, "LkCa 15": 11118870, "MWC 758": 11118858, "PDS 66": 11118846, "SY Cha": 11118856, "V4046 Sgr": 11118848}
GMAUR = {"GM Aur band 6": "GMAurB6continuumfinal.image.fits", "GM Aur band 4": "GMAurB4continuumfinal.image.fits"}
HLTAU = {"HL Tau band 3": "HLTauBand3/HLTau_Band3_ReferenceImages.tgz", "HL Tau band 4": "HLTauBand4/HLTau_Band4_ReferenceImages.tgz", "HL Tau band 6": "HLTauBand6/HLTau_Band6_ReferenceImages.tgz",
         "HL Tau band 7": "HLTauBand7/HLTau_Band7_ReferenceImages.tgz"}
CREDITS = {
    "dsharp": "DSHARP large program image (Andrews et al. 2018, ApJL 869, L41), ALMA (ESO/NAOJ/NRAO)",
    "exoalma": "exoALMA large program image (Teague et al. 2025, Loomis et al. 2025; data CC0 on Harvard Dataverse, doi:10.7910/DVN/6HWZWA), ALMA (ESO/NAOJ/NRAO)",
    "gmaur": "Huang et al. 2020, data from 'A multi-frequency ALMA characterization of substructures in the GM Aur protoplanetary disk' (Zenodo doi:10.5281/zenodo.3628656, CC BY 4.0), ALMA (ESO/NAOJ/NRAO)",
    "hltau": "ADS/JAO.ALMA#2011.0.00015.SV, ALMA Partnership et al. 2015 (ApJL, HL Tau long baseline campaign), ALMA (ESO/NAOJ/NRAO)",
}
# Mean continuum frequencies for images whose header gives a line instead (exoALMA: Curone et al. 2025; GM Aur: the header's own frequency axis).
FREQ = {**{n: 331.57e9 for n in EXOALMA}, "GM Aur band 6": 260.745e9, "GM Aur band 4": 144.988e9}
SAVED = os.environ.get("SAVED_DIR", "")   # a results folder whose saved crops are redrawn instead of downloading
FAILS = {}   # failed requests by host
UA = os.environ.get("CONTACT_INFO") or "CONTACT-INFO"
PINK = np.array([0xFA, 0x19, 0x91]) / 255.0   # her favorite pink, #fa1991
WORK = os.environ.get("WORK_DIR", "work")
BLACK_SIGMA = float(os.environ.get("BLACK_SIGMA", "1.0"))   # noise levels taken as black
SOFT_SIGMA = float(os.environ.get("SOFT_SIGMA", "5.0"))   # noise levels where the stretch bends
WHITEN = float(os.environ.get("WHITEN", "0.35"))   # how far the brightest pixels go toward white


# The DSHARP file names with the usual spacing for titles.
PRETTY = {"AS205": "AS 205", "AS209": "AS 209", "DoAr25": "DoAr 25", "DoAr33": "DoAr 33", "Elias20": "Elias 20", "Elias24": "Elias 24", "Elias27": "Elias 2-27", "GWLup": "GW Lup",
          "HD142666": "HD 142666", "HD143006": "HD 143006", "HD163296": "HD 163296", "HTLup": "HT Lup", "IMLup": "IM Lup", "MYLup": "MY Lup", "RULup": "RU Lup", "SR4": "SR 4",
          "Sz114": "Sz 114", "Sz129": "Sz 129", "WSB52": "WSB 52", "WaOph6": "Wa Oph 6"}
# Systems with companions far from the main disk: the crop follows the main disk only.
MAIN_ONLY = {"HTLup", "HL Tau band 3"}
MIN_HALF = {"HL Tau band 4": 200}   # smallest half width of the crop in pixels, where it is not 120


def log(msg):
    print(f"[{time.time() - T0:6.0f}s] {msg}", flush=True)


# Reads a URL and returns the bytes; a host that failed three times in one run is not asked again.
def get_bytes(url, timeout=300):
    host, last = urllib.parse.urlparse(url).netloc, "stopped after three failed requests"
    while FAILS.get(host, 0) < 3:
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": UA}), timeout=timeout) as r:
                return r.read()
        except Exception as e:  # noqa: BLE001
            last = e
            FAILS[host] = FAILS.get(host, 0) + 1
            time.sleep(5 * FAILS[host])
    raise RuntimeError(f"{url}: {str(last)[:160]}")


# The disk names the DSHARP folder has a continuum image for.
def all_names(program):
    if program == "exoalma":
        return list(EXOALMA)
    if program == "gmaur":
        return list(GMAUR)
    if program == "hltau":
        return list(HLTAU)
    html = get_bytes(ROOT).decode("utf-8", "replace")
    return sorted({m for m in re.findall(r'href="images/([^"?/]+)_continuum\.fits"', html)})


# Downloads what a disk needs into WORK and returns the FITS paths to draw (one for most disks, several for the HL Tau bundles).
def fetch(program, name):
    os.makedirs(WORK, exist_ok=True)
    tag = re.sub(r"[^A-Za-z0-9]+", "_", name)
    if program == "hltau":
        tgz = os.path.join(WORK, tag + ".tgz")
        open(tgz, "wb").write(get_bytes(SV + HLTAU[name]))
        paths = []
        with tarfile.open(tgz) as t:
            for m in t.getmembers():
                if m.isfile() and m.name.lower().endswith(".fits"):
                    log(f"{name}: {m.name} ({m.size / 1e6:.0f} MB)")
                    if name.endswith("band 4") and "apcal" not in m.name:   # the band 4 bundle also holds the unfinished self-calibration steps
                        continue
                    if re.search(r"(alpha|psf|residual|mask|model|\.pb\.|\.flux)", m.name, re.I) or not re.search(r"(pbcor\.fits|image\.tt0\.fits|image\.fits)$", m.name, re.I):
                        continue
                    dest = os.path.join(WORK, f"{tag}__{os.path.basename(m.name)}")
                    open(dest, "wb").write(t.extractfile(m).read())
                    paths.append(dest)
        os.remove(tgz)
        return paths
    path = os.path.join(WORK, f"{tag}.fits")
    if not os.path.exists(path):
        url = {"dsharp": f"{ROOT}images/{name}_continuum.fits", "exoalma": f"{DV}{EXOALMA.get(name)}", "gmaur": f"https://zenodo.org/api/records/3628656/files/{GMAUR.get(name)}/content"}[program]
        open(path, "wb").write(get_bytes(url))
    return [path]


# The image as a 2D array in Jy/beam with north up and east left, plus the header facts the picture needs.
def load(path, name):
    with fits.open(path) as h:
        head, data = h[0].header, np.squeeze(h[0].data).astype(np.float32)
    if data.ndim != 2:
        raise RuntimeError(f"{name}: the image has shape {data.shape}, not 2D")
    pix = abs(float(head["CDELT2"])) * 3600.0   # arcsec per pixel
    if float(head["CDELT1"]) > 0:
        data = data[:, ::-1]   # east to the left
    data = data[::-1]   # first row at the bottom in FITS; north up on screen
    freq = 0.0
    for key in ("CRVAL3", "CRVAL4", "RESTFRQ"):   # the frequency axis first: RESTFRQ is often just a spectral line near the band
        v = float(head.get(key, 0) or 0)
        if v > 1e9:
            freq = v
            break
    info = {"pixel_arcsec": pix, "bmaj_arcsec": float(head.get("BMAJ", 0) or 0) * 3600.0, "bmin_arcsec": float(head.get("BMIN", 0) or 0) * 3600.0, "bpa_deg": float(head.get("BPA", 0) or 0),
            "object": str(head.get("OBJECT", name)), "frequency_hz": FREQ.get(name, freq), "header_rest_hz": float(head.get("RESTFRQ", 0) or 0), "bunit": str(head.get("BUNIT", ""))}
    return np.nan_to_num(data), info


# The saved crops of an earlier run as (stem, crop, info, noise), with the pixel size and frequency put right.
def load_saved(names):
    for name in names:
        stem = re.sub(r"[^A-Za-z0-9+]+", "-", name).strip("-")
        z = np.load(os.path.join(SAVED, "samples", f"{stem}.npz"))
        info = json.loads(str(z["info"]))
        info["pixel_arcsec"] *= int(z["binned"])
        info["frequency_hz"] = FREQ.get(name, info["frequency_hz"])
        yield name, stem, z["data"], info, float(z["sigma"])


# Noise level from the outer ring of the image, where there is no disk; robust against stray bright pixels.
def noise_of(a):
    h, w = a.shape
    m = np.ones(a.shape, bool)
    m[int(h * 0.15):int(h * 0.85), int(w * 0.15):int(w * 0.85)] = False
    m &= a != 0   # blank (zero) pixels outside the primary beam carry no noise
    if m.sum() < 1000:
        m = a != 0
    return 1.4826 * float(np.median(np.abs(a[m] - np.median(a[m]))))


# A square box around everything clearly above the noise, with a margin.
def crop_box(a, sigma, pix, beam_px, main_only=False, min_half=120):
    s = gaussian_filter(a, max(1.0, beam_px / 2.0))
    ss = noise_of(s)
    mask = s > 5.0 * ss
    if main_only and mask.any():   # join the rings of the main disk, then keep only the piece that holds the brightest pixel
        grown = gaussian_filter(mask.astype(np.float32), 25.0) > 0.05
        lab, _ = label(grown)
        py, px = np.unravel_index(np.argmax(s), s.shape)
        mask = mask & (lab == lab[py, px])
    ys, xs = np.where(mask)
    if ys.size < 50:
        return 0, a.shape[0], 0, a.shape[1]
    ylo, yhi = np.percentile(ys, [0.5, 99.5])   # percentiles, so a few noise pixels cannot stretch the box
    xlo, xhi = np.percentile(xs, [0.5, 99.5])
    cy, cx = (ylo + yhi) / 2.0, (xlo + xhi) / 2.0
    half = max(yhi - ylo, xhi - xlo) / 2.0 * 1.25 + 40
    half = max(half, min_half, round(0.6 / pix, 3))   # at least 0.6 arcsec each side
    y0, x0 = int(max(0, cy - half)), int(max(0, cx - half))
    y1, x1 = int(min(a.shape[0], cy + half)), int(min(a.shape[1], cx + half))
    side = min(y1 - y0, x1 - x0)
    return y0, y0 + side, x0, x0 + side


# Pink ramp: black to the pink, then the brightest part toward white.
def pink_ramp(t):
    t = np.clip(t, 0, 1)[..., None]
    low = PINK * np.clip(t / 0.75, 0, 1)
    k = np.clip((t - 0.75) / 0.25, 0, 1) * WHITEN
    rgb = low + k * (1.0 - low)
    return np.clip(rgb, 0, 1)


def stretch(a, sigma):
    x = np.clip((a - BLACK_SIGMA * sigma) / sigma, 0, None)
    soft = max(SOFT_SIGMA - BLACK_SIGMA, 0.5)
    top = float(np.percentile(x, 99.97))
    return np.clip(np.arcsinh(x / soft) / np.arcsinh(max(top, soft) / soft), 0, 1)


def nice_bar(width_arcsec):
    for v in (2.0, 1.0, 0.5, 0.25, 0.2, 0.1, 0.05):
        if v <= width_arcsec * 0.25:
            return v
    return 0.05


def font(size):
    try:
        return ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", size)
    except OSError:
        return ImageFont.load_default()


# The beam as a white ellipse on a square mask: full widths in pixels, long axis turned east of north.
def beam_mask(major, minor, angle):
    n, over = int(np.ceil(major)) + 4, 8
    big = Image.new("L", (n * over, n * over), 0)
    c, x, y = n * over / 2.0, major * over / 2.0, minor * over / 2.0
    ImageDraw.Draw(big).ellipse([c - x, c - y, c + x, c + y], fill=255)
    return big.rotate(angle - 90, resample=Image.BICUBIC).resize((n, n), Image.LANCZOS)   # the ellipse starts with its long axis horizontal


# The picture with the beam in the lower left, a scale bar in the lower right and a title and credit bar.
def make_picture(a, info, name, sigma):
    t = stretch(a, sigma)
    img = Image.fromarray((pink_ramp(t) * 255).astype(np.uint8))
    h, w = a.shape
    k = 1000.0 / w if w < 1000 else 1.0
    if k > 1:
        img = img.resize((int(w * k), int(h * k)), Image.LANCZOS)
        w, h = img.size
    scale = info["pixel_arcsec"] / k   # arcsec per pixel of the finished picture
    d = ImageDraw.Draw(img)
    pad = max(18, w // 30)
    if info["bmaj_arcsec"] > 0:
        ell = beam_mask(info["bmaj_arcsec"] / scale, info["bmin_arcsec"] / scale, info["bpa_deg"])
        img.paste((255, 255, 255), (pad, h - pad - ell.size[1]), ell)
    bar = nice_bar(w * scale)
    bx1, by = w - pad, h - pad
    bx0 = bx1 - bar / scale
    d.line([bx0, by, bx1, by], fill=(255, 255, 255), width=max(2, w // 400))
    f = font(max(12, w // 55))
    label = f"{bar:g} arcsec"
    d.text(((bx0 + bx1) / 2 - d.textlength(label, font=f) / 2, by - f.size - 10), label, fill=(255, 255, 255), font=f)
    d.text((pad, pad), name, fill=(255, 255, 255), font=font(max(16, w // 32)))
    f2 = font(max(11, w // 70))
    freq = f"at {info['frequency_hz'] / 1e9:.0f} GHz (about {299792458.0 / info['frequency_hz'] * 1000:.2f} mm)" if info["frequency_hz"] > 1e9 else ""
    beam = f" ({info['bmaj_arcsec'] * 1000:.0f} x {info['bmin_arcsec'] * 1000:.0f} mas)" if info["bmaj_arcsec"] > 0 else ""
    text = (f"ALMA continuum {freq}; one color, pink = brightness; white ellipse = beam{beam}. {CREDITS[PROGRAM]}; stretched and colored by this project (Raellabot).").replace("continuum ;", "continuum;")
    probe = ImageDraw.Draw(Image.new("RGB", (4, 4)))
    lines, cur = [], ""
    for word in text.split():
        if cur and probe.textlength(cur + " " + word, font=f2) > w - 2 * pad:
            lines.append(cur)
            cur = word
        else:
            cur = (cur + " " + word).strip()
    lines.append(cur)
    band = 16 + len(lines) * (f2.size + 6)
    canvas = Image.new("RGB", (w, h + band), (0, 0, 0))
    canvas.paste(img, (0, 0))
    dc = ImageDraw.Draw(canvas)
    for i, line in enumerate(lines):
        dc.text((pad, h + 8 + i * (f2.size + 6)), line, fill=(235, 235, 235), font=f2)
    return canvas


def main():
    global PROGRAM
    out = sys.argv[1]
    args = sys.argv[2:]
    PROGRAM = args.pop(0) if args and args[0] in CREDITS else "dsharp"
    os.makedirs(os.path.join(out, "samples"), exist_ok=True)
    names = [a.replace("_", " ") if PROGRAM != "dsharp" else a for a in args] or all_names(PROGRAM)
    log(f"{PROGRAM}: {len(names)} disks: {names}")
    listing = os.path.join(out, "recipes.json")
    recipes = json.load(open(listing)) if os.path.exists(listing) else []   # several programs can share one folder
    before = len(recipes)
    if SAVED:
        for name, stem, crop, info, sigma in load_saved(names):
            make_picture(crop, info, PRETTY.get(name, name), sigma).save(os.path.join(out, f"{stem}-pink.jpg"), quality=92)
            recipes.append({"name": name, "program": PROGRAM, "file": f"{os.path.basename(SAVED)}/samples/{stem}.npz", "sigma_jy_beam": sigma, "peak_over_sigma": float(crop.max() / sigma), "crop_px": [crop.shape[1], crop.shape[0]], "info": info})
            log(f"{stem}: redrawn from the saved crop, {info['frequency_hz'] / 1e9:.1f} GHz")
        names = []
    for name in names:
        try:
            for path in fetch(PROGRAM, name):
                stem = re.sub(r"[^A-Za-z0-9+]+", "-", name).strip("-") if PROGRAM != "hltau" else re.sub(r"[^A-Za-z0-9+]+", "-", name + "-" + os.path.basename(path).split("__", 1)[1][:-5]).strip("-")
                a, info = load(path, name)
                sigma = noise_of(a)
                beam_px = max(info["bmaj_arcsec"] / info["pixel_arcsec"], 3.0)
                y0, y1, x0, x1 = crop_box(a, sigma, info["pixel_arcsec"], beam_px, name in MAIN_ONLY, MIN_HALF.get(name, 120))
                crop = a[y0:y1, x0:x1]
                small = crop
                if min(crop.shape) > 1000:   # keep the saved copy small enough for the results branch
                    n2 = (crop.shape[0] // 2) * 2, (crop.shape[1] // 2) * 2
                    small = crop[:n2[0], :n2[1]].reshape(n2[0] // 2, 2, n2[1] // 2, 2).mean(axis=(1, 3))
                np.savez_compressed(os.path.join(out, "samples", f"{stem}.npz"), data=small.astype(np.float32), binned=int(small is not crop) + 1, sigma=sigma, info=json.dumps(info))
                make_picture(crop, info, PRETTY.get(name, name), sigma).save(os.path.join(out, f"{stem}-pink.jpg"), quality=92)
                recipes.append({"name": name, "program": PROGRAM, "file": os.path.basename(path), "sigma_jy_beam": sigma, "peak_over_sigma": float(crop.max() / sigma), "crop_px": [x1 - x0, y1 - y0], "info": info})
                log(f"{stem}: peak {crop.max() / sigma:.0f} sigma, crop {x1 - x0}x{y1 - y0} px at {info['pixel_arcsec'] * 1000:.1f} mas/px, {info['frequency_hz'] / 1e9:.1f} GHz (header line {info['header_rest_hz'] / 1e9:.1f} GHz)")
                os.remove(path)
        except Exception as e:  # noqa: BLE001
            log(f"{name} failed: {e}")
    json.dump(recipes, open(listing, "w"), indent=1)
    log(f"done: {len(recipes) - before} pictures")
    if len(recipes) == before:
        sys.exit(1)


PROGRAM = "dsharp"
T0 = time.time()
main()
