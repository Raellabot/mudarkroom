# Writes build/targets/<id>.json, the batch lists and the review list for the New Horizons frames; usage: targets.py FRAMES.json PLAN.json FACTS.json OUTDIR BATCHDIR REVIEW.json
# FRAMES holds what each frame's archive label says, PLAN how the frame is turned and cropped, FACTS the sentences with their checked sources. Frame numbers are rows of catalog/new-horizons-ids.csv, from 0.
import json, math, os, sys
from datetime import datetime

CHECKED = "2027-01-01"
LIVE = 112   # pluto-new-horizons
OUT = {84: "an out-of-focus ring of light inside the camera sits on the picture", 231: "the thin ring is overexposed to solid white", 232: "the thin ring is overexposed to solid white and cut by the frame's edge", 233: "the thin ring is overexposed to solid white",
       237: "only 79 coarse pixels across, so the ring comes out jagged", 239: "only 66 coarse pixels across, so the ring comes out jagged"}
WEAK = {23: "grainy", 27: "grainy", 70: "grainy, with stray light arcs", 71: "grainy, with stray light arcs", 72: "grainy, with stray light arcs", 218: "grainy and dim", 219: "grainy and dim"}
GROUPS = {5: [0, 2], 10: [8], 30: [29], 36: [35], 38: [37], 44: [43], 47: [46], 51: [49, 50], 54: [55], 58: [57], 62: [61], 63: [64], 71: [70], 75: [74, 76, 77, 78], 81: [80, 82], 86: [85, 87], 89: [88, 256], 91: [257], 93: [92],
          96: [95], 100: [99], 105: [103, 104], 107: [106], 109: [108], 112: [111], 129: [113, 117, 125], 130: [114, 118, 126], 131: [115, 119, 127], 132: [116, 120, 128], 224: [223, 226], 227: [229],
          234: [235, 236, 238, 240, 241, 242, 243, 308, 309, 310, 311] + list(range(244, 256)), 259: [258], 261: [260], 265: [264], 267: [266], 278: [273], 296: [295], 298: [297], 299: [300], 305: [303, 304, 306, 307]}
REPEAT = {i: lead for lead, l in GROUPS.items() for i in l}
COLOR = {312: [313, 312, 314, 315], 316: [317, 316, 318, 319], 322: [323, 322, 324, 325]}   # blue, red, near infrared, methane of one scan
SKIP = {i for v in COLOR.values() for i in v} - set(COLOR)
MOONS = {3: "Ganymede is the small disk above Jupiter", 4: "Ganymede is at upper right and brighter Io at left", 9: "Europa is the bright dot just below and right of Jupiter", 11: "Europa is the bright dot at far left", 12: "Europa is the bright dot at far right, and a small round shadow sits near Jupiter's edge",
         14: "Callisto is the dim dot at lower left", 15: "Callisto is the dim dot in the lower left corner", 16: "Io is the bright dot at far right with Ganymede cut by the edge above it, and a moon's round shadow sits on Jupiter's clouds", 28: "Io is the bright dot beside Jupiter, Ganymede the larger one at upper right, and a moon's small round shadow sits on Jupiter's clouds"}
SPOT = {0, 2, 4, 5, 6, 11, 13}   # the Great Red Spot is in view
# What the close-ups show: title, and the facts that go with it
VIEW = {}
def put(ids, title, *facts):
    for i in ids:
        VIEW[i] = (title, facts)
put(range(17, 21), "A Quarter of Jupiter", "jupiter-day")
put([21, 22], "Jupiter's Little Red Spot", "little-red-spot")
put(range(23, 28), "Jupiter's Clouds", "jupiter-size")
put([133, 134, 135], "Pluto's Northern Edge", "pluto-size")
put([142], "Sputnik Planitia on Pluto", "sputnik")
put([136, 146, 147], "The Eastern Shore of Sputnik Planitia, Pluto", "sputnik")
put([137], "The North Shore of Sputnik Planitia, Pluto", "sputnik")
put([148], "Ice Flowing into Sputnik Planitia, Pluto", "flow")
put([138], "Burney Crater and Voyager Terra, Pluto", "burney")
put([139, 157, 158], "Djanggawul Fossae, Pluto", "djanggawul")
put([140], "Burney Crater and Djanggawul Fossae, Pluto", "burney")
put([141], "Al-Idrisi Montes and Elliot Crater, Pluto", "idrisi", "elliot")
put([144], "Virgil Fossae, Pluto", "virgil")
put([143, 145], "Pluto's Dark Western Edge", "belton")
put([149], "Voyager Terra, Pluto", "voyager-terra")
put([150, 178, 179, 196, 197], "Al-Idrisi Montes, Pluto", "idrisi")
put([180, 198], "Al-Idrisi Montes at the Shore of Sputnik Planitia, Pluto", "idrisi")
put([151, 181, 182, 183, 199, 200, 201, 202, 203, 204], "Ice Cells in Sputnik Planitia, Pluto", "cells")
put([184, 185, 186, 187, 205, 206, 207, 208, 209, 210, 211], "Pits in Sputnik Planitia, Pluto", "pits")
put([152, 188, 189, 190, 212, 213, 214, 215, 216, 217], "The Southeast Shore of Sputnik Planitia, Pluto", "sputnik-young")
put([153, 167], "Tenzing Montes, Pluto", "tenzing")
put([154, 166], "Hillary Montes, Pluto", "hillary")
put([155, 163, 164, 165], "The Western Shore of Sputnik Planitia, Pluto", "belton-east")
put([156, 161, 162, 159, 160], "Pluto's Cratered Uplands", "uplands")
put([168], "Sunset on Pluto", "pluto-day")
put([169, 170, 171], "Pluto's Northern Lands", "pluto-far")
put([172], "Near Burney Crater, Pluto", "burney")
put([173, 174, 175, 192, 193, 194], "Inside and Around Burney Crater, Pluto", "burney")
put([191], "Pluto's Horizon", "pluto-far")
put([176, 177, 195], "Between Burney Crater and al-Idrisi Montes, Pluto", "uplands")
put([218, 219], "Low Sun on Pluto", "pluto-day")
put([273, 278, 282, 279], "Charon's North", "charon-cap")
put([274], "Charon's Dark Polar Cap", "charon-cap")
put([275, 281], "Vulcan Planitia and Kubrick Mons, Charon", "kubrick")
put([276], "Charon's Southern Plain", "vulcan")
put([277], "Mandjet Chasma, Charon", "chasms")
put([280, 284], "Charon's Great Chasms", "chasms")
put([283, 287, 288, 289], "Charon's Northern Highlands", "charon-size")
put([290], "Charon's Chasms up Close", "chasms")
put([285, 292, 293], "Clarke Montes and Vulcan Planitia, Charon", "vulcan")
put([286, 294], "Nightfall on Charon", "charon-size")
put([291], "Vulcan Planitia, Charon", "vulcan")
NAMES = {"Jupiter Rings": "Jupiter's Rings"}
TYPES = {"Pluto": "Dwarf planets", "Jupiter": "Planets", "Jupiter Rings": "Planets", "Arrokoth": "Kuiper belt objects"}
ALIAS = {"Pluto": ["Pluto", "dwarf planet", "Kuiper belt"], "Charon": ["Charon", "Pluto's moon", "moon"], "Nix": ["Nix", "Pluto's moon", "moon"], "Hydra": ["Hydra", "Pluto's moon", "moon"], "Arrokoth": ["Arrokoth", "Ultima Thule", "2014 MU69", "Kuiper belt"],
         "Jupiter": ["Jupiter", "gas giant"], "Jupiter Rings": ["Jupiter", "rings"], "Io": ["Io", "Jupiter's moon", "moon", "volcanoes"], "Europa": ["Europa", "Jupiter's moon", "moon", "ice"], "Ganymede": ["Ganymede", "Jupiter's moon", "moon", "largest moon"], "Callisto": ["Callisto", "Jupiter's moon", "moon", "craters"]}
NEAR = {"Jupiter": ("2007-02-28T05:43:40", "Jupiter", "February 28, 2007"), "Pluto": ("2015-07-14T11:49:57", "Pluto", "July 14, 2015"), "Arrokoth": ("2019-01-01T05:33:00", "Arrokoth", "January 1, 2019")}
TIMELINE = "https://en.wikipedia.org/wiki/Timeline_of_New_Horizons"
CREDIT = "Data: NASA/Johns Hopkins University Applied Physics Laboratory/Southwest Research Institute (New Horizons). Developed by RRR + Claude. Not made or endorsed by NASA, APL or SwRI."
ARCHIVE = {"LORRI": "New Horizons LORRI images, PDS Ring-Moon Systems Node (SETI Institute)", "MVIC": "New Horizons MVIC images, PDS Ring-Moon Systems Node (SETI Institute)"}
LORRI_FACT = {"text": "LORRI: panchromatic, about 350 to 850 nm, pivot wavelength 607.6 nm", "source": "https://www.arxiv.org/pdf/0709.4278"}
MVIC_FACT = {"text": "MVIC pivot wavelengths: blue 492, red 624, near infrared 861, methane 883, panchromatic 692 nm", "source": "https://arxiv.org/pdf/1603.08940"}


def km(d):
    if d >= 1e6:
        v = d / 1e6
        return (f"{v:.0f}" if v >= 10 else f"{v:.1f}".rstrip("0").rstrip(".")) + " million"
    p = 10 ** (int(math.log10(d)) - 1)
    return f"{round(d / p) * p:,.0f}"


def when(system, t):
    iso, name, day = NEAR[system]
    s = (t - datetime.fromisoformat(iso)).total_seconds()
    side, a = ("before" if s < 0 else "after"), abs(s)
    n, unit = (round(a / 86400), "day") if a >= 172800 else (round(a / 3600), "hour") if a >= 5400 else (max(1, round(a / 60)), "minute")
    return f"{n} {unit}{'s' if n != 1 else ''} {side} New Horizons came closest to {name} on {day}"


def light(ph):
    return "" if ph is None else " in full sunlight" if ph < 20 else " mostly in sunlight" if ph < 60 else " half in night" if ph < 100 else " as a crescent" if ph < 150 else " lit from behind"


def describe(i, r, kind, src, facts):
    body, t = r["shows"], datetime.fromisoformat(r["time"][:19])
    system = "Jupiter" if body in ("Jupiter", "Jupiter Rings", "Io", "Europa", "Ganymede", "Callisto") else "Arrokoth" if body == "Arrokoth" else "Pluto"
    d = r["dist"] or float(r["jd"])
    about = body if r["dist"] else "Jupiter"
    title, keys = VIEW.get(i, (NAMES.get(body, body), None))
    pair = i in (88, 89, 90, 91, 92, 93, 94, 256, 257, 312)
    if pair:
        title, keys = "Pluto and Charon", ("pair",)
    if i in (316, 322):
        title, keys = f"{body} in Color", ("pluto-heart",) if body == "Pluto" else ("charon-cap",)
    if 220 <= i <= 255 or 308 <= i <= 311 or i == 321:
        title, keys = "Pluto's Backlit Haze", ("haze",) if i % 2 else ("haze-layers",)
    if 43 <= i <= 55:
        title, keys = ("Io and a Volcanic Plume", ("plume",))
    if i == 28:
        title, keys = "Jupiter, Io and Ganymede", ("jupiter-day",)
    if i in (61, 62):
        title = "Europa Beside Jupiter"
    if i in (320, 326):
        title, keys = f"{body} at High Resolution", ("pluto-size",) if body == "Pluto" else ("chasms",)
    if keys is None:
        keys = {"Jupiter": ("red-spot",) if i in SPOT else ("jupiter-day",), "Jupiter Rings": ("rings",) if i % 2 else ("rings-dust",), "Io": ("io",), "Europa": ("europa",), "Ganymede": ("ganymede",), "Callisto": ("callisto",), "Nix": ("nix",), "Hydra": ("hydra",),
                "Arrokoth": ("arrokoth",) if i % 2 else ("arrokoth-join",), "Pluto": ("pluto-heart",) if 99 <= i <= 132 else ("pluto-day",), "Charon": ("charon-cap",) if i % 2 else ("charon-size",)}[body]
    width = d * r["ifov"]
    scale = f"{width:,.0f} kilometers" if width >= 10 else f"{width:.1f} kilometers" if width >= 1 else f"{round(width * 1000, -1):,.0f} meters"
    dist = f"about {km(d)} kilometers from {about}"
    whole = kind in ("disc", "rock", "mvic") and i not in (303, 307) and body != "Jupiter Rings"
    what = {"Jupiter Rings": "Jupiter's rings"}.get(body, body)
    if pair:
        lead = f"Pluto and its largest moon, Charon, in one frame, taken {dist}, {when(system, t)}." + (" North is to the left." if i == 312 else "")
    elif "Backlit" in title:
        lead = f"The Sun is behind Pluto, and the haze in its thin air glows as a ring. The camera was looking back from {dist}, {when(system, t)}."
    elif 43 <= i <= 55:
        lead = f"Io{light(r['phase'])}, seen from {dist.replace(' from Io', ' away')}, {when(system, t)}. A volcano's plume rises over the edge at the top."
    elif i == 28:
        lead = f"Jupiter and two of its moons, taken {dist}, {when(system, t)}."
    elif body == "Jupiter Rings":
        lead = f"Jupiter's rings, seen from {dist.replace(' from Jupiter', ' away')}, {when(system, t)}."
    elif i in VIEW:
        lead = f"Taken {dist}{chr(39)}s center, {when(system, t)}."
        lead = lead.replace(f"from {about}'s center's center", f"from {about}'s center")
    elif kind == "part" and body in ("Pluto", "Charon"):
        lead = f"{body}{light(r['phase'])}, too large for one frame by now, seen from {dist.replace(f' from {body}', ' away')}, {when(system, t)}."
    else:
        beside = "Europa is coming out from behind Jupiter, whose edge fills the corner of the frame. " if i in (61, 62) else ""
        lead = beside + f"{what}{light(r['phase']) if body not in ('Nix', 'Hydra', 'Arrokoth') else ''}, seen from {dist.replace(f' from {about}', ' away')}, {when(system, t)}."
    claims = [{"text": f"{dist}, {t:%B} {t.day}, {t.year}, {t:%H:%M:%S} UTC (archive label: {d:,.0f} km to the center)", "source": r["url"][:-4] + ".lbl"},
              {"text": f"closest to {NEAR[system][1]} on {NEAR[system][2]} ({NEAR[system][0][11:16]} UTC)", "source": TIMELINE}]
    story = [lead]
    if i in MOONS:
        story.append(MOONS[i] + ".")
        claims.append({"text": "moons in the field of view: " + ", ".join(m for m in r["surf"] if m in ("Io", "Europa", "Ganymede", "Callisto")) + " (archive geometry; told apart by size and brightness)", "source": f"https://opus.pds-rings.seti.org/opus/api/metadata/{r['opusid']}.json"})
    for k in keys:
        story.append(facts[k]["story"])
        claims += facts[k]["claims"]
    ground = i in VIEW and system == "Pluto" and width < 3
    if ground:
        story.insert(1, f"Each pixel covers about {scale}.")
        claims.append({"text": f"each pixel covers about {scale} (distance times the camera's pixel angle)", "source": r["url"][:-4] + ".lbl"})
    instrument = src["instrument"]
    camera = "long-range camera, LORRI" if instrument == "LORRI" else "wide scanning camera, MVIC"
    subject = {"Pluto and Charon": "Pluto and Charon", "Jupiter, Io and Ganymede": "Jupiter with Io and Ganymede", "Pluto's Backlit Haze": "Pluto from its night side"}.get(title, what)
    if len(src["frames"]) == 4:
        blurb = f"{subject}, seen by New Horizons' {camera}, in one scan through four filters: blue, red, near infrared and a narrow methane band, centered from 0.49 to 0.88 µm. In the first look the near infrared is shown as red, red as green and blue as blue, so the colors are real differences, stronger than the eye would see."
        claims.append(MVIC_FACT)
    else:
        um = src["frames"][0]["center_nm"] / 1000
        blurb = f"{subject}, seen by New Horizons' {camera}. One picture with no color filter, so it is black and white: visible light and a little beyond, centered at {um:.2f} µm."
        claims.append(LORRI_FACT if instrument == "LORRI" else MVIC_FACT)
    k = int(src.get("upscale", 1))
    if k > 1 and not pair and body != "Jupiter Rings":
        px = {"Nix": 148, "Hydra": 48}.get(body) or (r["px"] and round(r["px"]))
        if i == 295:
            px = 58
        if body == "Arrokoth":
            px = round(r["px"])
        blurb += f" In the original frame {body} is only about {px} pixels {'long' if body in ('Nix', 'Hydra', 'Arrokoth') else 'wide'}, so it is shown {k} times larger here and looks soft."
    elif pair and k > 1:
        blurb += f" The frame is shown {k} times larger here, so both look soft."
    if body == "Jupiter Rings":
        blurb += " Light scattered inside the camera has been dimmed, and some faint arcs of it remain."
    if i in (35, 43, 44, 51, 52, 59, 63, 64):
        blurb += " The brightest parts are overexposed in the original."
    if i in (316, 320, 326):
        blurb += " The camera built it up line by line as it swept across, so the disk is a little out of round."
    if i in (220,):
        blurb += " The faint curved marks at left are light scattered inside the camera."
    return title, blurb, " ".join(story), claims, t


def source_of(i, r, p):
    k, s = p["kind"], None
    white = lambda st: max(10, round(100 * math.asinh(8 / st) * 0.1 / math.asinh(0.8)))
    s = {"kind": "frames", "mission": "New Horizons", "instrument": "LORRI", "view": "scene", "arcsec_per_pixel": round(r["ifov"] * 206264.806, 3), "spike": 8,
         "frames": [{"name": "Panchromatic", "format": "fits", "flip": True, "cache": r["frame"], "center_nm": 607.6, "obs_id": r["url"].split("/")[-1][:-4], "url": r["url"]}]}
    fin = {"stretch": 8 if r["shows"] in ("Pluto", "Arrokoth", "Nix", "Hydra") else 4, "black": 1, "top_percentile": 99.9 if r["shows"] == "Pluto" else 99.7}
    if i in MOONS:
        s.update(turn=90 * (round(float(r["naz"]) / 90) % 4), sky="body", stripes=True, reach=25)
    elif k == "disc":
        s.update(turn=p["turn"], crop=p["crop"], upscale=p["upscale"], sky="body", stripes=True, reach=70 if r["shows"] == "Io" else 25)
        if r["phase"] and r["phase"] > 40:
            s.update(disc=p["center"] + [p["R"]], disc_reach=1.35 if r["shows"] == "Io" else 1.1)
        if r["shows"] in ("Io", "Europa") and r["phase"] > 80:
            s["lit"], fin["stretch"] = 0.004, 1 if r["shows"] == "Io" else 1.5
    elif k == "rock":
        s.update(turn=0, sky="body", stripes=True, reach=12, mask=0.3, lit=0.15)
    elif k == "pair":
        s.update(turn=p["turn"], crop=p["crop"], upscale=p["upscale"], sky="body", stripes=True, reach=25, lit=0.02)
    elif k == "part":
        s.update(turn=p["turn"], sky="body", reach=40)
    elif k == "shadow":
        s.update(turn=p["turn"], sky="low", sky_percentile=5)
        fin = {"stretch": 3, "black": 1}
    elif k == "dim":
        s.update(turn=p["turn"], sky="low", sky_percentile=3)
        fin = {"stretch": 2, "black": 10}
    elif k == "ground":
        s.update(turn=p["turn"])
        fin = {"stretch": 8, "black": 1}
    elif k == "arc":
        s.update(turn=p["turn"], sky="low", sky_percentile=5)
        fin = {"stretch": 1, "black": 1}
    elif k == "crescent":
        s.update(turn=p["turn"], crop=p["crop"], upscale=p["upscale"], sky="body", stripes=False, reach=30, mask=0.1, lit=0.05)
        fin = {"stretch": 1.5, "black": 1}
    elif k == "ring":
        s.update(turn=p["turn"], window=[130, 0, 1024, 1016], glow=96, spike=12, sky="low", sky_percentile=40 if i <= 72 else 92)
        fin = {"stretch": 1.5 if i <= 72 else 4, "black": 1}
    fin["white"] = white(fin["stretch"])
    return s, fin


def scan_of(i, T):
    NM = {"BLUE": ("Blue", 492.0), "RED": ("Red", 624.0), "NIR": ("Near infrared", 861.0), "CH4": ("Methane band", 883.0), "CLEAR": ("Panchromatic", 692.0)}
    SUN = {"BLUE": 1.93, "RED": 1.66, "NIR": 0.99, "CH4": 0.95}   # sunlight at each filter's pivot, W/m2/nm at 1 au
    PER = {"BLUE": 8049.78, "RED": 30908.678, "NIR": 43662.031, "CH4": 10676.776}   # RPLUTO in the frame headers: counts per second per unit of light
    ROW = {"BLUE": 0, "RED": 104, "CH4": 208, "NIR": 304}   # rows between the filters on the detector

    def frame(j, win):
        r = T[j]
        n, nm = NM[r["filter"]]
        o = ROW.get(r["filter"], 0)
        f = {"name": n, "format": "fits", "flip": True, "cache": r["frame"], "center_nm": nm, "obs_id": r["url"].split("/")[-1][:-4], "url": r["url"], "window": [win[0], win[1] + o, win[2], win[3] + o]}
        if r["filter"] in SUN:
            f["scale"] = round(PER["RED"] * SUN["RED"] / PER[r["filter"]] / SUN[r["filter"]], 5)   # brightness relative to sunlight, so a gray surface comes out gray
        return f
    opt = {312: ([400, 30, 3760, 830], dict(turn=0, upscale=1, warp=64, reach=30, crop=[0, 0, 3360, 800]), {"stretch": 8, "top_percentile": 99.9}),
           316: ([680, 1650, 4480, 5450], dict(turn=38.2, warp=96, warp_reach=12, reach=60, crop=[-1960, -1960, 2040, 2040]), {"stretch": 8, "top_percentile": 99.9}),
           322: ([2070, 620, 3130, 1680], dict(turn=37.42, upscale=2, warp=64, warp_reach=6, reach=30, crop=[-480, -480, 480, 480]), {"stretch": 8, "top_percentile": 99.8}),
           320: ([16, 4160, 5008, 9560], dict(turn=216.12, reach=60, crop=[-2700, -2850, 2700, 2550]), {"stretch": 8, "top_percentile": 99.9}),
           321: ([16, 5800, 5008, 12100], dict(turn=270, reach=100, mask=0.1, lit=0.05), {"stretch": 1.5}),
           326: ([1400, 6300, 3760, 8200], dict(turn=213.98, reach=60, crop=[-1050, -750, 1250, 1150]), {"stretch": 4})}[i]
    s = {"kind": "frames", "mission": "New Horizons", "instrument": "MVIC", "view": "scene", "arcsec_per_pixel": 4.085, "spike": 8, "frames": [frame(j, opt[0]) for j in COLOR.get(i, [i])], "sky": "body", **opt[1]}
    if i in COLOR:
        s.update(stripes=True, reference=1, search=60, first_look={"id": "enhanced-color", "name": "Enhanced color", "colors": {"Blue": "#0000ff", "Red": "#00ff00", "Near infrared": "#ff0000", "Methane band": "#ff0000"}, "weights": {"Near infrared": 0.5, "Methane band": 0.5}})
    fin = {"black": 1, **opt[2]}
    fin["white"] = max(10, round(100 * math.asinh(8 / fin["stretch"]) * 0.1 / math.asinh(0.8)))
    return s, fin


def main(frames, plan, facts, outdir, batchdir, review):
    T, P, F = json.load(open(frames)), {int(k): v for k, v in json.load(open(plan)).items()}, json.load(open(facts))
    rows, names, made, minute = [], set(), {}, {}
    for i, r in enumerate(T):
        if i not in SKIP:
            src, fin = scan_of(i, T) if i >= 312 else source_of(i, r, P[i])
            made[i] = src, fin, describe(i, r, P[i]["kind"], src, F)
            key = made[i][2][0], r["time"][:16]
            minute[key] = minute.get(key, 0) + 1
    for i, r in enumerate(T):
        if i in SKIP:
            continue
        src, fin, (title, blurb, story, claims, t) = made[i]
        slug = {"Pluto and Charon": "pluto-charon"}.get(title, r["shows"].lower().replace(" ", "-"))
        slug += "-color" if i in COLOR else ""
        tid = "pluto-new-horizons" if i == LIVE else f"{slug}-new-horizons-{int(r['frame'].split('_')[1])}"
        name = f"{title} from New Horizons, {t:%B} {t.day}, {t.year}, {t:%H:%M} UTC"
        if minute[title, r["time"][:16]] > 1:   # several in one minute: all of them get the seconds
            name = name.replace(f"{t:%H:%M} UTC", f"{t:%H:%M:%S} UTC")
        assert name not in names, name
        names.add(name)
        src.update(credit=CREDIT, sources=[{"name": ARCHIVE[src["instrument"]], "url": "https://opus.pds-rings.seti.org/opus/"}])
        words = [w for w in title.replace(",", "").split(" from ")[0:1]]
        cfg = {"id": tid, "name": name, "blurb": blurb, "type": "Planets" if i == 28 else TYPES.get(r["shows"], "Moons"), "aliases": list(dict.fromkeys(ALIAS[r["shows"]] + (["Jupiter", "Ganymede"] if i == 28 else []) + (["Charon"] if "Charon" in title else []) + words + ["New Horizons", src["instrument"]])),
               "missions": ["New Horizons"], "story": story, "source": src, "finish": fin, "facts": {"checked": CHECKED, "claims": claims}}
        status = "live" if i == LIVE else "out" if i in OUT else "repeat" if i in REPEAT else "new"
        rows.append({"n": i, "id": tid, "name": name, "status": status, "lead": REPEAT.get(i), "note": OUT.get(i) or WEAK.get(i, ""), "body": r["shows"], "frames": [T[j]["frame"] for j in COLOR.get(i, [i])]})
        if status in ("new", "repeat"):
            with open(os.path.join(outdir, tid + ".json"), "w") as f:
                json.dump(cfg, f, indent=2, ensure_ascii=False)
                f.write("\n")
    ids = [x["id"] for x in rows]
    assert len(ids) == len(set(ids))
    for name, pick in (("new-horizons-1", lambda x: x["status"] == "new" and x["n"] < 312), ("new-horizons-repeats", lambda x: x["status"] == "repeat"), ("new-horizons-scans", lambda x: x["status"] == "new" and x["n"] >= 312)):
        open(os.path.join(batchdir, name + ".txt"), "w").write("\n".join(x["id"] for x in rows if pick(x)) + "\n")
    json.dump(rows, open(review, "w"), indent=0)
    print({s: sum(x["status"] == s for x in rows) for s in ("new", "repeat", "out", "live")})


if __name__ == "__main__":
    main(*sys.argv[1:])
