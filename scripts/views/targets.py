# Writes build/targets/<id>.json and the batch list for the picked Voyager, Rosetta and Mars Express frames; usage: targets.py OUTDIR BATCHFILE REVIEW.json
# scripts/views/plan.json says how each picture is trimmed and developed, frames.json what its archive label says, facts.json the sentences with the page each was checked on.
import csv, importlib.util, json, math, os, sys
from datetime import datetime, timedelta

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("voyager_targets", os.path.join(HERE, "..", "voyager", "targets.py"))
vg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(vg)

CHECKED = "2027-01-01"
Q = 206264.806
SHOWN = {"Saturn Rings": "Saturn's Rings", "Uranus Rings": "Uranus's Rings", "Neptune Rings": "Neptune's Rings"}
SYSTEM = {**vg.SYSTEM, "Mimas": "Saturn", "Miranda": "Uranus", "Ariel": "Uranus", "Titania": "Uranus", "Oberon": "Uranus", "Uranus Rings": "Uranus", "Neptune Rings": "Neptune"}
PAGES = "https://pds-rings.seti.org/voyager/iss/inst_cal/"
# Voyager filters: how the blurb names them, center in nm, kind of light, the page the center was read on
VFILTER = {"Clear": ("through the clear filter", 460.0, "visible and some ultraviolet light", "vg1_na_clear.html"), "UV": ("through the ultraviolet filter", 325.0, "ultraviolet light", "vg1_na_uv.html"), "Violet": ("through the violet filter", 400.0, "visible light", "vg1_na_violet.html"),
           "Blue": ("through the blue filter", 480.0, "visible light", "vg1_na_blue.html"), "Green": ("through the green filter", 585.0, "visible light", "vg1_na_green.html"), "Orange": ("through the orange filter", 615.0, "visible light", "vg1_na_orange.html"),
           "Methane-JST": ("through a narrow filter made to pick out methane gas", 619.0, "visible light", "vg2_wa_ch4js.html")}
NAC_PAGE, WAC_PAGE = "https://arxiv.org/pdf/1812.09415", "https://archives.esac.esa.int/psa/ftp/INTERNATIONAL-ROSETTA-MISSION/OSIWAC/RO-C-OSIWAC-3-PRL-67PCHURYUMOV-M07B-V1.0/DOCUMENT/OSIRIS_SSR/TABLES/TABLE06.ASC"
# Rosetta OSIRIS filters by the number in the file name
OFILTER = {"N22": ("Orange", 649.2, "orange"), "N82": ("Orange", 649.2, "orange"), "N24": ("Blue", 480.7, "blue"), "N23": ("Green", 535.7, "green"), "N41": ("Near infrared", 882.1, "near-infrared"), "N15": ("Ultraviolet", 269.3, "far-ultraviolet"), "N88": ("Red", 743.7, "deep red"),
           "W12": ("Red", 629.8, "red"), "W13": ("Ultraviolet", 375.6, "ultraviolet"), "W15": ("Gas band", 572.1, ""), "W17": ("Gas band", 631.6, ""), "W18": ("Orange", 612.6, "orange"), "W21": ("Green", 537.2, "green")}
CREDIT = {"voyager": "Data: NASA/JPL-Caltech (Voyager). Developed by RRR + Claude. Not made or endorsed by NASA or JPL.",
          "osiris": "Data: ESA/Rosetta/MPS for OSIRIS Team MPS/UPD/LAM/IAA/SSO/INTA/UPM/DASP/IDA, CC BY-SA 4.0 (creativecommons.org/licenses/by-sa/4.0). Cropped and developed by RRR + Claude; this version is shared under the same license. Not made or endorsed by ESA or the OSIRIS team.",
          "navcam": "Data: ESA/Rosetta/NAVCAM, CC BY-SA 3.0 IGO (creativecommons.org/licenses/by-sa/3.0/igo). Cropped and developed by RRR + Claude; this version is shared under the same license. Not made or endorsed by ESA.",
          "vmc": "Data: ESA (Mars Express), CC BY-SA 3.0 IGO (creativecommons.org/licenses/by-sa/3.0/igo). Developed, with stronger colors, by RRR + Claude; this version is shared under the same license. Not made or endorsed by ESA."}
SOURCE = {"voyager": ("Voyager ISS images, PDS Ring-Moon Systems Node (SETI Institute)", "https://opus.pds-rings.seti.org/opus/"), "osiris": ("Rosetta OSIRIS images, ESA Planetary Science Archive (CC BY-SA 4.0)", "https://archives.esac.esa.int/psa/"),
          "navcam": ("Rosetta navigation camera images, ESA Planetary Science Archive (CC BY-SA 3.0 IGO)", "https://archives.esac.esa.int/psa/"), "vmc": ("Mars Express Visual Monitoring Camera images, ESA Planetary Science Archive (CC BY-SA 3.0 IGO)", "https://archives.esac.esa.int/psa/")}
NASA = "https://science.nasa.gov/photojournal/"
# What was seen in the finished pictures: title and a sentence; the third part is a claim with its source when the sentence needs one
SPOT = "jupiter-spot"
SEEN = {1: ("Crescent Jupiter", "Only a thin crescent is in sunlight; the rest is Jupiter's night side."), 2: ("Jupiter's Night Side and Ring", "With the Sun behind the planet, the edge of Jupiter's air glows, and the thin ring shows as two bright lines at the top."),
        3: ("Half-lit Jupiter", "Day turns to night across the cloud bands."), 4: ("Crescent Jupiter", "Day turns to night across the cloud bands."), 5: ("Jupiter", "The two round black spots on the clouds look like the shadows of moons."),
        8: ("Jupiter", "A long dark oval sits among the bands at right."), 9: ("Jupiter and the Great Red Spot", "The Great Red Spot is the large oval at upper left."), 10: ("Jupiter and the Great Red Spot", "The Great Red Spot is the large oval at upper left, with churning clouds beside it."),
        11: ("Jupiter", "The round black spot near the top looks like the shadow of a moon."), 12: ("Jupiter and the Great Red Spot", "The Great Red Spot is the large oval right of center, with a smaller white oval beside it."), 13: ("Jupiter and the Great Red Spot", "The Great Red Spot is the dark oval at lower left, with churning clouds beside it and white ovals above."),
        14: ("Io in Front of Jupiter", "The small disk in front of the clouds is the moon Io."), 18: ("White Ovals on Jupiter", "Bright oval storms drift among the bands."), 19: ("Io in Front of Jupiter", "The small bright disk in front of the clouds is the moon Io."),
        28: ("White Ovals on Jupiter", "A bright oval storm sits at left, with a long ribbon of folded clouds above it."), 30: ("Churning Clouds on Jupiter", "Folded clouds run across the picture, with smoother clouds on either side."), 33: ("The Great Red Spot", "The Great Red Spot fills the right side, with a smaller oval below it."),
        34: ("The Great Red Spot", "The Great Red Spot sits at the center with a white oval below it and churning clouds at upper left."), 35: ("Jupiter's Clouds", "The long, very dark oval lies among the bright bands."), 36: ("Jupiter's Clouds", "A small dark oval lies between the bands."), 43: ("Jupiter's Clouds", "The camera was aimed at Jupiter's small moon Amalthea; a small, round dark spot sits near the right edge."),
        44: ("Crescent Io", "Sunlight catches only the left edge; the rest of the globe still shows, dimly."), 45: ("Crescent Io", "Sunlight catches only the left edge."),
        47: ("Io and the Volcano Pele", "The large heart-shaped ring is where the plume of the volcano Pele falls back to the ground."), 49: ("Io and the Volcano Pele", "The large ring at the bottom is where the plume of the volcano Pele falls back to the ground."), 50: ("Io and the Volcano Pele", "The large ring at lower left is where the plume of the volcano Pele falls back to the ground."),
        54: ("Io and Loki Patera", "The dark ring at right is Loki Patera, a lava lake about 200 kilometers across."), 62: ("Loki Patera on Io", "The dark ring at center is Loki Patera, a lava lake about 200 kilometers across."), 56: ("A Volcano on Io", "Dark lava flows spread out in all directions from a crater at their center."), 57: ("A Volcano on Io", "Dark lava flows spread out from a crater at the left."),
        80: ("Haemus Mons on Io", "The mountain in the last light before the night side is Haemus Mons, about 10 kilometers high."), 89: ("Europa and Jupiter", "Europa is the small disk, above the edge of Jupiter."),
        120: ("Saturn and Rhea", "The small dot at upper right is the moon Rhea."), 123: ("Saturn and Tethys", "The small dot above the planet is the moon Tethys."), 193: ("Saturn and Rhea", "The small dot at right is the moon Rhea."), 205: ("Saturn and Enceladus", "The small dot at left is the moon Enceladus."),
        132: ("Saturn's F Ring", "The narrow F ring bends around, with two small moons beside it."), 133: ("Saturn's F Ring", "The narrow F ring crosses the whole picture."), 134: ("Saturn's F Ring", "The narrow F ring is seen almost edge on, where it turns back."), 131: ("Saturn's Clouds", "Swirls and small storms show between the cloud bands."),
        186: ("Saturn Through Its Rings", "The bright edge of Saturn shines through the rings."), 187: ("Saturn Through Its Rings", "Saturn shines through the rings at right."), 190: ("Half-lit Titan", ""), 188: ("Crescent Titan", ""), 191: ("Crescent Titan", ""), 192: ("Crescent Titan", "The light reaches nearly all the way around, through Titan's thick haze."),
        208: ("Uranus's Rings", "With the Sun almost behind them, the rings show wide belts of fine dust. The short bright streaks are stars."), 213: ("Crescent Uranus", ""), 226: ("Crescent Neptune", ""), 227: ("Neptune and Triton", "The tiny second crescent at the bottom is the moon Triton."), 225: ("Neptune's Clouds", "Thin streaks of high cloud run down the planet."),
        228: ("Neptune", "The dark oval at the center is the Great Dark Spot."), 229: ("Neptune", "The dark oval at the center is the Great Dark Spot, with bright cloud along its edge."), 230: ("Neptune", "The dark oval at left is the Great Dark Spot, and a smaller dark spot with a bright center sits near the bottom."), 231: ("Neptune's Rings", "One thin ring crosses a grainy, long exposure of dark sky."), 232: ("Crescent Triton", ""),
        574: ("Crescent Mars", "The blue disk and the glow look like sunlight scattered inside the camera."), 575: ("Crescent Mars", "The blue disk and the glow look like sunlight scattered inside the camera."), 582: ("Crescent Mars", "The blue disk and the glow look like sunlight scattered inside the camera."),
        576: ("Crescent Mars", ""), 580: ("Crescent Mars", ""), 581: ("Crescent Mars", ""), 648: ("Crescent Mars", ""), 649: ("Crescent Mars", ""), 667: ("Crescent Mars", ""),
        583: ("The Long Cloud of Arsia Mons, Mars", "The white streak is the cloud that forms at the volcano Arsia Mons and trails away to the west. At its largest it is about 1,800 kilometers long.")}
JETS = "Jets of gas and dust stream off the comet into the sunlight. The comet itself is overexposed so that they show."
SEEN.update({n: ("Comet 67P and Its Jets", JETS) for n in (557, 558, 559, 560, 561, 562, 563, 564)})
SEEN.update({n: ("Comet 67P and Its Jets", JETS) for n in (245, 247, 250, 252, 253, 255)})
SEEN.update({n: ("Comet 67P and Its Jets", "Jets of gas and dust stream off the comet into the sunlight.") for n in (246, 248, 249, 251, 254)})
SEEN.update({n: ("Comet 67P and Its Jets", "Faint jets of gas and dust rise from the sunlit side.") for n in (354, 380, 383, 384, 386)})
SEEN[244] = ("Comet 67P Among the Stars", "The comet is the overexposed glow near the center, in front of a field of stars, as Rosetta closed in on it.")
SEEN[565] = ("Comet 67P Among the Stars", "The comet is the overexposed spot near the center, in front of a crowd of stars, as Rosetta closed in on it.")
EXTRA = {47: "pele", 49: "pele", 50: "pele", 54: "loki", 62: "loki", 80: "haemus", 228: "dark", 229: "dark", 230: "dark", 583: "arsia"}
EXTRAS = {"pele": {"text": "the large heart-shaped feature is the region where Pele's plume falls to the surface", "source": NASA + "io-pele-plume/"}, "loki": {"text": "Loki Patera, a U-shaped dark lava lake about 200 kilometers across", "source": NASA + "io-volcano-loki-and-loki-patera/"},
          "haemus": {"text": "Haemus Mons, a mountain about 10 kilometers high near Io's south pole", "source": NASA + "io-the-south-polar-region/"}, "dark": {"text": "a huge storm called the Great Dark Spot swirled in Neptune's southern hemisphere in 1989", "source": "https://science.nasa.gov/neptune/facts/"},
          "arsia": {"text": "the cloud at Arsia Mons is about 1,800 kilometers long at its largest and appears from the start of southern spring", "source": "https://www.esa.int/Science_Exploration/Space_Science/Mars_Express/Mars_Express_unlocks_the_secrets_of_curious_cloud"}}
# Mars pictures that show the white ice at a pole, by eye
ICE = {587, 592, 598, 599, 600, 601, 602, 603, 609, 618, 619, 625, 652, 657, 658, 665, 668, 669, 670, 671, 672, 673, 674, 678, 682, 698, 699, 700, 701, *range(705, 725), 726, 727}
BIG = ("Io", "Europa", "Ganymede", "Callisto", "Mimas", "Enceladus", "Tethys", "Dione", "Rhea", "Titan", "Triton")


def day(t):
    return f"{t:%B} {t.day}, {t.year}"


def near(v):
    return f"{v:,.0f}" if v >= 100 else f"{v:.0f}" if v >= 10 else f"{v:.1f}".rstrip("0").rstrip(".")


# A length in the unit people would use for it
def length(km):
    if km >= 1:
        p = 10 ** max(0, int(math.log10(km)) - 1)
        v = round(km / p) * p
        return f"{near(km) if km < 10 else f'{v:,.0f}'} kilometer{'s' if near(km) != '1' else ''}"
    m = km * 1000
    return f"{round(m, -1) if m >= 100 else round(m) if m >= 10 else round(m, 1):g} meters" if m >= 1 else f"{round(m * 100):g} centimeters"


def voyager(n, r, L, F, turn):
    body, system = r["body"], SYSTEM.get(r["body"], r["body"])
    t, sc, cam = datetime.fromisoformat(L["time"][:19]), L["sc"], L["cam"]
    fx = F["bodies"].get(body) or F["voyager"].get(body) or {"Uranus Rings": {"lead": "The narrow, dark rings of Uranus.", "claims": [{"text": "mostly narrow, dark gray rings", "source": "https://science.nasa.gov/uranus/facts/"}], "type": "Planets", "aliases": ["Uranus", "rings"]},
                                                          "Neptune Rings": {"lead": "One of Neptune's faint rings.", "claims": [{"text": "at least five main rings", "source": "https://science.nasa.gov/neptune/facts/"}], "type": "Planets", "aliases": ["Neptune", "rings"]}}[body]
    title, seen = SEEN.get(n, ({"Jupiter": "Jupiter's Clouds" if L["lit"] > 0.9 else "Jupiter"}.get(body, SHOWN.get(body, body)), ""))
    claims, meta = list(fx["claims"]), f"https://opus.pds-rings.seti.org/opus/api/metadata/{L['opus']}.json"
    lead = vg.view(body, None, cam, L["dist"], L["phase"], fx.get("radius_km", 1), L["lit"]) if body not in SHOWN else {"Saturn Rings": "Saturn's rings", "Uranus Rings": "The rings of Uranus", "Neptune Rings": "A ring of Neptune"}[body]
    lead = lead.replace("The whole of ", "Part of ") if L["cut"] else lead
    when = vg.when_line(sc, system, t)
    claims.append({"text": f"Voyager {sc} closest approach to {system}: {datetime.fromisoformat(vg.PERIAPSE[(sc, system)]).strftime('%B %-d, %Y %H:%M')} UTC", "source": vg.NSSDC})
    far = ""
    if L["dist"] and body not in SHOWN:
        km = vg.round_km(L["dist"])
        far = f", about {km} kilometers {'away' if L['dist'] > 50 * fx['radius_km'] else 'from its center'}"
        claims.append({"text": f"{km} kilometers from {body}'s center (archive geometry: {L['dist']:,.0f} km)", "source": meta})
    story = [f"{lead}{far}, {when}."]
    if seen:
        story.append(seen)
    if n in EXTRA:
        claims.append(EXTRAS[EXTRA[n]])
    if L["res"] and body not in SHOWN and L["res"] > 0:
        story.append(f"Each pixel covers about {length(L['res'])}.")
        claims.append({"text": f"each pixel covers about {length(L['res'])} at the center or nearest point (archive geometry)", "source": meta})
    others = [m for m in L["bodies"] if m in BIG and m != body and m not in " ".join(story)]
    if others:
        names = others[0] if len(others) == 1 else ", ".join(others[:-1]) + " and " + others[-1]
        story.append(f"The moon{'s' if len(others) > 1 else ''} {names} {'are' if len(others) > 1 else 'is'} in the field of view too, as small as a dot.")
        claims.append({"text": f"bodies in the field of view: {', '.join(L['bodies'])}", "source": meta})
    pool = "Spot" if "Great Red Spot" in title else body
    fact = F["facts"][pool][turn(pool) % len(F["facts"][pool])]
    if not (n == 192 and "haze" in fact["text"]):
        story.append(fact["text"])
        claims.append(fact)
    how, nm, light, page = VFILTER[L["filter"]]
    claims.append({"text": f"Voyager's {L['filter']} filter is centered at {nm / 1000:g} micron", "source": PAGES + page})
    blurb = f"{fx['lead']} Seen by Voyager {sc}'s {'narrow-angle' if cam == 'NAC' else 'wide-angle'} camera {how}. One picture, so it is black and white: {light}, centered at {nm / 1000:.2f} µm."
    src = {"kind": "frames", "mission": "Voyager", "instrument": f"ISS {cam}", "view": "scene", "arcsec_per_pixel": 1.9099 if cam == "NAC" else 14.3,
           "frames": [{"name": {"UV": "Ultraviolet", "Methane-JST": "Methane"}.get(L["filter"], L["filter"]), "format": "vicar", "center_nm": nm, "exposure_s": L["exp"]}]}
    al = fx["aliases"] + [body] + [w for w in ("Great Red Spot", "Pele", "Loki Patera", "Haemus Mons", "F ring", "Great Dark Spot") if w in " ".join(story) + title] + ["Voyager", f"Voyager {sc}"]
    tid = f"{body.lower().replace(' ', '-')}-voyager-{sc}-{L['opus'].split('-')[-1]}-{L['filter'].split('-')[0].lower()}"
    return tid, f"{title} from Voyager {sc}", t, blurb, story, claims, src, fx["type"], al, L["opus"], f"https://opus.pds-rings.seti.org/opus/#/opusid={L['opus']}"


# Days before or after the comet came closest to the Sun
def season(t):
    d = round((t - datetime(2015, 8, 13, 2, 3)).total_seconds() / 86400)
    if d == 0:
        return "on the day the comet came closest to the Sun"
    return f"{abs(d)} day{'s' if abs(d) != 1 else ''} {'before' if d < 0 else 'after'} the comet came closest to the Sun"


def comet(n, r, L, F, turn):
    nav, t, claims = r["src"] == "navcam", datetime.fromisoformat(L["time"][:19]), []
    cam = "navigation camera" if nav else "narrow-angle camera" if L["cam"] == "NAC" else "wide-angle camera"
    url = r["url"]
    close = L["alt"] is not None and L["alt"] < 40
    km = L["alt"] if close else L["dist"]
    place = f"{length(km)} {'above its surface' if close else 'away'}"
    claims.append({"text": f"about {length(km)} {'above the surface' if close else 'from the center of the comet'} (this frame's own label: {km:.1f} km)", "source": url})
    title, seen = SEEN.get(n, ("The Surface of Comet 67P" if L["fills"] else "Comet 67P", ""))
    story = [f"Seen from about {place}, {season(t)}."]
    claims.append({"text": "the comet came closest to the Sun on August 13, 2015, at 02:03 GMT", "source": "https://sci.esa.int/web/rosetta/-/56337-rosettas-big-day-in-the-sun"})
    if seen:
        story.append(seen)
    if "Jets" in title:
        claims.append({"text": "a multitude of jets stem from the nucleus; gas streams out into space and drags dust along", "source": "https://sci.esa.int/web/rosetta/-/56337-rosettas-big-day-in-the-sun"})
    if L["res"]:
        story.append(f"Each pixel covers about {length(L['res'])} at the middle of the comet." if not close else f"Each pixel covers about {length(L['res'])} of ground.")
        claims.append({"text": f"each pixel covers about {length(L['res'])} (distance times the camera's pixel angle)", "source": url})
    if L["sun"]:
        s = f"{L['sun'] / 1e6:.0f} million kilometers"
        story.append(f"The comet was {s} from the Sun.")
        claims.append({"text": f"{s} from the Sun (this frame's own label)", "source": url})
    fact = F["facts"]["Comet"][turn("CometNav" if nav else "Comet") % len(F["facts"]["Comet"])]
    story.append(fact["text"])
    claims.append(fact)
    if nav:
        name, nm = "Panchromatic", 635.0
        light = "One picture with no color filter, so it is black and white: visible light and a little near infrared, strongest at about 0.64 µm."
        claims.append({"text": "the navigation camera is most sensitive between 620 and 650 nm, with a half width of about 505 to 865 nm", "source": "https://spiftp.esac.esa.int/temp/ess/NAVCAM_DATA/documents/stx1589.pdf"})
        scale, inst = 17.0, "NAVCAM"
    else:
        name, nm, word = OFILTER[L["filter"]]
        what = f"through the {word} filter" if word else "through a narrow filter for gas in the comet's cloud"
        kind = "ultraviolet light" if nm < 400 else "near-infrared light" if nm > 750 else "visible light"
        light = f"One picture {what}, so it is black and white: {kind}, centered at {nm / 1000:.2f} µm."
        claims.append({"text": f"filter F{L['filter'][1:]}, center {nm} nm", "source": NAC_PAGE if L["cam"] == "NAC" else WAC_PAGE})
        scale, inst = L["ifov"] * Q, "OSIRIS " + L["cam"]
    blurb = f"The {'surface' if L['fills'] and 'Jets' not in title and 'Stars' not in title else 'nucleus'} of comet 67P/Churyumov-Gerasimenko, seen by the Rosetta spacecraft's {cam} from about {place.replace('its surface', 'the surface')}. {light}"
    src = {"kind": "frames", "mission": "Rosetta", "instrument": inst, "view": "scene", "arcsec_per_pixel": round(scale, 3), "frames": [{"name": name, "format": "zip", "center_nm": nm, **({"exposure_s": L["exp"]} if L["exp"] else {})}]}
    al = ["comet", "67P", "Churyumov-Gerasimenko", "Chury", "rubber duck comet", "Rosetta", "NAVCAM" if nav else "OSIRIS", "ESA"]
    return f"comet-67p-rosetta-{'navcam' if nav else L['cam'].lower()}-{t:%Y%m%dt%H%M%S}", f"{title} from Rosetta", t, blurb, story, claims, src, "Comets", al, L["obs"], "https://archives.esac.esa.int/psa/"


def flyby(n, r, L, F, turn):
    t, body, url = datetime.fromisoformat(L["time"][:19]), r["body"], r["url"]
    name, nm, word = OFILTER[L["filter"]]
    km = f"{round(L['dist'], -3):,.0f} kilometers"
    swing = {"Mars": "Rosetta was hours from its flyby of Mars on February 25, 2007, on its long way to comet 67P.", "Moon": "Rosetta was swinging past Earth for the second time, on its long way to comet 67P."}[body]
    who = "Mars" if body == "Mars" else "The Moon"
    fact = F["facts"][body][0]
    claims = [{"text": f"about {km} from the center of {who.replace('The', 'the')} (this frame's own label)", "source": url}, {"text": "Mars gravity assist February 25, 2007; second Earth gravity assist November 13, 2007", "source": "https://www.esa.int/Science_Exploration/Space_Science/Rosetta/Rosetta_factsheet"},
              {"text": f"filter F{L['filter'][1:]}, center {nm} nm", "source": NAC_PAGE}, fact]
    blurb = f"{who}, seen by the Rosetta spacecraft's narrow-angle camera from about {km} away. One picture through the {word} filter, so it is black and white: visible light, centered at {nm / 1000:.2f} µm."
    src = {"kind": "frames", "mission": "Rosetta", "instrument": "OSIRIS NAC", "view": "scene", "arcsec_per_pixel": round(L["ifov"] * Q, 3), "frames": [{"name": name, "format": "zip", "center_nm": nm, **({"exposure_s": L["exp"]} if L["exp"] else {})}]}
    return f"{body.lower()}-rosetta-nac-{t:%Y%m%dt%H%M%S}", f"{who} from Rosetta", t, blurb, [swing, fact["text"]], claims, src, "Planets" if body == "Mars" else "Moons", [body, "Rosetta", "OSIRIS", "ESA"], L["obs"], "https://archives.esac.esa.int/psa/"


def mars(n, r, L, F, turn):
    t, url = datetime.fromisoformat(L["time"][:19]), r["url"]
    km = length(L["dist"] - 3390)
    lat = abs(round(L["lat"]))
    half = "north" if L["lat"] > 0 else "south"
    title, seen = SEEN.get(n) or (("Mars and Its Polar Ice", f"The white ground is ice around the {half} pole.") if n in ICE else ("Mars's North Polar Ice" if L["lat"] > 0 else "Mars's South Polar Ice", "") if L["dist"] < 4000 and lat > 78 else ("Mars", ""))
    over = "almost over the north pole" if L["lat"] > 78 else "almost over the south pole" if L["lat"] < -78 else "over the equator" if lat < 3 else f"over latitude {lat} degrees {half}"
    ls = L["ls"]
    name = ("spring", "summer", "fall", "winter")[int(ls // 90) % 4]
    other = ("fall", "winter", "spring", "summer")[int(ls // 90) % 4]
    story = [f"Mars Express was {over}, about {km} above the ground.", f"It was {name} in the north of Mars and {other} in the south.", f"Straight below the spacecraft, each pixel covers about {length(L['res'])}."]
    claims = [{"text": f"about {km} above the ground, over latitude {L['lat']:.1f} degrees (this frame's own label: {L['dist']:,.0f} km from the center of Mars, whose radius is 3,390 km)", "source": url}, {"text": f"nadir resolution about {length(L['res'])} (label)", "source": url},
              {"text": f"solar longitude {ls} degrees: northern {name}", "source": "https://www-mars.lmd.jussieu.fr/mars/time/solar_longitude.html"}]
    if seen:
        story.insert(1, seen)
    if n in EXTRA:
        claims.append(EXTRAS[EXTRA[n]])
    fact = F["facts"]["MarsExpress"][turn("MarsExpress") % len(F["facts"]["MarsExpress"])]
    story.append(fact["text"])
    claims += [fact, {"text": "color version, 400 to 650 nm, 640 by 480 pixels behind red, green and blue filters; the archive gives no center for each color, so the layers' wavelengths here are approximate", "source": "https://archives.esac.esa.int/psa/ftp/MARS-EXPRESS/VMC/MEX-M-VMC-3-RDR-EXT8-V1.0/DOCUMENT/EAICD_VMC.ASC"}]
    blurb = "Mars, seen by the small Visual Monitoring Camera on Mars Express, the Mars Webcam. One color snapshot in red, green and blue, all visible light between about 0.40 and 0.65 µm. The colors are approximate and made stronger than the camera's own, and the picture is shown twice as large as the camera took it."
    if L["over"] > 0.01:
        blurb += " The brightest parts are overexposed in the original."
    src = {"kind": "frames", "mission": "Mars Express", "instrument": "VMC", "view": "scene", "arcsec_per_pixel": round(39.75 * 3600 / 640, 2), "aligned": True, "upscale": 2, "first_look": {"id": "approximate-color", "name": "Approximate color", "colors": {"Blue": "#0000ff", "Green": "#00ff00", "Red": "#ff0000"}},
           "frames": [{"name": c, "format": "fits", "center_nm": nm, "gain": g, **({"exposure_s": L["exp"]} if L["exp"] else {})} for c, nm, g in (("Blue", 450.0, 1.02), ("Green", 550.0, 1), ("Red", 620.0, 1.09))]}
    return f"mars-mars-express-{t:%Y%m%dt%H%M%S}", f"{title} from Mars Express" if not title.endswith("Mars") or title == "Mars" else f"{title}, from Mars Express", t, blurb, story, claims, src, "Planets", ["Mars", "Red Planet", "Mars Express", "VMC", "Mars Webcam", "ESA"] + (["Arsia Mons", "volcano", "cloud"] if n == 583 else []), L["obs"], "https://archives.esac.esa.int/psa/"


def main(outdir, batch, review):
    read = lambda f: json.load(open(os.path.join(HERE, f)))
    rows = {int(r["number"]): {**r, "body": {"Amalthea": "Jupiter"}.get(r["target"], r["target"]) if r["src"] == "voyager" else r["target"]} for r in csv.DictReader(open("catalog/views-strong.csv"))}
    rows[193]["body"] = rows[205]["body"] = "Saturn"   # portraits of the planet with the moon as a dot
    rows[20]["body"] = "Jupiter"   # the archive says Ganymede, the picture shows Jupiter's clouds
    plan, labels, F = read("plan.json"), read("frames.json"), read("facts.json")
    F["voyager"] = json.load(open("catalog/voyager-facts.json"))
    used, made, count = {}, [], {}

    def turn(k):
        used[k] = used.get(k, -1) + 1
        return used[k]
    for n in sorted(rows):
        if str(n) not in plan or str(n) not in labels:
            continue
        r, L, p = rows[n], labels[str(n)], plan[str(n)]
        fn = {"voyager": voyager, "navcam": comet, "vmc": mars}.get(r["src"]) or (comet if r["body"] == "67P" else flyby)
        tid, name, t, blurb, story, claims, src, kind, al, obs, link = fn(n, r, L, F, turn)
        for f in src["frames"]:
            f.update(flip=p["flip"], cache=f"v{n:04d}" + (f"-{f['name'].lower()}" if r["src"] == "vmc" else ""), obs_id=obs, link=link, url=r["url"])
        src.update(window=p["window"], turn=p["turn"], spike=p.get("spike", 8), credit=CREDIT[r["src"]], sources=[dict(zip(("name", "url"), SOURCE[r["src"]]))])
        if p.get("sky"):
            src.update(sky=p["sky"], reach=p.get("reach", 25))
        for k in ("crop", "glow", "lit", "mask", "sky_percentile", "stripes"):
            if p.get(k) is not None and p.get("sky"):
                src[k] = p[k]
        fin = {"stretch": p["stretch"], "black": p["black"], "white": p["white"], **({"saturation": 2.0} if r["src"] == "vmc" else {}), **{a: p[b] for a, b in (("top", "top"), ("top_percentile", "toppct")) if b in p}}
        key = name, f"{t:%Y%m%d%H%M}"
        count[key] = count.get(key, 0) + 1
        made.append((n, tid, name, t, key, {"id": tid, "name": None, "blurb": blurb, "type": kind, "aliases": list(dict.fromkeys(al)), "missions": [src["mission"]], "story": " ".join(story), "source": src, "finish": fin, "facts": {"checked": CHECKED, "claims": claims}}))
    names, ids = set(), set()
    for n, tid, name, t, key, cfg in made:
        clock = f"{t:%H:%M:%S}" if count[key] > 1 else f"{t:%H:%M}"
        cfg["name"] = f"{name}, {day(t)}, {clock} UTC"
        if cfg["name"] in names:   # both cameras in the same second
            cfg["name"] += ", wide view" if cfg["source"]["instrument"].endswith("WAC") else ", close view"
        assert cfg["name"] not in names and tid not in ids, (n, tid, cfg["name"])
        names.add(cfg["name"])
        ids.add(tid)
        with open(os.path.join(outdir, tid + ".json"), "w") as f:
            json.dump(cfg, f, indent=2, ensure_ascii=False)
            f.write("\n")
    open(batch, "w").write("\n".join(m[1] for m in made) + "\n")
    json.dump([{"number": m[0], "id": m[1], "name": m[5]["name"], "story": m[5]["story"], "blurb": m[5]["blurb"]} for m in made], open(review, "w"), indent=0, ensure_ascii=False)
    print(len(made), "targets")


if __name__ == "__main__":
    main(*sys.argv[1:])
