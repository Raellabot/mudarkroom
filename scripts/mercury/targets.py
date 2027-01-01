# Writes the Mercury subjects' target files and their batch list: python targets.py REPO/build
import json, os, sys

CHECKED, PJ, ARC = "2027-01-01", "https://science.nasa.gov/photojournal/", "https://planetarydata.jpl.nasa.gov/img/data/messenger/"
CAT = "https://photojournal.jpl.nasa.gov/catalog/"
CREDIT = "Data: NASA/Johns Hopkins University Applied Physics Laboratory/Carnegie Institution of Washington (MESSENGER). Developed by RRR + Claude. Not made or endorsed by NASA, APL or Carnegie."
W8, W11 = [433, 480, 559, 629, 749, 828, 899, 996], [433, 480, 559, 629, 699, 749, 828, 899, 947, 996, 1013]
LOOK = "First look: infrared (996 nm) as red, near-infrared (749 nm) as green and violet (433 nm) as blue, with the color turned up a lot. To your eyes Mercury would look gray-brown."
LAYERS = {8: "Eight color filters, each its own layer, from violet to near-infrared, 0.43 to 1.00 µm.", 11: "Eleven color filters, each its own layer, from violet to near-infrared, 0.43 to 1.01 µm."}
GLOBE = "Made from MESSENGER's color map of the whole planet, so it is a view no camera took: the sunlight is evened out and there is no night side. " + LAYERS[8] + " " + LOOK + " Small gaps near the poles and along their edge were smoothed over."
FLYBY = "Mercury as MESSENGER flew away from it: a mosaic of nine camera pointings, 99 frames in all. " + LAYERS[11] + " " + LOOK + " Stray light in the camera was taken off the night side."
CROP = " " + LOOK + " The picture is turned to fill the frame: north is toward the upper {side}, about {deg} degrees from straight up."
MAP_FACTS = [
    ("the map: eight narrow-band filters, pictures taken from orbit", PJ + "a-colored-kuiper/"),
    ("blue tones: low-reflectance material; orange: smooth volcanic plains, in the same three filters", CAT + "PIA19421"),
    ("young crater rays look light blue or white; the plains formed from very fluid lavas", PJ + "colors-of-the-innermost-planet-view-1/"),
]
MAP = ("MSGRMDS_5001", "msgrmds_5001/", "MESSENGER MDIS eight-filter map of Mercury (MDR), PDS Imaging Node")
FRAMES = lambda s: (s, "msgrmds_2001/", "MESSENGER MDIS calibrated images, PDS Imaging Node")
RTM = lambda p, d: (p, f"msgrmds_8001/RTM/{p[:12]}/{d}/{p}.LBL", "MESSENGER MDIS regional targeted mosaics (RTM), PDS Imaging Node")
COMMON = ["Mercury", "MESSENGER", "MDIS"]
T = [   # id, name, waves, saturation, product, aliases, blurb, story, facts
    ("mercury-flyby-1-messenger", "Mercury from MESSENGER, January 14, 2008", W11, 2.5, FRAMES("08014_DEP_WAC_MOSAIC_1"), ["first flyby", "Caloris basin"], FLYBY,
     "MESSENGER took these pictures on January 14, 2008, as it left Mercury after its first flyby. Much of this side had never been seen by a spacecraft. The big pale circle at the upper right is the Caloris basin, a giant impact scar filled with smooth plains. The small bluish white spots, some with long streaks, are fairly young craters that threw out freshly crushed rock.",
     [("after closest approach on January 14, 2008, a 3 by 3 mosaic of a part not seen by spacecraft before; Caloris at upper right, filled with smooth plains; bluish bright spots are recent craters with fresh crushed rock", PJ + "mercury-shows-its-true-colors/")]),
    ("mercury-flyby-2-messenger", "Mercury from MESSENGER, October 6, 2008", W11, 2.5, FRAMES("08280_DEP_WAC_MOSAIC_2"), ["second flyby", "Kuiper crater", "Hokusai", "Debussy"], FLYBY,
     "MESSENGER took these pictures on October 6, 2008, leaving Mercury after its second flyby. The bright spot just below the center is Kuiper crater, first seen by Mariner 10 in the 1970s. Most of the land to its right had never been seen by a spacecraft. The long pale streaks that run down from the top are rays from a young crater, Hokusai, and reach more than 1,000 kilometers. The other rayed crater, at the lower right, is Debussy.",
     [("Kuiper just south of center, identified in Mariner 10 images in the 1970s; most of the terrain east of it seen for the first time; rays from a young crater in the north; a rayed crater southeast of Kuiper", PJ + "mercury-as-never-seen-before/"),
      ("99 frames, 3 columns by 3 rows by 11 filters", PJ + "what-a-difference-a-week-can-make/"), ("Hokusai's rays extend over 1,000 kilometers (source: over a thousand kilometers)", PJ + "hokusai-paints-a-wave-of-rays/"),
      ("first spacecraft images of Debussy came from the second flyby", CAT + "PIA13471")]),
    ("mercury-globe-60-east-messenger", "Mercury color globe, Rachmaninoff and Rembrandt side", W8, 2.0, MAP, ["Rachmaninoff", "Rembrandt", "Picasso", "Debussy", "Hokusai"], GLOBE,
     "The side of Mercury centered on 60 degrees east. The orange disk with a dark blue ring, above the center, is Rachmaninoff, a basin 290 kilometers across. The brightest orange patch, up and to the right of it, surrounds a volcanic vent that threw out very fine particles. At the lower right is Rembrandt, 715 kilometers across, Mercury's second largest impact basin. The white burst at the lower left is the young crater Debussy. Blue marks dark rock, and orange marks volcanic plains.",
     [("Rachmaninoff basin is 290 kilometers in diameter, with smooth volcanic plains inside its inner ring", PJ + "young-volcanism-on-mercury/"), ("Rachmaninoff's inner ring looks blue: low-reflectance material", CAT + "PIA15861"),
      ("volcanic vent northeast of Rachmaninoff at 35.84 N, 64.00 E; very fine particles thrown out explosively", PJ + "this-space-for-vent/"), ("Rembrandt: 715 kilometers, second largest impact basin on Mercury", CAT + "PIA17370"),
      ("Debussy's bright rays suggest it is fairly young", CAT + "PIA16297")]),
    ("mercury-globe-150-east-messenger", "Mercury color globe, Caloris side", W8, 2.0, MAP, ["Caloris basin", "Caloris Planitia"], GLOBE,
     "The side of Mercury centered on 150 degrees east. The large tan circle near the top is the Caloris basin, an impact scar about 1,550 kilometers across that lava later filled. Some of the dark blue dots inside it are craters that dug up darker rock from below. Long pale streaks are rays of crushed rock from younger craters.",
     [("Caloris basin is about 1,550 kilometers in diameter", PJ + "caloris-basin-in-color/"), ("bright rays are freshly crushed rock thrown out by recent impacts", PJ + "mercury-shows-its-true-colors/"), ("craters in Caloris excavated low-reflectance material from below the volcanic plains that fill it", CAT + "PIA19421")]),
    ("mercury-globe-240-east-messenger", "Mercury color globe, Beethoven and Tolstoj side", W8, 2.0, MAP, ["Beethoven basin", "Tolstoj basin", "Degas", "Bartok"], GLOBE,
     "The side of Mercury centered on 240 degrees east. The dark blue patch at the left, below the middle, surrounds the Tolstoj basin, 355 kilometers across, whose floor was flooded by smooth plains. The dark rock around it was thrown out by the impact. Beethoven, about 650 kilometers across, sits below the center, and is much harder to see. The small bright blue crater near the top, with white rays, is Degas.",
     [("Tolstoj basin, 355 kilometers in diameter (source: 355 km), smooth plains inside, a large region of low-reflectance ejecta around it", CAT + "PIA17921"), ("Tolstoj's floor appears to have been flooded by lavas", CAT + "PIA15512"),
      ("Beethoven basin: about 650 kilometers in diameter (source: ~650 km), centered near 20 S, 236 E", PJ + "less-than-zero/"), ("Degas: distinctive blue low-reflectance material", CAT + "PIA16299"), ("rays from Degas crater", CAT + "PIA15241"), ("Degas at 37.1 N", CAT + "PIA15610")]),
    ("mercury-globe-330-east-messenger", "Mercury color globe, Kuiper side", W8, 2.0, MAP, ["Kuiper crater", "Debussy", "Hokusai"], GLOBE,
     "The side of Mercury centered on 330 degrees east. The yellow-white burst just below the center is Kuiper crater, 62 kilometers across. It stands out because it is young: its bright blanket of thrown-out rock will darken over several hundred million years. The white burst at the lower right is Debussy, and the long pale streaks from the top are rays from Hokusai.",
     [("Kuiper crater is 62 kilometers in diameter; bright and colorful mostly because it is young; its rays will fade over several hundred million years", PJ + "a-close-up-view-of-mercurys-colors-2/"), ("Kuiper at 11.3 S, 328.6 E", CAT + "PIA14863"),
      ("Debussy's extensive rays; first seen by spacecraft in 2008", CAT + "PIA13471"), ("Hokusai's rays extend over a thousand kilometers", PJ + "hokusai-paints-a-wave-of-rays/")]),
    ("caloris-basin-messenger", "Caloris basin, Mercury", [433, 749, 996], 1.8, ("MSGRMDS_6001", "msgrmds_6001/", "MESSENGER MDIS three-filter map of Mercury (MD3), PDS Imaging Node"), ["Caloris Planitia", "impact basin", "Munch", "Sander", "Poe"],
     "The Caloris basin from MESSENGER's sharpest color map. Three color filters, each its own layer: violet, near-infrared and infrared, 0.43 to 1.00 µm. " + LOOK + " The map joins pictures taken under different light, so the soft green patches, strongest near the top right, come from the lighting and not from the ground. North is up.",
     "Caloris is an impact basin about 1,550 kilometers across. The plains that fill it, orange here, are volcanic. The bright orange spots just inside the rim are thought to mark volcanic features. The three dark blue craters near the top left are Munch, Sander and Poe, which dug up darker rock from below the plains.",
     [("Caloris basin is about 1,550 kilometers in diameter; bright orange spots just inside the rim are thought to mark volcanic features", PJ + "caloris-basin-in-color/"), ("Munch, Sander and Poe, left to right, in the northwest of Caloris: smooth volcanic plains look orange and the darker rock they dug up looks blue", CAT + "PIA19421")]),
    ("kuiper-crater-messenger", "Kuiper crater, Mercury", W8, 1.8, RTM("MDIS_RTM_W08_000525_0708128_1", "2011_245"), ["Kuiper", "rayed crater"],
     "A close look from MESSENGER's wide-angle camera, September 2, 2011. " + LAYERS[8] + CROP.format(side="right", deg=18),
     "Kuiper is a bright, fairly young crater, 62 kilometers across. The blanket of rock it threw out looks redder than the land around it, perhaps because the impact dug up a different rock from below. Bright rays spread from it in all directions. It is named for the astronomer Gerard Kuiper, who worked on the Mariner 10 mission.",
     [("Kuiper: 62 kilometers; bright rays, a relatively young crater; redder ejecta, maybe a different material from depth; acquired September 2, 2011", PJ + "color-close-up-of-kuiper/"), ("named for Gerard Kuiper, a member of the Mariner 10 team", CAT + "PIA11355")]),
    ("bartok-crater-messenger", "Bartók crater, Mercury", W11, 1.8, RTM("MDIS_RTM_W11_006647_4134437_1", "2013_145"), ["Bartok", "central peak"],
     "A close look from MESSENGER's wide-angle camera, May 25, 2013. " + LAYERS[11] + CROP.format(side="left", deg=27),
     "Bartók, near the top, is 117 kilometers across. The blue, dark peak at its center suggests that the rock pushed up from below differs from the ground around it. The small crater with bright rays below it is young. Bartók is named for the Hungarian composer and pianist Béla Bartók.",
     [("Bartók: about 117 kilometers (source: 117 km); its central peak looks blue and darker, which suggests different material; a young rayed crater to the southwest", PJ + "bartoks-blues/"), ("Bartók is 117 kilometers in diameter (source: 117 km); named for Béla Bartók", PJ + "beautiful-bartok/")]),
    ("picasso-crater-messenger", "Picasso crater, Mercury", W11, 1.8, RTM("MDIS_RTM_W11_006350_4480580_1", "2013_202"), ["Picasso", "volcanic pit", "vent"],
     "A close look from MESSENGER's wide-angle camera, July 21, 2013. " + LAYERS[11] + CROP.format(side="right", deg=36),
     "Picasso is 133 kilometers across. The bright curved trench in its floor is a pit that may have formed when magma drained away underground and the surface fell in. MESSENGER's scientists also list it as an explosive volcanic vent. The dark blue patch below and to the right is rock that reflects unusually little light.",
     [("Picasso: 133 kilometers; a large arc-shaped pit on the eastern side of its floor, postulated to have formed when magma subsided or drained and the surface collapsed", PJ + "pits-picasso-and-mercurys-history/"), ("Picasso's arc-shaped pit shown as an example of explosive volcanic vents, next to a patch of low-reflectance material", CAT + "PIA17373")]),
]


def target(tid, name, waves, sat, product, aliases, blurb, story, facts):
    obs, path, source = product
    frames = [{"name": f"{w} nm", "center_nm": w, "obs_id": obs, "url": ARC + path} for w in waves]
    on = {433: "#0000ff", 749: "#00ff00", 996: "#ff0000"}
    hint = lambda w: on.get(w) or ("#0080ff" if w < 520 else "#80ff00" if w < 700 else "#ffff00" if w < 760 else "#ff8000")
    extra = MAP_FACTS if product is MAP else [("infrared, near-infrared and violet pictures shown as red, green and blue; an eye sees about 400 to 700 nm", PJ + "mercury-shows-its-true-colors/")]
    return {
        "id": tid, "name": name, "blurb": blurb, "type": "Planets", "aliases": COMMON + aliases, "missions": ["MESSENGER"], "story": story,
        "source": {
            "kind": "frames", "mission": "MESSENGER", "instrument": "MDIS WAC", "view": "stack", "cache": tid, "arcsec_per_pixel": 1.0,
            "first_look": {"id": "enhanced-color", "name": "Enhanced color", "colors": {f"{w} nm": hint(w) for w in waves}, "weights": {f"{w} nm": int(w in on) for w in waves}},
            "frames": frames, "credit": CREDIT, "sources": [{"name": source, "url": ARC + path.split("/")[0] + "/"}],
        },
        "finish": {"stretch": 0.6, "black": 1, "white": 60, "saturation": sat, "even": True, "palettes": {"stretch": 1.5, "white_point": 65, "saturation": 1.2}},
        "facts": {"checked": CHECKED, "claims": [{"text": t, "source": s} for t, s in facts + extra]},
    }


if __name__ == "__main__":
    for row in T:
        json.dump(target(*row), open(os.path.join(sys.argv[1], "targets", row[0] + ".json"), "w"), indent=2, ensure_ascii=False)
    open(os.path.join(sys.argv[1], "batches", "mercury-1.txt"), "w").write("\n".join(r[0] for r in T) + "\n")
