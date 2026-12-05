# Builds four JunoCam swaths and saves stretch tests (soft, and sky lifted for the moons) to choose the moons treatment before a full run.
# usage: probe_junomoons.py OUTDIR
import os, sys
import numpy as np
from PIL import Image
sys.path.insert(0, os.path.dirname(__file__))
from juno_jupiter import CANVAS, build, products, render, render_moons


def main(out):
    os.makedirs(os.path.join(out, "cubes"), exist_ok=True)
    ps = products()
    pick = [ps[int(f * (len(ps) - 1))] for f in (0.05, 0.4, 0.75, 0.98)]
    gain = np.array([1.0502, 1.0, 1.1441], np.float32)
    for p in pick:
        r = build((p, 114.0, out))
        print(r, flush=True)
        if "error" in r:
            continue
        cube = np.load(os.path.join(out, "cubes", p["pid"] + ".npz"))["cube"].astype(np.float32)
        c, h = CANVAS // 2, 360
        crop = cube[c - h:c + h, c - h:c + h]
        Image.fromarray(render(crop, r["top"], gain)).save(os.path.join(out, p["pid"] + "_soft.png"))
        for b in (15, 30, 60):
            Image.fromarray(render_moons(crop, r["top"], gain, b)).save(os.path.join(out, p["pid"] + f"_moons{b}.png"))
        z = cube[c - 40:c + 40, c - 40:c + 40]
        Image.fromarray(render(z, r["top"], gain)).resize((320, 320), Image.NEAREST).save(os.path.join(out, p["pid"] + "_zoom.png"))
    os.system("rm -rf " + os.path.join(out, "cubes"))


if __name__ == "__main__":
    main(sys.argv[1])
