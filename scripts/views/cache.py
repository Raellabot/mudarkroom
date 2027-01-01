# Turns the kept originals (NNNN.npz) into the files the build reads (image plus quality flags), one per layer.
# usage: cache.py ORIGINALS_DIR CACHE_DIR NUMBER ...
import csv, os, sys
import numpy as np
from scipy import ndimage

GAINS = {"red": 1.09, "green": 1, "blue": 1.02}


# The color camera's darkening toward the corners, measured from its own raw and corrected files; kept small and enlarged here.
def flat():
    f = np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), "vmc-flat.npy"))
    y, x = np.mgrid[:480, :640] / 8.0
    return np.stack([ndimage.map_coordinates(k, [y, x], order=1, mode="nearest") for k in f])


def layers(src, image, bad):
    if src == "voyager":   # I/F times 10,000; 32767 marks overexposed pixels, which take the brightest good level
        x = image.astype(np.float32)
        sat = x >= 32767
        x = x / 1e4
        if sat.any():
            x[sat] = x[~sat & ~bad].max() if sat.mean() < 0.0005 else np.percentile(x[~sat & ~bad], 99.9)
        x[bad] = 0
        return {"": (x, bad)}
    if src == "vmc":   # samples and lines are stored the other way around; -1 marks overexposed pixels. The corner darkening goes back in, so the camera runs out of range at one level everywhere (240 here).
        c = image[:3].astype(np.float32).transpose(0, 2, 1)
        over = ndimage.binary_closing((c <= -0.99).any(0), iterations=1)
        g = np.array([GAINS[k] for k in ("red", "green", "blue")])[:, None, None]
        c = np.minimum(np.where(over, 999, np.clip(c, 0, None) / flat()), 240 / g).astype(np.float32)
        return {"-" + k: (c[i], np.zeros(over.shape, bool)) for i, k in enumerate(("red", "green", "blue"))}
    return {"": (np.where(bad, 0, image).astype(np.float32), bad)}


def main(originals, out, *numbers):
    src = {r["number"]: r["src"] for r in csv.DictReader(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "catalog", "views-strong.csv")))}
    os.makedirs(out, exist_ok=True)
    for n in numbers:
        z = np.load(f"{originals}/{int(n):04d}.npz")
        bad = np.unpackbits(z["bad"])[:z["image"].size].reshape(z["image"].shape).astype(bool)
        for k, (x, b) in layers(src[str(int(n))], z["image"], bad).items():
            np.savez(f"{out}/v{int(n):04d}{k}.npz", image=x, quality=np.where(b, -1, 0).astype(np.int32))


if __name__ == "__main__":
    main(*sys.argv[1:])
