# Packs the finished Mercury mosaics as one small file each for the subject builder: python stacks.py OUTDIR [ID...]
import numpy as np, os, sys
from PIL import Image

STEP = 2e-5   # reflectance per count
STACKS = {   # id: stack in MERCURY_WORK, longest side in pixels (0 keeps it)
    "mercury-flyby-1-messenger": ("m1t.npz", 0), "mercury-flyby-2-messenger": ("m2t.npz", 0),
    "mercury-globe-60-east-messenger": ("P60.npz", 2200), "mercury-globe-150-east-messenger": ("P150.npz", 2200), "mercury-globe-240-east-messenger": ("P240.npz", 2200), "mercury-globe-330-east-messenger": ("P330.npz", 2200),
    "caloris-basin-messenger": ("cal3.npz", 3600), "kuiper-crater-messenger": ("rtm/MDIS_RTM_W08_000525_0708128_1_crop.npz", 0), "bartok-crater-messenger": ("rtm/MDIS_RTM_W11_006647_4134437_1_crop.npz", 0), "picasso-crater-messenger": ("rtm/MDIS_RTM_W11_006350_4480580_1_crop.npz", 0),
}


# Counts stored as row-to-row differences split into high and low bytes, which pack smaller; frames.py undoes this.
def pack(a):
    d = np.diff(np.clip(np.rint(a / STEP), 0, 65535).astype(np.uint16), axis=1, prepend=np.uint16(0))
    return np.stack([(d >> 8).astype(np.uint8), (d & 255).astype(np.uint8)])


def resize(a, side):
    k = side / max(a.shape)
    return np.asarray(Image.fromarray(a.astype(np.float32)).resize((round(a.shape[1] * k), round(a.shape[0] * k)), Image.BICUBIC)), k


if __name__ == "__main__":
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    for name in sys.argv[2:] or STACKS:
        path, side = STACKS[name]
        z = np.load(os.path.join(os.environ["MERCURY_WORK"], path))
        keys = sorted((k for k in z.files if k.isdigit()), key=int)
        fade = np.clip((95.5 - z["inc"].astype(np.float32)) / 4, 0, 1) if "inc" in z.files else 1   # the unlit side fades to black past the terminator
        arrs = {k: np.nan_to_num(z[k]).astype(np.float32) * fade for k in keys}
        ok, scale = (z["ok"] & (arrs[keys[0]] > 0)).astype(np.float32), 1.0
        if side and side < max(ok.shape):
            arrs = {k: resize(a, side)[0] for k, a in arrs.items()}
            ok, scale = resize(ok, side)
        f = os.path.join(out, name + ".npz")
        np.savez_compressed(f, step=STEP, km=float(z["km"]) / scale, ok=ok > 0.5, **{"nm" + k: pack(a) for k, a in arrs.items()})
        print(name, ok.shape, keys, round(float(z["km"]) / scale, 4), os.path.getsize(f) // 10 ** 6, "MB", flush=True)
