# Describes each preview as numbers with a picture model (DINOv2 small), so that near repeats can be grouped.
# usage: embed.py OUT_DIR RELEASE SOURCE [SOURCE ...]
import glob, io, os, subprocess, sys, tarfile
import numpy as np, timm, torch
from PIL import Image


def main(out, release, *sources):
    model = timm.create_model("vit_small_patch14_dinov2.lvd142m", pretrained=True, num_classes=0, img_size=224).eval()
    cfg = timm.data.resolve_model_data_config(model)
    mean, std = np.array(cfg["mean"], "f4"), np.array(cfg["std"], "f4")
    for src in sources:
        os.makedirs(f"{out}/{src}", exist_ok=True)
        subprocess.run(["curl", "-sfL", "--retry", "2", "-o", f"{out}/{src}/tiles.tar", f"https://raw.githubusercontent.com/{os.environ['GITHUB_REPOSITORY']}/views-tiles/tiles-{src}.tar"], check=True)
        keys, pics, vecs = [], [], []

        def flush():
            if pics:
                x = torch.from_numpy(np.stack(pics)).permute(0, 3, 1, 2)
                with torch.inference_mode():
                    vecs.append(torch.nn.functional.normalize(model(x), dim=1).numpy().astype("f2"))
                pics.clear()
        for path in sorted(glob.glob(f"{out}/{src}/*.tar")):
            with tarfile.open(path) as tar:
                for m in tar:
                    im = Image.open(io.BytesIO(tar.extractfile(m).read())).convert("RGB").resize((224, 224), Image.BICUBIC)
                    keys.append(m.name.split(".")[0])
                    pics.append((np.asarray(im, "f4") / 255 - mean) / std)
                    if len(pics) == 32:
                        flush()
            print(path, len(keys), flush=True)
        flush()
        np.savez_compressed(f"{out}/vectors-{src}.npz", keys=np.array(keys), vecs=np.concatenate(vecs))
        subprocess.run(["gh", "release", "upload", release, f"{out}/vectors-{src}.npz", "--clobber"], check=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
