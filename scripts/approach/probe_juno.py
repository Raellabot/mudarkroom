# Prints one JunoCam approach RDR label and the folder it sits in, to fit the framelet reader to the archive's layout.
# usage: probe_juno.py OUTDIR
import os, re, sys
sys.path.insert(0, os.path.dirname(__file__))
from juno_jupiter import get, products


def main(out):
    ps = products()
    print("products", len(ps), ps[0])
    text = get(ps[0]["lbl"]).decode("latin-1")
    print(text[:6000])
    folder = ps[0]["lbl"].rsplit("/", 1)[0] + "/"
    names = re.findall(r'href="([^"?#/]+)"', get(folder).decode("latin-1"))
    print("folder", folder, len(names), [n for n in names if ps[0]["pid"][:20] in n][:10])


if __name__ == "__main__":
    main(sys.argv[1])
