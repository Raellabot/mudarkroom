# Writes the Rosetta comet 67P approach list from the navigation camera (see sets_rosetta-67p.py).
# usage: sets_rosetta-67p-navcam.py OUT.csv
import os, sys

sys.path.insert(0, os.path.dirname(__file__))
from importlib import import_module

if __name__ == "__main__":
    import_module("sets_rosetta-67p").main(sys.argv[1], True)
