# Mercury mosaics

Builds Mercury pictures from MESSENGER data (PDS Imaging Node), one layer per filter. Set `MERCURY_WORK` to a working folder that holds `idx/`, `fr/`, `tiles/`, `rtm/`, `nk/` (SPICE kernels from NAIF) and `fonts/`.

- `fetch.py`, `get.py`, `index_rows.py`, `fetch_frames.py`, `fetch_regional.py`: get the map tiles, the frame index rows, the flyby frames and the regional mosaics. Three tries each, then they stop.
- `geo.py`, `mos.py`: camera model from the kernels, projection onto one view, sub-pixel offsets.
- `full.py`: nine pointings by eleven filters into one planet. `one.py`: a single pointing. `nac.py`: a sharper gray layer.
- `glow.py`: takes the camera's stray light off the night side. `tie.py`: evens out broad color drifts against the orbital map (about half a percent).
- `maps.py`, `globe.py`, `caloris.py`: globes and regions from the color map tiles.
- `pole.py`: smooths the ragged edge of a globe at the poles.
- `regional.py`: turns a regional mosaic upright and crops it to the ground every filter saw.
- `present.py`, `finish.py`: pictures as the darkroom page draws them, plus black-point strips.
- `stacks.py`, `targets.py`: pack the finished mosaics for the subject builder and write the ten subjects' target files. `.github/workflows/mercury-build.yml` builds them.

Credit: NASA/Johns Hopkins University Applied Physics Laboratory/Carnegie Institution of Washington.
