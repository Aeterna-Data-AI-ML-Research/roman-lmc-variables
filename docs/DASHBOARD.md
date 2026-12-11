# Pipeline data explorer

The [photometry dashboard](https://aeterna-data-ai-ml-research.github.io/roman-lmc-variables/site/) opens on the 33-visit LMC snapshot. Source explorer links such as `#field?source=1272&visit=16` restore the source, exposure, light curve, and available image stamp. The overview links to the later blend follow-up and transit studies. Visit diagnostics and Pipeline logs show the underlying archived measurements and run history.

The project entry point forwards visitors to `site/` and preserves the selected view, source, and visit. The Pages workflow and the Docker image use the same staging script to copy the dashboard and the verified cards to their public paths.

Open [Discoveries](https://aeterna-data-ai-ml-research.github.io/roman-lmc-variables/site/#discoveries) for the three publication cards and source reports. The cards are served from their original files in the [discovery records](discoveries/README.md). Select a card to view the full-resolution image.

## Serve with Docker

```sh
docker build -f Dockerfile.dashboard -t roman-lmc-dashboard .
docker run --rm --cpus 1.5 --memory 2g --memory-swap 2g \
  -p 127.0.0.1:8000:80 roman-lmc-dashboard
```

Open `http://127.0.0.1:8000/site/#discoveries`. The image contains the dashboard, its data snapshot, and the three cards. Report links open the source documentation on GitHub.

On a macOS volume where Docker reports an `xattr` error, build from a tar stream with the same dashboard files:

```sh
set -o pipefail
COPYFILE_DISABLE=1 tar --no-xattrs --exclude='._*' --exclude='.DS_Store' -cf - \
  Dockerfile.dashboard Dockerfile.dashboard.dockerignore index.html site \
  scripts/stage_roman_dashboard.sh docs/discoveries/variable-stars/*/files/card_*.png \
  | docker build --network none -f Dockerfile.dashboard -t roman-lmc-dashboard -
```

## Update the data

The files in `site/data/` and `site/images/` are a snapshot. To refresh them from a local run folder (the one holding `data/` and `outputs/`):

```sh
# 1. File listing used by the "Files on disk" section
python3 - <<'PY'
import os, json
rows = []
for top in ["data", "outputs"]:
    for dp, dn, fn in os.walk(top):
        if dp.startswith("outputs/dashboard"): continue
        for f in fn:
            if f.startswith("._") or f == ".DS_Store": continue
            p = os.path.join(dp, f); s = os.stat(p); rows.append([p, s.st_size, int(s.st_mtime)])
os.makedirs("outputs/dashboard", exist_ok=True)
json.dump(rows, open("outputs/dashboard/inventory.json", "w"))
PY

# 2. Datasets (writes {rows, meta} JSON; the page accepts that form too)
python3 src/dashboard/extract.py "$PWD" site/data

# 3. Images (needs only numpy and Pillow; reads the lz4 ASDF blocks directly)
cp src/dashboard/render_images.py src/dashboard/asdfread.py outputs/dashboard/
python3 outputs/dashboard/render_images.py full
python3 outputs/dashboard/render_images.py patch
python3 outputs/dashboard/render_images.py stamps 0 33
python3 outputs/dashboard/render_images.py sprite
cp outputs/dashboard/images/*.png outputs/dashboard/images/*.jpg site/images/
cp outputs/dashboard/images/patch_meta.json site/data/image_patches.json
cp outputs/dashboard/images/stamps_meta.json site/data/stamps_1272.json
```

## Files

- `index.html` — the page (all charts are D3, drawn client-side)
- `dashboard.css` and `workspace.js` — appearance, navigation, and linked source/visit inspection
- `dash-shim.js` — a small loader that fetches `data/*.json` and redraws charts when data arrives or the window resizes
- `vendor/d3.v7.min.js` — D3 v7 (ISC licence, see `vendor/d3-LICENSE.txt`)
- `data/` — JSON datasets, `images/` — rendered images
