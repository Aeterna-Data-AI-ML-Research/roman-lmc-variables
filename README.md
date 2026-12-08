# Roman LMC Level 2 pilot

This pilot checks that Roman’s calibrated exposures can be downloaded and opened before retrieving the full sequence. The [search plan](docs/ROMAN_VARIABLE_STAR_PLAN.md) covers the subsequent photometry and variability search.

## Repository layout

```text
config/   Pilot visit manifest
docs/     Scientific goals, methods, and success criteria
src/      Pilot downloader and ASDF verifier
data/     Local downloaded files, ignored by Git
```

## Verification status

On December 8, 2026, the pinned Docker image built on `linux/arm64`. Inside Docker, the STScI tutorial control opened as a Roman `ImageModel` with a 4088 × 4088 science array, matching uncertainty and data-quality arrays, and 16,026,206 unflagged pixels with finite science and positive uncertainty. The saved control has SHA-256 `c59d9c060e40dc20933b6e863e48e8b72edc88b94cc0f59e9163dd36f4fb77fa`.

The public MAST download route returned HTTP 404 with an upstream DAAPI 503 for each selected LMC filename. The three actual science files remain pending. The pilot is limited to those three products, so rerunning it cannot start the full sequence.

## Selected exposures

Use detector **WFI09**, filter **F146**, in MAST program **1018**. The three visits are consecutive in dataset M’s November 30, 2026 observing block and have nearly identical pointing centers. Each visit lists one F146 exposure. WFI09 is the detector in the archived dataset ID for the middle visit and gives a concrete detector to use for the neighboring visits. [Dataset M visit list](https://roman-docs.stsci.edu/files/278176851/278176858/1/1796739026355/visits_M.csv) · [Middle exposure catalog record](https://mast.stsci.edu/portal/Mashup/Clients/Mast/Portal.html?searchQuery=r0101802001001002195_0001_wfi09_f146)

| Visit | Start (UTC) |
| --- | --- |
| `0101802001001002194` | 12:47:57 |
| `0101802001001002195` | 12:49:54 |
| `0101802001001002196` | 12:51:47 |

## Build and run

From the project directory with Docker running, build the image and mount a local directory for downloads. The Dockerfile pins the base image digest and `requirements.txt` pins the resolved Python packages. Allow roughly 1 GB of free data space for this pilot. All downloads and Python processing run inside the container.

```sh
docker build -t roman-lmc-pilot .
mkdir -p data
docker run --rm --mount "type=bind,source=$PWD/data,target=/data" roman-lmc-pilot
```

If Docker reports an xattr or AppleDouble error when building from a macOS external volume, send a clean build context with macOS `tar`.

```sh
COPYFILE_DISABLE=1 tar --format ustar --no-xattrs -cf - \
  Dockerfile requirements.txt src/roman_pilot.py config/pilot-products.json \
  | docker build -t roman-lmc-pilot -
```

The run uses `config/pilot-products.json` as its fixed visit manifest. It writes only validated files into `data/`. Interrupted or invalid downloads do not replace completed files. A rerun reads and validates files that already exist. It reports errors per product and returns a nonzero exit status if any of the three files fail.

## Verify locally

The verifier opens each ASDF as a Roman `ImageModel`, checks the detector and filter, and reads the science, uncertainty, and integer data-quality arrays. It emits one JSON record per file with the science shape, count and median of usable pixels, and the file’s SHA-256 checksum. The pilot passes only when all three LMC files pass. Repeat verification with networking disabled and the data mounted read-only.

```sh
docker run --rm --network none \
  --mount "type=bind,source=$PWD/data,target=/data,readonly" \
  roman-lmc-pilot --verify-only
```

## Archive troubleshooting

If the download route is unavailable, search the visit or detector identifiers in [MAST Roman WFI](https://mast.stsci.edu/search/ui/#/roman), select the three WFI09 `*_cal.asdf` products, and generate a Quick API Script from the download menu. The resulting official URLs can also be used to retrieve the products into `data/`, followed by offline verification. [MAST download options](https://archive.stsci.edu/contents/newsletters/september-2026/ftps-batch-staging-discontinuing-from-mast)

The STScI tutorial simulation provides an independent check of the reader if the real-exposure archive is temporarily unavailable. The result is marked `simulated` and saved under `data/simulation/`. This check does not count toward the three LMC exposures. [STScI ASDF tutorial](https://spacetelescope.github.io/roman_notebooks/notebooks/working_with_asdf/working_with_asdf.html)

```sh
docker run --rm --mount "type=bind,source=$PWD/data,target=/data" \
  roman-lmc-pilot --simulation
```
