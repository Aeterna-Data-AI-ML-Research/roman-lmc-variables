# Roman LMC Level 2 pilot

This pilot checks that Roman’s calibrated exposures can be downloaded and opened before retrieving the full sequence. The [search plan](ROMAN_VARIABLE_STAR_PLAN.md) covers the subsequent photometry and variability search.

The [Roman LMC active discovery plan](ROMAN_LMC_ACTIVE_DISCOVERY_PLAN.md) covers the commissioning-data variability sweep, Dataset Q colors for source 1272, photometry qualification, and manual publication handoff.

Run it with `bash scripts/run_roman_lmc_discovery.sh all`. The [discovery run report](ROMAN_LMC_ACTIVE_DISCOVERY_RUN.md) covers how to resume individual stages, verified results, and unresolved candidates.

With the four-patch discovery archive and cached pixels in place, replay the latest follow-up without downloading data.

```bash
bash scripts/run_roman_lmc_discovery.sh offline all
```

The offline follow-up tested 12 leads without reproducing their proposed periods, recovered six usable Dataset Q bands for source 1272, and supported target localization for 31 of 79 unresolved alerts. After rescoring all 25,998 sources, 15 entered the review queue. Both rankings remain available because the correction attenuates genuine variability near the 23.42-minute pointing period. [Methods, results, and archive paths](ROMAN_LMC_OFFLINE_REFINEMENT.md)

Run `bash scripts/run_roman_lmc_discovery.sh offline independent` for the unified 59-lead test on existing exposures. The verifier uses neighbor-subtracted aperture photometry, tests excess scatter and the discovery period's Rayleigh lobe, and checks difference stamps and local catalog coverage. [Confirmation methods, results, and replay commands](ROMAN_LMC_INDEPENDENT_CONFIRMATION.md)

The 438-visit bright-star screen found eight sub-1% aperture light curves. The frozen search recovered one of 2,080 covered 1% injections and recorded zero alerts on eight unmodified controls. [Bright-star results and replay command](ROMAN_LMC_BRIGHT_TRANSITS.md)

The subsequent error-calibration replay trained thresholds on 26 separate stars. With per-curve point-to-point studentization, it recovered 1,711 of 2,080 covered injections on the eight bright stars, with zero alerts on those stars or 16 separate auxiliary controls. [Error-calibration report and replay command](ROMAN_LMC_TRANSIT_ERROR_CALIBRATION.md)

On 300 fresh WFI09 stars selected before acquisition, the frozen studentized search recovered 44,753 of 78,450 covered 1% injections (57.0%). Ten unmodified curves alerted. The larger test failed both release gates. [300-star holdout report](ROMAN_LMC_STUDENTIZED_HOLDOUT.md)

The WFI09 follow-up identified four OGLE RR Lyrae alerts, then validated a WCS-centered aperture and physical vetoes on 76 previously unsearched reserves. Covered 1% recovery rose from 51.1% to 60.9% on those stars, with one unmodified alert after vetting. [Recovery and alert audit](ROMAN_LMC_WFI09_FOLLOWUP.md)

Transit-protected pixel-phase and common-mode correction recovered 32.8% of covered native-pixel injections on 24 new WFI09 stars, versus 33.1% for the existing search. Separate Dataset M follow-up reproduced the periodic signals in 212287 and 184508. [Native injection and six-lead report](ROMAN_WFI09_PHASE_AND_LEADS.md)

The offline two-source follow-up found a 10.07-hour signal in blue source 212287 and two signals at 2.64 and 2.31 hours in source 184508. Both survived native-pixel neighbor fitting. The Dataset Q colors leave their subtypes open. [Period aliases, blend checks, colors, and replay](discoveries/variable-stars/PERIODS_AND_BLEND_CHECKS.md)

An original-visits-only fit predicted the 2.31-hour signal of 184508 in 133 additional WFI09 visits. Blind first-to-second-half discovery failed. Across 374 comparison stars, only known RR Lyrae exceeded the targets' scores at the candidate periods. [Phase transfer, field controls, and luminosity audit](discoveries/variable-stars/VALIDATION_AUDIT.md)

## Repository layout

```text
config/   Pilot visit manifest
docs/     Scientific goals, methods, and success criteria
src/      Pilot downloader, ASDF verifier, and photometry smoke test
site/     Static GitHub Pages data explorer
data/     Local downloaded files, ignored by Git
```

The [photometry dashboard](https://aeterna-data-ai-ml-research.github.io/roman-lmc-variables/site/) opens the 33-visit LMC field, source light curves, detector images, and archived pipeline logs. [Local preview and snapshot refresh](DASHBOARD.md)

## Verification status

On December 8, 2026, the pinned Docker image built on `linux/arm64`. Inside Docker, the STScI tutorial control opened as a Roman `ImageModel` with a 4088 × 4088 science array, matching uncertainty and data-quality arrays, and 16,026,206 unflagged pixels with finite science and positive uncertainty. The saved control has SHA-256 `c59d9c060e40dc20933b6e863e48e8b72edc88b94cc0f59e9163dd36f4fb77fa`.

The initial MAST retrieval returned HTTP 404 with an upstream DAAPI 503. On retry it redirected to S3 and returned HTTP 403 `SignatureDoesNotMatch`. The download-info endpoint returned a presigned URL for each expected filename. Removing the explicit default `:443` from the URL authority, while preserving the signed path and query, returned valid ASDF data for all three objects. The downloader now performs this fallback and logs only the unsigned cloud object path. The pilot is limited to the three selected products.

All three real Level 2 files were downloaded and verified in Docker with networking disabled and `data/` mounted read-only. Each file contains 4088 × 4088 science, uncertainty, and DQ arrays and matches the manifest’s visit, detector, and filter. The third file succeeded on retry after a staging-file error on the external volume.

| Visit suffix | SHA-256 |
| --- | --- |
| `2194` | `e9cad62c4ce287003d437c952086f4885f39b654a7b7481496781e96ed8522c7` |
| `2195` | `61c0f5e2781ba5f2259d0c094d9d4b278e0d61e9dc4e4a029ab664b007a5afbc` |
| `2196` | `0fc080380b8a3cd582e12493066b2450d8b7e4fd66054ed59928ac435023a5ba` |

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
  Dockerfile requirements.txt src/*.py config/pilot-products.json \
  | docker build -t roman-lmc-pilot -
```

The run uses `config/pilot-products.json` as its fixed visit manifest. It writes only validated files into `data/`. Interrupted or invalid downloads do not replace completed files. A rerun reads and validates files that already exist. It reports errors per product and returns a nonzero exit status if any of the three files fail.

## Verify locally

The verifier opens each ASDF as a Roman `ImageModel`, checks the visit ID, detector, and filter, and reads the science, uncertainty, and integer data-quality arrays. It emits one JSON record per file with the science shape, count and median of usable pixels, and the file’s SHA-256 checksum. The pilot passes only when all three LMC files pass. Repeat verification with networking disabled and the data mounted read-only.

```sh
docker run --rm --network none \
  --mount "type=bind,source=$PWD/data,target=/data,readonly" \
  roman-lmc-pilot --verify-only
```

## Archive troubleshooting

The Astroquery Roman WFI metadata and product-list requests timed out during this check, so no catalog `dataURI` was returned. The separately tested direct MAST download-info lookup verified the three filenames and these S3 object URIs. The Astroquery public cloud index listed Roman, but returned no usable locations for the three filename-based lookups. MAST’s presigned URLs provided a working route to the objects below. The presigned credentials expire and are never persisted.

```text
s3://roman-hlpp-arch-stor-l2-ops/science_wfi_level_2/r0101802001001002194_0001_wfi09_f146_cal.asdf
s3://roman-hlpp-arch-stor-l2-ops/science_wfi_level_2/r0101802001001002195_0001_wfi09_f146_cal.asdf
s3://roman-hlpp-arch-stor-l2-ops/science_wfi_level_2/r0101802001001002196_0001_wfi09_f146_cal.asdf
```

Repeat the exact catalog comparison in Docker when the search service responds. The Roman mission product-list fields for the filename and archive URI are `filename` and `uri`.

```sh
docker run --rm -i --entrypoint python roman-lmc-pilot - <<'PY'
import json
from pathlib import Path
from astroquery.mast import MastMissions, Observations, conf

conf.timeout = 15
config = json.loads(Path('/app/config/pilot-products.json').read_text())
mast = MastMissions(mission='roman_wfi')
rows = mast.query_criteria(program=config['program'], detector=config['detector'],
                          optical_element=config['filter'], visit_id=config['visits'], limit=12)
dataset_column = mast.get_dataset_kwd()
expected = {f'r{visit}_0001_wfi09_f146' for visit in config['visits']}
datasets = [str(row[dataset_column]) for row in rows if str(row[dataset_column]) in expected]
if datasets:
    products = mast.get_product_list(datasets)
    selected = [row for row in products if str(row['filename']) in {f'{s}_cal.asdf' for s in expected}]
    if selected:
        for row in selected:
            print(row['filename'], row['uri'])
        Observations.enable_cloud_dataset()
        print(Observations.get_cloud_uris([str(row['uri']) for row in selected]))
PY
```

If the download route is unavailable, search the visit or detector identifiers in [MAST Roman WFI](https://mast.stsci.edu/search/ui/#/roman), select the three WFI09 `*_cal.asdf` products, and generate a Quick API Script from the download menu. The resulting official URLs can also be used to retrieve the products into `data/`, followed by offline verification. [MAST download options](https://archive.stsci.edu/contents/newsletters/september-2026/ftps-batch-staging-discontinuing-from-mast)

The STScI tutorial simulation provides an independent check of the reader if the real-exposure archive is temporarily unavailable. The result is marked `simulated` and saved under `data/simulation/`. This check does not count toward the three LMC exposures. [STScI ASDF tutorial](https://spacetelescope.github.io/roman_notebooks/notebooks/working_with_asdf/working_with_asdf.html)

```sh
docker run --rm --mount "type=bind,source=$PWD/data,target=/data" \
  roman-lmc-pilot --simulation
```

## Offline photometry smoke test

With the STScI simulation saved under `data/simulation/`, run the same image with networking disabled. The mount must be writable for the JSON report. All input and output for this test are confined to `data/simulation/`.

```sh
docker run --rm --network none \
  --mount "type=bind,source=$PWD/data,target=/data" \
  --entrypoint python roman-lmc-pilot /app/src/photometry_smoke_test.py
```

The test uses the 512 × 512 native patch at detector coordinates `(3200, 128)`, masking flagged pixels and invalid measurements. DAOStarFinder detected **19** sources. Eight isolated stars supplied the empirical PSF, and **15** sources yielded usable fits. The median reduced chi-squared was **1.84** in the original cutout and **0.99** in the injected frames.

The test renders the fitted field and ten known variables onto three native pixel grids, with subpixel shifts and seeded Poisson and read noise. Six injections sample sinusoidal changes, two are single-frame flares, and two are single-frame eclipses. A source must be detected in at least two frames. Forced PSF fits on all three frames must recover both changes from the first frame within 15% of the star’s largest injected change, with peak change detected at five sigma. All **10 of 10** passed, with a delta-flux RMSE of **3.39** in the simulated image’s rate units. The detailed results are in `data/simulation/photometry_smoke_report.json`.

The injected frames use the same regularized empirical PSF for rendering and fitting. This checks the measurement path under controlled conditions. Period recovery, PSF mismatch, and sensitivity on real crowded LMC fields need separate tests.

## SQLite progress

Preparing real exposures records a run and per-file checkpoints in `data/progress.sqlite3`. The simulated reader and photometry smoke test record checkpoints in `data/simulation/progress.sqlite3`. The smoke test records source detection, ePSF fitting, each injection frame, the report write, and the recovery count. Each invocation appends a new run. Checkpoints commit as they occur, and a run left `running` after its process exits indicates an interruption. The database tracks progress while verified files and reports remain the source for reruns.

`--verify-only` stays write-free by default. To track an offline verification, mount the data read-only and send SQLite output to a separate writable directory.

```sh
mkdir -p outputs/overnight
docker run --rm --network none \
  --mount "type=bind,source=$PWD/data,target=/data,readonly" \
  --mount "type=bind,source=$PWD/outputs/overnight,target=/output" \
  roman-lmc-pilot --verify-only --progress-db /output/progress.sqlite3
```

Inspect the runs and their latest checkpoints with SQLite. Use the simulation database path when reviewing simulated work.

```sh
sqlite3 -header -column outputs/overnight/progress.sqlite3 \
  'SELECT id, job, status, started_at, finished_at FROM runs ORDER BY id DESC LIMIT 10;'
sqlite3 -header -column outputs/overnight/progress.sqlite3 \
  'SELECT run_id, stage, status, recorded_at, details FROM events ORDER BY id DESC LIMIT 10;'
```

## Run the three real exposures

After rebuilding and verifying the three local ASDF files, run native-pixel photometry in Docker with the data read-only. Docker enforces the CPU and memory limits. The script samples container usage at half-second intervals and requests a stop if memory reaches 90% of its cap. On macOS, `caffeinate -i` prevents idle sleep while the command runs.

```sh
mkdir -p outputs/overnight
caffeinate -i docker run --rm --name roman-overnight-real \
  --cpus=1.5 --memory=2g --memory-swap=2g --network none \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  --mount "type=bind,source=$PWD/data,target=/data,readonly" \
  --mount "type=bind,source=$PWD/outputs/overnight,target=/output" \
  --entrypoint python roman-lmc-pilot /app/src/real_photometry.py --fit-mode independent
```

Results go to `outputs/overnight/`, including `SUMMARY.md`, `epoch_photometry.csv`, `candidates.csv`, `run.json`, `resources.csv`, and `progress.sqlite3`. The real pilot measures one shared 512 × 512 patch in the three exposures. A preliminary candidate must have unflagged core pixels, no fit flags, reduced chi-squared below five in each visit, no detected neighbor within nine pixels, and a maximum corrected pairwise score of at least five. The score includes a scatter floor estimated from up to 30 isolated comparison stars with signal-to-noise above ten in each visit, ranked by their worst fit residual relative to flux. [Pilot plan](OVERNIGHT_RUN.md)

On macOS, keep the machine powered and the lid open during unattended runs. To stop an active run, use `docker stop roman-overnight-real`. SQLite retains committed stages.

## Rerun with crowded-field photometry

Keep the independent-fit baseline in `outputs/overnight/`. The crowded-field run fits neighboring sources and a smooth background simultaneously on native pixels. It pools ePSF training stamps across the three visits and uses the same neighbor catalog in each fit. The candidate screen retains the original core DQ, reduced chi-squared, isolation, and significance cuts. An 11 × 11 fitting window can now contain up to 41 masked pixels if the core stays clean. The comparison also reports counts with all 121 pixels valid.

```sh
mkdir -p outputs/crowded-field/shared-scene
docker run --rm --name roman-crowded-field \
  --cpus=1.5 --memory=2g --memory-swap=2g --network none \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  --mount "type=bind,source=$PWD/data,target=/data,readonly" \
  --mount "type=bind,source=$PWD/outputs/crowded-field/shared-scene,target=/output" \
  --entrypoint python roman-lmc-pilot /app/src/real_photometry.py
docker run --rm --cpus=1.5 --memory=2g --memory-swap=2g --network none \
  -e OPENBLAS_NUM_THREADS=1 \
  --mount "type=bind,source=$PWD/outputs/overnight,target=/baseline,readonly" \
  --mount "type=bind,source=$PWD/outputs/crowded-field/shared-scene,target=/output" \
  --entrypoint python roman-lmc-pilot /app/src/compare_photometry.py
```

The December 9 run reduced median matched residual chi-squared from **49.38 to 16.94** overall and from **79.46 to 16.17** for sources with a neighbor within five pixels. The number passing all three epochs’ fit and core-quality cuts rose from **2 to 37**, including **24** with all 121 fitting pixels valid in every visit. The isolation gate left **3**, and none passed the candidate significance threshold. Flux scatter on the same 143 isolated comparison stars went from **4.82% to 5.08%**. The joint fit improved crowded-image residuals, while isolated-star repeatability remained slightly worse. The run used about **866 MiB RAM and one CPU core**. Read the full output in `outputs/crowded-field/shared-scene/COMPARISON.md` and the stage history in that directory’s `progress.sqlite3`.

The intermediate experiments are in `outputs/crowded-field/` (separate PSFs and neighbor catalogs per visit) and `outputs/crowded-field/shared-psf/` (shared PSF with separate neighbor catalogs). To reproduce these options in new output directories, use `--psf-mode per-visit` and `--neighbors per-visit` as appropriate.

## Test and review blended sources

Use the archived `shared-scene` results to reconstruct the 34 sources that passed the fit and detector-quality gates but had a detected neighbor within nine pixels. The script checks the hashes of the three real files and reproduces the archived centroid mapping before running either analysis.

```sh
mkdir -p outputs/crowded-field/blend-review data/simulation/blend-injection
docker run --rm --name roman-blend-review \
  --cpus=1.5 --memory=2g --memory-swap=2g --network none \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  --mount "type=bind,source=$PWD/data,target=/data,readonly" \
  --mount "type=bind,source=$PWD/outputs/crowded-field/shared-scene,target=/previous,readonly" \
  --mount "type=bind,source=$PWD/outputs/crowded-field/blend-review,target=/output" \
  --mount "type=bind,source=$PWD/data/simulation/blend-injection,target=/simulation-output" \
  --entrypoint python roman-lmc-pilot /app/src/blend_review.py
```

The injection test adds a 10% or 30% flare or dip to one visit at a time at each source, for 408 trials. It uses a per-visit empirical PSF with a small centroid offset to render the additional signal. The joint refit uses the shared PSF and includes sources whose wings overlap the native cutout. All trials retain the noise and masks from the real images. The test keeps the recorded pixel variance fixed and adds no shot-noise realization. Recovery requires the correct sign, amplitude error of at most 20%, nearest-neighbor leakage of at most 20%, and a valid flux fit. The separate significance check compares the changed visit to the other two with the archived scatter floor. The injection report and SQLite trial records are under `data/simulation/blend-injection/`.

The real review compares the original pairwise score with a local deblended fit, checks for a coincident change in the nearest neighbor, and checks sensitivity to ±0.08-pixel centroid perturbations. It records three-visit fluxes, uncertainties, and residual statistics in `outputs/crowded-field/blend-review/review.csv`. The same directory contains the review summary, resource samples, and SQLite stage and source records. Injection recovery tests this selected sample under controlled perturbations. It does not establish completeness for closer or more unequal blends across the full field.

The December 9 test recovered all **408** injected amplitudes, with a median amplitude error of **6.6%** and a maximum leakage of **1.6%** into the nearest neighbor. The five-sigma detection check found **0/204** for 10% changes and **157/204** for 30% changes, including **66/102** flares and **91/102** dips. The real review found **0/34** preliminary candidates. The largest production score was **2.01σ** and the largest local-refit score was **2.14σ**.

## Expand to 33 visits across both LMC blocks

The downloader uses the official dataset M visit list to select 15 additional F146 visits from each observing block. It includes each block's endpoints and perturbs interior time slots with a fixed seed before choosing the nearest actual visits. The three original visits remain in the sample. All new files go under `data/lmc-sample/`. The selection is saved before transfer, and the verified manifest includes visit IDs, timestamps, and checksums. Downloads use at most three connections. Validation and publication are serialized, and a rerun reuses verified files.

```sh
mkdir -p outputs/lmc-33 data/lmc-sample
caffeinate -i docker run --rm --name roman-download-30 \
  --cpus=1.5 --memory=2g --memory-swap=2g \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  --mount "type=bind,source=$PWD/data,target=/data" \
  --mount "type=bind,source=$PWD/outputs/lmc-33,target=/output" \
  --entrypoint python roman-lmc-pilot /app/src/expanded_sample.py
caffeinate -i docker run --rm --name roman-lmc-33 \
  --cpus=1.5 --memory=2g --memory-swap=2g --network none \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  --mount "type=bind,source=$PWD/data,target=/data,readonly" \
  --mount "type=bind,source=$PWD/outputs/lmc-33,target=/output" \
  --entrypoint python roman-lmc-pilot /app/src/expanded_photometry.py
```

The fitter maps a common 512 × 512 reference patch to the native pixels of each exposure, accounting for the change in pointing and roll between blocks. It builds one empirical PSF per block and fits a common source and neighbor catalog with a smooth background. Each fit and download is logged in `outputs/lmc-33/progress.sqlite3`. The photometry resource log, `photometry_working_set.csv`, records both total charged memory and the Docker-style working set. Its early stop guard uses the working set so inactive file cache can be reclaimed normally under the same hard 2 GiB cap.

The candidate screen requires at least 22 usable visits, with at least seven in each block. It includes local fit residuals and comparison-star scatter in the errors and allows separate mean fluxes in the two blocks. Preliminary candidates must pass 1% false-discovery-rate control and have at least two 3-sigma excursions around their block means. A close neighbor with a coincident or unchecked excursion sends the source to blend review. The test targets variation within blocks. The irregular cadence and gap affect sensitivity, and the pipeline does not assign periods. Results are saved in `outputs/lmc-33/SUMMARY.md`, `photometry.csv`, `variability.csv`, and `candidates.csv`.

The December 9 screen measured 1,990 sources, of which 416 met the coverage and quality cuts. Source 1272 passed the variability test and was held for blend review because source 1252, 4.45 pixels away, failed the neighbor fit-quality cut. To reproduce its targeted eight-visit refit, repeat the offline Docker command with container name `roman-lmc-followup` and entry point script `/app/src/expanded_followup.py`. The results are `outputs/lmc-33/BLEND_FOLLOWUP.md` and `blend_followup.csv`. The target retained the high-to-low flux change in both blocks while the fitted neighbor barely changed. The neighbor residuals remain too large to clear the original blend veto.

## Validate the 33-visit candidate

Rebuild the image, then use the archived 33-visit data and photometry. The catalog match downloads only the seven public OGLE identification tables and caches their exact bytes with SHA-256 recorded in the match report. Later catalog runs can use `--network none` when all seven tables are cached.

```sh
mkdir -p outputs/lmc-validation data/ogle-lmc data/simulation/cadence-validation
docker run --rm --name roman-ogle-validation \
  --cpus=1.5 --memory=2g --memory-swap=2g -e OPENBLAS_NUM_THREADS=1 \
  --mount "type=bind,source=$PWD/data,target=/data,readonly" \
  --mount "type=bind,source=$PWD/outputs/lmc-33,target=/previous,readonly" \
  --mount "type=bind,source=$PWD/outputs/lmc-validation,target=/output" \
  --mount "type=bind,source=$PWD/data/ogle-lmc,target=/catalogs" \
  --entrypoint python roman-lmc-pilot /app/src/catalog_match.py
docker run --rm --name roman-lmc-validation \
  --cpus=1.5 --memory=2g --memory-swap=2g --network none \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  --mount "type=bind,source=$PWD/data,target=/data,readonly" \
  --mount "type=bind,source=$PWD/outputs/lmc-33,target=/previous,readonly" \
  --mount "type=bind,source=$PWD/outputs/lmc-validation,target=/output" \
  --mount "type=bind,source=$PWD/data/simulation/cadence-validation,target=/simulation" \
  --entrypoint python roman-lmc-pilot /app/src/validate_source.py
```

The validation fits each hypothesis on four of five native-pixel folds and scores its predictions on the unused pixels near both stellar cores, for every visit. It uses the same dates and masks to test synthetic pulsations, eclipses, and flares. Real scores, cross-matches, resource samples, and stage records go to `outputs/lmc-validation/`. Injection results and their SQLite log go to `data/simulation/cadence-validation/`. [Validation results and completion roadmap](VALIDATION_REPORT.md)

Source 1272 was favored over its neighbor in both blocks and remains provisional. Neither source matched an entry within 2 arcseconds in the seven OGLE tables. Among the three eligible blends with no pre-existing flag, the temporal screen attributed 39/48 of the 30% pulsations, 13/48 of the 30% eclipses, and 0/48 of the 30% flares to the injected star.

## Compare a position-dependent PSF

Rebuild the image and reuse the 33 verified exposures and archived centroids. The comparison fits a pooled ePSF and a smoothly varying ePSF from the same training stars in each block. Each of the four local ePSFs is averaged with the pooled model, then blended bilinearly using the star's absolute detector coordinates. Both fits use the same detector pixels, masks, source positions, and neighbor and background models. The residual comparison excludes any star used as a PSF training center in either block. Source IDs 1272 and 1252 are explicitly excluded from PSF training.

```sh
mkdir -p outputs/lmc-spatial-psf
docker run --rm --name roman-lmc-spatial-psf \
  --cpus=1.5 --memory=2g --memory-swap=2g --network none \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  --mount "type=bind,source=$PWD/data,target=/data,readonly" \
  --mount "type=bind,source=$PWD/outputs/lmc-33,target=/previous,readonly" \
  --mount "type=bind,source=$PWD/outputs/lmc-spatial-psf,target=/output" \
  --entrypoint python roman-lmc-pilot /app/src/spatial_psf.py
```

The run writes paired residual summaries, resource samples and SQLite progress to `outputs/lmc-spatial-psf/`. The `pooled/` and `spatial/` subdirectories contain photometry, variability screens, and the four source-attribution models scored on held-out pixels around 1272 and 1252. The archived run remains under `outputs/lmc-33/`. [Position-dependent PSF report](SPATIAL_PSF_REPORT.md)

## Diagnose phase, pointing, and guide jitter with the pooled PSF

Rebuild the image and run against the production pooled archive and the matched pooled control from the spatial-PSF test. The diagnostic leaves each visit out of the regression in turn and checks whether measured pointing, within-pixel star position, or the guide-star jitter widths predict the residuals in the omitted visit. It uses the archived native-pixel fits and reads geometry and guide metadata from the same 33 ASDF files.

```sh
mkdir -p outputs/lmc-pointing
docker run --rm --name roman-lmc-pointing \
  --cpus=1.5 --memory=2g --memory-swap=2g --network none \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  --mount "type=bind,source=$PWD/data,target=/data,readonly" \
  --mount "type=bind,source=$PWD/outputs/lmc-spatial-psf,target=/comparison,readonly" \
  --mount "type=bind,source=$PWD/outputs/lmc-33,target=/production,readonly" \
  --mount "type=bind,source=$PWD/outputs/lmc-pointing,target=/output" \
  --entrypoint python roman-lmc-pilot /app/src/pointing_diagnostics.py
```

Outputs include telemetry by visit, corrected and predicted fluxes for 1272, a JSON report, a resource log, and the SQLite stage history. The pooled image model, quality masks, and original candidate catalog are unchanged by the diagnostic. [Pointing diagnostics report](POINTING_DIAGNOSTICS.md)

## Test source 1272 on unused visits

Rebuild the image, then select and verify six unused WFI09/F146 visits per observing block. The downloader excludes all 33 archived visits and selects by time alone. It pins the 12 IDs in a separate selection file before downloading. The photometry run reads both manifests and rebuilds the pooled PSFs exclusively from the old training visits.

```sh
mkdir -p data/lmc-holdout outputs/lmc-holdout
docker run --rm --name roman-lmc-holdout-download \
  --cpus=1.5 --memory=2g --memory-swap=2g \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  --mount "type=bind,source=$PWD/data,target=/data,readonly" \
  --mount "type=bind,source=$PWD/data/lmc-holdout,target=/data/lmc-holdout" \
  --mount "type=bind,source=$PWD/outputs/lmc-holdout,target=/output" \
  --entrypoint python roman-lmc-pilot /app/src/holdout_sample.py
docker run --rm --name roman-lmc-holdout-fit \
  --cpus=1.5 --memory=2g --memory-swap=2g --network none \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  --mount "type=bind,source=$PWD/data,target=/data,readonly" \
  --mount "type=bind,source=$PWD/outputs/lmc-33,target=/previous,readonly" \
  --mount "type=bind,source=$PWD/outputs/lmc-holdout,target=/output" \
  --entrypoint python roman-lmc-pilot /app/src/holdout_photometry.py
```

The fit reports source 1272 and neighbor 1252, compares four blend hypotheses on held-out pixels, and logs download and fit stages to the same SQLite database. [Unused-visit validation report](HOLDOUT_VALIDATION.md)

## Diagnose the 1272/1252 blend

Rebuild the image, then use the existing 33 discovery exposures and 12 unused-visit exposures. The diagnostic retains the pooled block PSFs, native masks, and archived calibration. It learns local changes to the blend model on the original 33 visits and evaluates them on the 12 other visits.

```sh
mkdir -p outputs/lmc-blend-diagnostics
docker run --rm --name roman-lmc-blend-diagnostics \
  --cpus=1.5 --memory=2g --memory-swap=2g --network none \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  --mount "type=bind,source=$PWD/data,target=/data,readonly" \
  --mount "type=bind,source=$PWD/outputs/lmc-33,target=/previous,readonly" \
  --mount "type=bind,source=$PWD/outputs/lmc-holdout,target=/holdout,readonly" \
  --mount "type=bind,source=$PWD/outputs/lmc-blend-diagnostics,target=/output" \
  --entrypoint python roman-lmc-pilot /app/src/blend_diagnostics.py
```

The run writes diagnostic measurements, the spatial search around 1252, held-out pixel scores, resource samples, and SQLite checkpoints to `outputs/lmc-blend-diagnostics/`. Repeat the Docker command with `--review-only` after the entry point script to check for coincident variability on the saved measurements. [Blend diagnosis](BLEND_DIAGNOSIS.md)

## Compare a disjoint WFI09 patch

Rebuild the image and reuse the 45 verified observations. The comparison fits both patches with the same pooled ePSFs trained on the original discovery patch. It compares the field deblending pass rates and matches pairs across fields by separation and reference brightness before checking native-pixel residuals and injecting synthetic signals.

```sh
mkdir -p outputs/lmc-patch-comparison data/simulation/patch-comparison
docker run --rm --name roman-lmc-patch-comparison \
  --cpus=1.5 --memory=2g --memory-swap=2g --network none \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  --mount "type=bind,source=$PWD/data,target=/data,readonly" \
  --mount "type=bind,source=$PWD/outputs/lmc-patch-comparison,target=/output" \
  --mount "type=bind,source=$PWD/data/simulation/patch-comparison,target=/simulation" \
  --entrypoint python roman-lmc-pilot /app/src/patch_comparison.py
```

The real fit outputs and SQLite log are in `outputs/lmc-patch-comparison/`. The injected measurements and their two SQLite logs stay under `data/simulation/patch-comparison/`. [Patch comparison report](PATCH_COMPARISON.md)

## Compare M13 with the LMC controls

Rebuild the image, then download exactly 12 F146 Level 2 exposures from the November M13 sequence in commissioning program 1055. Use WFI14, whose footprint contains the cluster. The analysis benchmarks M13 against 12 existing November LMC exposures chosen to minimize the differences in elapsed time. Both LMC control patches use those same exposures.

```sh
mkdir -p data/m13-f146 outputs/m13-comparison data/simulation/m13-comparison
docker run --rm --name roman-m13-download \
  --cpus=1.5 --memory=2g --memory-swap=2g \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  --mount "type=bind,source=$PWD/data,target=/data,readonly" \
  --mount "type=bind,source=$PWD/data/m13-f146,target=/data/m13-f146" \
  --mount "type=bind,source=$PWD/outputs/m13-comparison,target=/output" \
  --entrypoint python roman-lmc-pilot /app/src/m13_sample.py --detector WFI14
docker run --rm --name roman-m13-comparison \
  --cpus=1.5 --memory=2g --memory-swap=2g --network none \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  --mount "type=bind,source=$PWD/data,target=/data,readonly" \
  --mount "type=bind,source=$PWD/outputs/m13-comparison,target=/output" \
  --mount "type=bind,source=$PWD/data/simulation/m13-comparison,target=/simulation" \
  --entrypoint python roman-lmc-pilot /app/src/m13_comparison.py
```

The real measurements, exposure selections and main SQLite log are under `outputs/m13-comparison/`. Simulated measurements and their field-specific SQLite logs remain under `data/simulation/m13-comparison/`. [M13 comparison report](M13_COMPARISON.md)

## Diagnose and refit the M13 PSF

Rebuild the image and reuse the same 12 WFI14 exposures, 512 × 512 patch, and blend pairs. The diagnostic compares the original ePSF against a wider pooled profile and two pooled profiles conditioned on an observed stellar-shape indicator. It tests the contribution of registration separately and shares the same injection truth across all variants.

```sh
mkdir -p outputs/m13-focus data/simulation/m13-focus
docker run --rm --name roman-m13-focus \
  --cpus=1.5 --memory=2g --memory-swap=2g --network none \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  --mount "type=bind,source=$PWD/data,target=/data,readonly" \
  --mount "type=bind,source=$PWD/outputs/m13-comparison,target=/previous,readonly" \
  --mount "type=bind,source=$PWD/outputs/m13-focus,target=/output" \
  --mount "type=bind,source=$PWD/data/simulation/m13-focus,target=/simulation" \
  --entrypoint python roman-lmc-pilot /app/src/m13_focus.py
```

The run writes the exposure-level stellar-shape measurements, held-out pixel scores, quality counts, and SQLite progress to `outputs/m13-focus/`. Injection measurements and their SQLite logs are under `data/simulation/m13-focus/`. Repeat the command with `--baseline-ablation` after the script path to test the old fit radius and negative PSF lobes separately. [M13 focus diagnosis](M13_FOCUS.md)

## Compare a less crowded M13 patch

Rebuild the image and reuse the 12 WFI14 exposures. The script selects a disjoint region from a grid using reference-image source counts. It recreates the focus-aware pooled profiles from the original patch and applies the same per-exposure templates to both patches.

```sh
mkdir -p outputs/m13-sparse-patch data/simulation/m13-sparse-patch
docker run --rm --name roman-m13-sparse-patch \
  --cpus=1.5 --memory=2g --memory-swap=2g --network none \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  --mount "type=bind,source=$PWD/data,target=/data,readonly" \
  --mount "type=bind,source=$PWD/outputs/m13-comparison,target=/previous,readonly" \
  --mount "type=bind,source=$PWD/outputs/m13-sparse-patch,target=/output" \
  --mount "type=bind,source=$PWD/data/simulation/m13-sparse-patch,target=/simulation" \
  --entrypoint python roman-lmc-pilot /app/src/m13_sparse_patch.py
```

The real measurements and SQLite log are under `outputs/m13-sparse-patch/`. The simulation measurements and SQLite logs are under `data/simulation/m13-sparse-patch/`. [Less-crowded patch report](M13_SPARSE_PATCH.md)

## Train the focus-aware PSF on the outer M13 patch

Rebuild the image and keep the same outer patch, 12 visits, and 20 matched pairs from the previous run. Train the two pooled profiles and the focus indicator on isolated stars in the outer patch. Apply the local and transferred models with identical registration, masks, background modeling, and calibration.

```sh
mkdir -p outputs/m13-local-psf data/simulation/m13-local-psf
docker run --rm --name roman-m13-local-psf \
  --cpus=1.5 --memory=2g --memory-swap=2g --network none \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  --mount "type=bind,source=$PWD/data,target=/data,readonly" \
  --mount "type=bind,source=$PWD/outputs/m13-comparison,target=/previous,readonly" \
  --mount "type=bind,source=$PWD/outputs/m13-sparse-patch,target=/comparison,readonly" \
  --mount "type=bind,source=$PWD/outputs/m13-local-psf,target=/output" \
  --mount "type=bind,source=$PWD/data/simulation/m13-local-psf,target=/simulation" \
  --entrypoint python roman-lmc-pilot /app/src/m13_local_psf.py
```

The two variants receive the same injected amplitudes and pixel signals. The simulated measurements and SQLite logs are separate from the real pixel scores and fit-quality summary. [Local versus transferred PSF report](M13_LOCAL_PSF.md)

## Search for variables in the outer M13 patch

Rebuild the image, then use the locally trained focus-aware PSF on the same 12 exposures. The search tests constant flux for sources with at least six usable visits and applies a field-wide 1% false-discovery threshold and a repeated-excursion requirement. Native-pixel blend review compares target variability with variability assigned to cataloged or ancillary neighbors.

```sh
mkdir -p outputs/m13-variables
docker run --rm --name roman-m13-variables \
  --cpus=1.5 --memory=2g --memory-swap=2g --network none \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  --mount "type=bind,source=$PWD/data,target=/data,readonly" \
  --mount "type=bind,source=$PWD/outputs/m13-comparison,target=/previous,readonly" \
  --mount "type=bind,source=$PWD/outputs/m13-sparse-patch,target=/comparison,readonly" \
  --mount "type=bind,source=$PWD/outputs/m13-variables,target=/output" \
  --entrypoint python roman-lmc-pilot /app/src/m13_variables.py
```

The output directory contains all measured light curves, the ranked source list, the neighbor review and SQLite history. [M13 variable search report](M13_VARIABLES.md)

## Cross-match published variables in the outer M13 patch

Use the same 12 Roman WFI14/F146 exposures and the saved light curves from the locally trained focus-aware PSF. First fetch the public catalogs. That container only mounts the catalog cache and report directory.

```sh
mkdir -p data/m13-variable-catalogs outputs/m13-known-variables
COPYFILE_DISABLE=1 tar --format ustar --no-xattrs -cf - Dockerfile requirements.txt src/*.py config/pilot-products.json |
  docker build -t roman-lmc-pilot -
docker run --rm --name roman-m13-variable-catalogs \
  --cpus=1.5 --memory=2g --memory-swap=2g \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  --mount "type=bind,source=$PWD/data/m13-variable-catalogs,target=/catalogs" \
  --mount "type=bind,source=$PWD/outputs/m13-known-variables,target=/output" \
  --entrypoint python roman-lmc-pilot /app/src/m13_known_variables.py --fetch
```

Run the footprint and recovery checks offline.

```sh
docker run --rm --name roman-m13-known-variables \
  --cpus=1.5 --memory=2g --memory-swap=2g --network none \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  --mount "type=bind,source=$PWD/data,target=/data,readonly" \
  --mount "type=bind,source=$PWD/data/m13-variable-catalogs,target=/catalogs,readonly" \
  --mount "type=bind,source=$PWD/outputs/m13-sparse-patch,target=/comparison,readonly" \
  --mount "type=bind,source=$PWD/outputs/m13-variables,target=/photometry,readonly" \
  --mount "type=bind,source=$PWD/outputs/m13-known-variables,target=/output" \
  --entrypoint python roman-lmc-pilot /app/src/m13_known_variables.py
```

After the offline run, check class-specific Gaia DR4 table membership for the sources flagged `VARIABLE` inside the patch.

```sh
docker run --rm --name roman-m13-gaia-details \
  --cpus=1.5 --memory=2g --memory-swap=2g \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  --mount "type=bind,source=$PWD/data/m13-variable-catalogs,target=/catalogs" \
  --mount "type=bind,source=$PWD/outputs/m13-known-variables,target=/output" \
  --entrypoint python roman-lmc-pilot /app/src/m13_known_variables.py --fetch-details
```

The report directory contains the catalog footprint table, the light-curve test results and the SQLite run log. [M13 catalog recovery report](M13_KNOWN_VARIABLES.md)

## Test published periods in an M13 WFI14 patch

Reuse the 12 WFI14/F146 images and cached Clement catalog from the cross-match above. The reference footprint is a new 512 × 512 patch at `(1728, 2272)`. On macOS with the repository on an external volume, use a temporary local output directory for live SQLite writes, then copy the completed outputs back.

```sh
COPYFILE_DISABLE=1 tar --format ustar --no-xattrs -cf - Dockerfile requirements.txt src/*.py config/pilot-products.json |
  docker build -t roman-lmc-pilot -
m13_period_stage=$(mktemp -d /private/tmp/roman-m13-period.XXXXXXXX)
mkdir -p outputs/m13-period-recovery
if [ -f outputs/m13-period-recovery/progress.sqlite3 ]; then
  sqlite3 outputs/m13-period-recovery/progress.sqlite3 ".backup '$m13_period_stage/progress.sqlite3'"
fi
docker run --rm --name roman-m13-period-recovery \
  --cpus=1.5 --memory=2g --memory-swap=2g --network none \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  --mount "type=bind,source=$PWD/data,target=/data,readonly" \
  --mount "type=bind,source=$m13_period_stage,target=/output" \
  --entrypoint python roman-lmc-pilot /app/src/m13_period_recovery.py &&
  cp "$m13_period_stage"/* outputs/m13-period-recovery/
```

The outputs include phase-tagged light curves, a recovery report, focus indicators, resource samples, and the SQLite stage log. [Published-period recovery report](M13_PERIOD_RECOVERY.md)

## Inject 1% transits into native M13 pixels

Reuse the 12 WFI14/F146 exposures and prior M13 patch selection. This experiment rebuilds the outer-patch local focus-aware PSF with the transit targets held out. All injected and control measurements are saved under `data/simulation/m13-transits/`. Stage writes on a local volume for SQLite, then copy the verified outputs back.

```sh
COPYFILE_DISABLE=1 tar --format ustar --no-xattrs -cf - Dockerfile requirements.txt src/*.py config/pilot-products.json |
  docker build -t roman-lmc-pilot -
m13_transit_stage=$(mktemp -d /private/tmp/roman-m13-transit.XXXXXXXX)
mkdir -p data/simulation/m13-transits
if [ -f data/simulation/m13-transits/progress.sqlite3 ]; then
  sqlite3 data/simulation/m13-transits/progress.sqlite3 ".backup '$m13_transit_stage/progress.sqlite3'"
fi
docker run --rm --name roman-m13-transit-injection \
  --cpus=1.5 --memory=2g --memory-swap=2g --network none \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  --mount "type=bind,source=$PWD/data,target=/data,readonly" \
  --mount "type=bind,source=$PWD/outputs/m13-comparison,target=/previous,readonly" \
  --mount "type=bind,source=$PWD/outputs/m13-sparse-patch,target=/comparison,readonly" \
  --mount "type=bind,source=$m13_transit_stage,target=/output" \
  --entrypoint python roman-lmc-pilot /app/src/m13_transit_injection.py &&
  cp "$m13_transit_stage"/* data/simulation/m13-transits/
```

The output includes trial-level detections and sampling coverage, paired unmodified controls, a summary report, and SQLite progress. [M13 transit injection benchmark](M13_TRANSIT_INJECTION.md)

### Compare transit depths

Use the same offline run above with `--depths 0.01 0.02 0.05 0.10 0.20` after the script path. Route the copied results to `data/simulation/m13-transit-depths/` and use that directory when seeding the progress database. Each depth reuses the same unmodified controls. The 1% row verifies the earlier run on the same light curves. [Depth sweep results](M13_TRANSIT_INJECTION.md#depth-sweep) · [Agent handoff](AGENT_HANDOFF.md)

## Verify denser M13 archive coverage

The cadence probe keeps the original 12-exposure transit sample intact. It retrieves 12 unused WFI14/F146 Level 2 files from one undithered November visit and checks the original outer-patch footprint in each new file. Download scratch files and live SQLite databases stay under the project's `tmp/` directory. [Archive cadence probe](M13_CADENCE_PROBE.md)

```sh
mkdir -p tmp data/m13-cadence-probe outputs/m13-cadence-probe
export TMPDIR="$PWD/tmp"
COPYFILE_DISABLE=1 tar --format ustar --no-xattrs -cf - \
  Dockerfile requirements.txt src/*.py config/pilot-products.json |
  docker build -t roman-lmc-pilot -
probe_work="$PWD/tmp/m13-cadence-resume"
mkdir -p "$probe_work/download-tmp" "$probe_work/archive"
if [ -f outputs/m13-cadence-probe/progress.sqlite3 ] && [ ! -f "$probe_work/archive/progress.sqlite3" ]; then
  sqlite3 outputs/m13-cadence-probe/progress.sqlite3 ".backup '$probe_work/archive/progress.sqlite3'"
fi
docker run --rm --name roman-m13-cadence-resume \
  --cpus=1.5 --memory=2g --memory-swap=2g \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e TMPDIR=/work/tmp \
  --mount "type=bind,source=$PWD/data,target=/data,readonly" \
  --mount "type=bind,source=$PWD/data/m13-cadence-probe,target=/data/m13-cadence-probe" \
  --mount "type=bind,source=$probe_work/download-tmp,target=/work/tmp" \
  --mount "type=bind,source=$probe_work/archive,target=/output" \
  --entrypoint python roman-lmc-pilot /app/src/m13_cadence_probe.py &&
  cp "$probe_work/archive"/* outputs/m13-cadence-probe/
```

To verify cached products in a separate run, add `--network none` to Docker, omit the writable data submount, and append `--verify-only` after the script path.

### Rerun the 1% transit test with the denser sample

Use the verified footprint inventory to add all 12 probe exposures to the original 12. The paired control uses the original timestamps from the same fit, with the same targets and thresholds. The earlier stand-alone 12-exposure result stays in its original directory.

```sh
probe_work="$PWD/tmp/m13-cadence-resume"
mkdir -p "$probe_work/transits" data/simulation/m13-transits-denser
docker run --rm --name roman-m13-transits-denser \
  --cpus=1.5 --memory=2g --memory-swap=2g --network none \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e TMPDIR=/work/tmp \
  --mount "type=bind,source=$PWD/data,target=/data,readonly" \
  --mount "type=bind,source=$PWD/outputs/m13-comparison,target=/previous,readonly" \
  --mount "type=bind,source=$PWD/outputs/m13-sparse-patch,target=/comparison,readonly" \
  --mount "type=bind,source=$probe_work/archive/archive_probe.json,target=/probe.json,readonly" \
  --mount "type=bind,source=$probe_work/download-tmp,target=/work/tmp" \
  --mount "type=bind,source=$probe_work/transits,target=/output" \
  --entrypoint python roman-lmc-pilot /app/src/m13_transit_injection.py --probe-report /probe.json --depths 0.01 &&
  cp "$probe_work/transits"/* data/simulation/m13-transits-denser/
```

### Add coverage across the other seven M13 visits

The spread sample uses exposures 0012, 0032, 0054, and 0078 from each of the other seven undithered WFI14/F146 visits. It leaves the original 12-exposure manifest and the 24-exposure benchmark intact. [Spread cadence benchmark](M13_CADENCE_SPREAD.md)

```sh
mkdir -p tmp data/m13-cadence-spread outputs/m13-cadence-spread data/simulation/m13-transits-spread
export TMPDIR="$PWD/tmp"
spread_work="$PWD/tmp/m13-cadence-spread"
mkdir -p "$spread_work/staged" "$spread_work/archive" "$spread_work/transits"
COPYFILE_DISABLE=1 tar --format ustar --no-xattrs -cf - \
  Dockerfile requirements.txt src/*.py config/pilot-products.json |
  docker build -t roman-m13-spread -
docker run --rm --name roman-m13-spread-download --cpus=1.5 --memory=2g --memory-swap=2g \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e TMPDIR=/scratch \
  --mount "type=bind,source=$PWD/data,target=/data,readonly" \
  --mount "type=bind,source=$spread_work/staged,target=/data/m13-cadence-spread,readonly" \
  --mount "type=bind,source=$spread_work,target=/scratch" \
  --mount "type=bind,source=$spread_work/archive,target=/output" \
  --entrypoint python roman-m13-spread /app/src/m13_cadence_probe.py --spread --stream |
  tar -xf - -C "$spread_work/staged"
docker run --rm --name roman-m13-spread-verify --cpus=1.5 --memory=2g --memory-swap=2g --network none \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e TMPDIR=/scratch \
  --mount "type=bind,source=$PWD/data,target=/data,readonly" \
  --mount "type=bind,source=$spread_work/staged,target=/data/m13-cadence-spread,readonly" \
  --mount "type=bind,source=$spread_work,target=/scratch" \
  --mount "type=bind,source=$spread_work/archive,target=/output" \
  --entrypoint python roman-m13-spread /app/src/m13_cadence_probe.py --spread --verify-only &&
  mv "$spread_work/staged"/r*_wfi14_f146_cal.asdf data/m13-cadence-spread/ &&
  cp "$spread_work/archive"/{archive_probe.json,progress.sqlite3,resources.csv} outputs/m13-cadence-spread/
```

Run the two cadence selections through the same local fit and report paired noise on controls searchable at both cadences.

```sh
docker run --rm --name roman-m13-transits-spread --cpus=1.5 --memory=2g --memory-swap=2g --network none \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e TMPDIR=/scratch \
  --mount "type=bind,source=$PWD/data,target=/data,readonly" \
  --mount "type=bind,source=$PWD/outputs/m13-comparison,target=/previous,readonly" \
  --mount "type=bind,source=$PWD/outputs/m13-sparse-patch,target=/comparison,readonly" \
  --mount "type=bind,source=$PWD/outputs/m13-cadence-probe/archive_probe.json,target=/probe.json,readonly" \
  --mount "type=bind,source=$PWD/outputs/m13-cadence-spread/archive_probe.json,target=/spread.json,readonly" \
  --mount "type=bind,source=$spread_work,target=/scratch" \
  --mount "type=bind,source=$spread_work/transits,target=/output" \
  --entrypoint python roman-m13-spread /app/src/m13_transit_injection.py \
    --probe-report /probe.json --spread-report /spread.json --depths 0.01 &&
  cp "$spread_work/transits"/* data/simulation/m13-transits-spread/
```

## Compare LMC extraction for 1% transits

The readiness benchmark uses the 24 verified later-block WFI09/F146 exposures in the existing LMC and holdout manifests. It compares local PSF and aperture fluxes on the same isolated target stars, with and without a held-out pointing/background correction. [LMC readiness report](LMC_TRANSIT_READINESS.md)

```sh
mkdir -p tmp/lmc-transit-readiness data/simulation/lmc-transit-readiness
export TMPDIR="$PWD/tmp"
readiness_work="$PWD/tmp/lmc-transit-readiness"
COPYFILE_DISABLE=1 tar --format ustar --no-xattrs -cf - \
  Dockerfile requirements.txt src/*.py config/pilot-products.json |
  docker build -t roman-lmc-transit-readiness -
docker run --rm --name roman-lmc-transit-readiness \
  --cpus=1.5 --memory=2g --memory-swap=2g --network none \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e TMPDIR=/scratch \
  --mount "type=bind,source=$PWD/data,target=/data,readonly" \
  --mount "type=bind,source=$readiness_work,target=/scratch" \
  --mount "type=bind,source=$readiness_work,target=/output" \
  --entrypoint python roman-lmc-transit-readiness /app/src/lmc_transit_readiness.py &&
  cp "$readiness_work"/{lmc_readiness.json,transit_trials.csv,transit_controls.csv,progress.sqlite3,resources.csv} \
    data/simulation/lmc-transit-readiness/
```

### Test the alternate Roman ramp-fit image

Reuse the LMC extraction command above with `--ramp-ablation` after the script path and the output mount set to `$PWD/tmp/lmc-ramp-ablation`. Copy the completed files to `data/simulation/lmc-ramp-ablation/`. The run compares the primary science array and `data + dumo` on the same 24 exposures and targets, holding the centroid, PSF, DQ mask, and input uncertainty image fixed. Each arm is separately normalized on the same ensemble stars. [Calibration and cadence research](LMC_TRANSIT_READINESS.md#ramp-fit-ablation)

### Calculate the cadence sensitivity budget

Run the `transit_cadence_budget.py` entry point offline in the same capped image. Mount `data/simulation/lmc-transit-readiness/` read-only at `/input` and the project's `tmp/roman-transit-cadence-budget/` at `/output`. Copy the completed files to `outputs/roman-transit-cadence-budget/`. The calculation uses the measured LMC control-star scatter as input and reports modeled sensitivity under explicit assumptions.

### Validate centroid correction on the independent LMC patch

Reuse the capped offline extraction command with `--centroid-ablation --patch 1088 512 512` and stage the output under `tmp/lmc-centroid-independent-512/`. If the original footprint has fewer than 50 eligible stars, use `--centroid-ablation --patch 1088 512 1024` and a separate output directory at `tmp/lmc-centroid-independent/`. The fallback is anchored at the same detector coordinates and stays disjoint from the development window. Preserve each attempted stage database separately.

Archive the wider patch results in `data/simulation/lmc-centroid-independent/`. Run `transit_cadence_budget.py` as above with that directory mounted as `/input` and `tmp/lmc-centroid-independent-budget/` as `/output`. For the dataset selection control, run `tess_transit_control.py` offline with `data/tess-transit-control/` mounted read-only as `/control` and `tmp/tess-transit-selection/` as `/output`. Keep all three commands under the same Docker limits. [Independent patch results and dataset decision](LMC_TRANSIT_READINESS.md#independent-patch-and-dataset-decision)

## Benchmark dense Roman cadence for 1% transits

Stage 120 contiguous WFI09/F146 visits from the late LMC block and compare native-pixel extraction, joint neighbor fitting, and common-mode correction in two disjoint detector patches. The offline run measures transit-depth noise and injection recovery with actual and decimated cadence. Follow the linked commands for capped Docker runs, resume, SQLite, and interpretation of the discovery gates. [Dense Roman transit benchmark](ROMAN_DENSE_OVERNIGHT.md)

## Test repeated 1% Roman transits

Filling the three transit windows on the same LMC patch added 261 verified WFI01/F146 exposures. The frozen blind search recovered one of 67 previously covered injections and zero of 20,000 randomly phased injections. Nine of the random trials had three usable events. Zero of six unmodified stars alerted. [Three-window cadence benchmark and commands](ROMAN_REPEATED_TRANSIT_SEARCH.md#fill-the-three-lmc-event-windows)

On the same repeated-event development sample, weighted comparison-star calibration reduced the median formal depth uncertainty from 0.212 to 0.167 percentage points. The weighted 3-pixel aperture gave the lowest empirical scatter. [Repeated-event depth precision](ROMAN_DEPTH_PRECISION.md)

The follow-up used 72 WFI09/F146 exposures and separated stars for aperture response calibration and evaluation. The 3-pixel aperture reduced single-event depth scatter by 17–26% against the 4.25-pixel aperture. None of the 11 evaluable held-out stars reached 0.115 percentage points on both formal and empirical precision. MAST returned zero F146 detector products for Galactic Bulge survey program 1420 at the time of the check. Independent blind recovery and false-alert rates are pending. [Held-out aperture results, survey preflight, and commands](ROMAN_APERTURE_HOLDOUT.md)

## Validate the TESS transit search on independent stars

Use `tess_blind_benchmark.py` to acquire the four-sector cohort, score the 300 held-out injection and unmodified pairs offline, then evaluate the release gate before searching the separate 20-star candidate sample. The report specifies the frozen injection range, vetting rules, and exact Docker commands. [Held-out TESS benchmark](TESS_BLIND_BENCHMARK.md)

The native-cadence follow-up uses `tess_native_transits.py` to fit event depths at two-minute cadence, calibrate the odd/even veto on the earlier sample, and validate the frozen rule on a disjoint 300-star cohort. [Native-cadence TESS validation](TESS_NATIVE_TRANSITS.md)

The alert-vetting follow-up uses `tess_alert_vetting.py` to locate the original five alerts in TESS target-pixel files, calibrate additional vetoes on development stars, and enforce the release gate on a fresh holdout. [Alert audit and independent vetting test](TESS_ALERT_VETTING.md)

The catalog-aware follow-up uses `tess_disposition.py` to match known planet and binary ephemerides, calibrate additional stellar-variability vetoes, and apply the recovery and unresolved-alert gates to another disjoint holdout. [Catalog-aware TESS vetting](TESS_DISPOSITION.md)

Run `tess_candidate_search.py` to search 300 further targets under the released calibration and frozen catalogs. The run archives unresolved signals, known planets, and rejected alerts separately. [Frozen 300-star candidate search](TESS_CANDIDATE_SEARCH_300.md)

The same runner supports a disjoint 1,000-star search with `--per-sector 250 --previous-search tess-candidate-search`. SQLite checkpoints retain per-star results in batches for restart. [Frozen 1,000-star search](TESS_CANDIDATE_SEARCH_1000.md)
