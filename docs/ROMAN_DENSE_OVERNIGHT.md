# Dense Roman transit benchmark

The commissioning benchmark tests whether near-two-minute sampling improves Roman’s sensitivity to 1% transits. The earlier LMC benchmark recovered zero 1% blind injections on 861 evaluable trials in the independent patch. Its sparse schedule could not establish the noise over a continuously observed transit. [Earlier LMC measurements](LMC_TRANSIT_READINESS.md#independent-patch-and-dataset-decision)

## Data and validation

- Program 1018, CAR-166.1, dataset M, late LMC block, detector WFI09, filter F146, Level 2 `ImageModel` products. The official visit list selects 120 consecutive visits from `0101802001001001058` through `0101802001001001183` on 2026-11-30 UTC. The selection minimizes the largest inter-visit gap to the second and breaks ties by proximity to the late-block midpoint. It spans 4.098 hours, with a 116.798-second median cadence and a 246.703-second maximum gap. [STScI dataset M and visit index](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/high-cadence-time-series-datasets)
- Each staged product contains native `data`, `err`, and `dq`, the original WCS, detector-coordinate bounds, exposure time, and archive provenance. The final manifest records SHA-256 for the original product and retained two-patch cutout. The archive acquisition keeps previously downloaded products read-only and discards temporary new full frames after validating and retaining their cutouts.
- The two 1,024-pixel windows have reference-detector origins `(224, 2304)` for development and `(1088, 512)` for holdout. The flux fitting excludes all flagged DQ pixels. Within each patch, training stars for extraction and injection PSFs, throughput stars, noise calibration stars, and science validation targets are disjoint. Targets include both isolated and blended stars. The final ePSFs combine vetted native detector samples in a four-times oversampled grid, using a median within each subpixel bin. The source photometry evaluates the resulting model at each exposure’s original pixel centers.
- The comparison tests a transferred pooled effective PSF, a local effective PSF, a local simultaneous neighbor fit, and that joint fit with a leave-one-epoch-out pointing, background, and throughput correction. It also evaluates every sixth frame from the direct extractions as a controlled lower-cadence comparison. The preferred method is selected on the development patch before evaluation on the holdout.
- Fixed 0.5-, 1-, and 2-hour event windows measure depth scatter directly against bracketing baselines. Actual exposure lengths set the fractional overlap at ingress and egress. The test propagates native pixel stamps from the independent injection PSF through the fixed weighted photometry operator. This is equivalent to perturbing the stamp and refitting at fixed centroids, weights, neighbor profiles, and masks. It treats those inputs and the ensemble reference as fixed and preserves the noise already present in the real data.
- The blind 4.4-sigma single-event search scores 1%, 2%, 5%, 10%, and 20% dips. Report recovered trials over both scheduled and coverage-eligible trials. Unmodified control stars are counted once per photometry method and cadence. Trial phases on the same star and adjacent windows share information, so trial totals do not represent independent stars.

## Verification before the full sequence

The first offline check read the real Level 2 cutouts through their WCS, trained two independent native-pixel PSFs, and extracted 111 of 116 and 87 of 116 development targets and calibration stars in the first two frames. Subtracting a known stamp directly from a real frame matched the fixed-fit response to numerical precision. The median injection throughput in that initial check was 0.583, which motivated tracking throughput in the full comparison. A clean synthetic scoring check recovered 89 of 90 1% events.

The iterative ePSF builder subsequently failed to normalize on the holdout patch. Replacing it with the subpixel-bin median let the offline workflow complete on both patches across the first 12 exposures. The holdout training used 70 extraction and 60 injection stamps. The transferred PSF had median injection throughput of 0.771 for isolated targets and 0.728 for blends. Joint local fitting gave 0.796 and 0.761, respectively. The preview only spanned 21.8 minutes, so it verified the workflow and response without scoring transit recovery. Peak preview working memory was 389 MiB, and its SQLite database passed integrity checking. The preview artifacts are in `outputs/roman-dense-overnight/preview-12/`.

## Discovery gates

| Gate | Requirement |
| --- | --- |
| Recovery | At least 80% held-out blind recovery for the frozen 1% injection population, including the scheduled trials lost to coverage. |
| False alerts | One-sided 95% upper confidence bound below 1% on independent controls. With zero alerts this needs at least 299 independent controls. The two commissioning patches cannot certify this bound. |
| Repeated transits | Verify recovery and false alerts with repeated events on an independently observed field, over the frozen 0.8–5 day period range. Three transits at the shortest period require at least 38.4 hours even at favorable phase. The 4.10-hour commissioning slice can measure single-event sensitivity. |

The report projects the number of complete independent events using the measured depth scatter and the frozen threshold. This projection should be retested with real repeated events and the target survey’s exposure times, data quality, and cadence. The planned Galactic Bulge Time Domain Survey has approximately 12-minute sampling during high-cadence seasons, so the six-frame decimation provides an initial stress test. [Galactic Bulge Time Domain Survey](https://roman-docs.stsci.edu/roman-community-defined-surveys/galactic-bulge-time-domain-survey)

### Coverage across both public LMC blocks

An offline check used the timestamps of 794 visits across both commissioning blocks, excluding the one early-block visit that moved to a different field. It tested 4,096 uniformly spaced phases per period using the same in-event and bracketing-coverage rules as the pixel benchmark. Each visit counted as usable, so these estimates ignore detector masks and assume a common footprint. The survey grid covered 0.8, 0.9, 1, 1.5, 2, 3, and 5 days, with a second grid from 0.8 to 0.9 days in 0.001-day steps because only that range can fit two events in the late block.

| Duration | Largest phase fraction with three sampled events on the test grid |
| --- | ---: |
| 30 minutes | 3.61% at a period of 0.806 days |
| 1 hour | 0.76% |
| 2 hours | 0% |

At a period of 1 day, only 4.49% of phases had even two sampled two-hour events. Downloading the entire commissioning set would leave this coverage limitation in place. The calculation and successful SQLite run are archived in `outputs/roman-dense-overnight/commissioning_repeated_coverage.json` and `outputs/roman-dense-overnight/coverage.sqlite3`.

## Reproduce and monitor

Run these commands from `/Volumes/pics/kaggle/roman`. Existing `data/lmc-sample` and `data/lmc-holdout` manifests and products provide the reference WCS and reference catalog image. Use `bash` and the existing Docker Desktop context on macOS.

```bash
set -euo pipefail
work="$PWD/tmp/roman-dense-overnight"
frames="$PWD/data/roman-dense-lmc"
mkdir -p "$work/acquisition" "$frames"
COPYFILE_DISABLE=1 tar --no-xattrs --no-mac-metadata --exclude='._*' \
  --exclude='__pycache__' -cf - Dockerfile requirements.txt .dockerignore src config |
  docker build -t roman-dense-analysis -

docker run -d --name roman-dense-acquisition-v2 --restart on-failure:2 \
  --cpus 1.5 --memory 2g --memory-swap 2g \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e TMPDIR=/scratch \
  --mount "type=bind,source=$PWD/data,target=/archive,readonly" \
  --mount "type=bind,source=$frames,target=/data" \
  --mount "type=bind,source=$work/acquisition,target=/scratch" \
  --entrypoint python roman-dense-analysis /app/src/roman_dense_cutouts.py

python3 - <<'PY'
from pathlib import Path
from subprocess import DEVNULL, Popen
root = Path.cwd()
work = root / 'tmp/roman-dense-overnight'
with (work / 'supervisor.log').open('ab', buffering=0) as log:
    process = Popen(['/usr/bin/caffeinate', '-i', '/bin/bash',
                     str(root / 'scripts/run_roman_dense_analysis.sh'),
                     'roman-dense-acquisition-v2'], cwd=root, stdin=DEVNULL,
                    stdout=log, stderr=log, start_new_session=True)
(work / 'supervisor.pid').write_text(f'{process.pid}\n')
PY
```

The supervisor starts offline Docker analysis automatically after acquisition exits successfully and publishes the manifest. It checks both SQLite databases and archives successful stage histories, resource logs, the visit selection, per-trial CSVs, and `roman_dense_readiness.json` under `outputs/roman-dense-overnight/`. Analysis mounts all science inputs read-only and uses `--network none` with the same Docker limits. Live SQLite writes and temporary files stay in the project-owned `tmp` directory.

```bash
docker logs --tail 12 roman-dense-acquisition-v2
sqlite3 -readonly tmp/roman-dense-overnight/acquisition/acquisition.sqlite3 \
  "select stage, status, count(*) from events where run_id=(select max(id) from runs) group by 1,2;"
tail -n 12 tmp/roman-dense-overnight/supervisor.log
```

Run the timestamp-only calculation with the same image and limits, `--network none`, the saved `visits_M.csv` mounted read-only at `/visits_M.csv`, and a separate project scratch directory mounted at `/output`. Pass `--coverage-only --visit-index /visits_M.csv` after `/app/src/roman_dense_photometry.py`.

For a failed archive retrieval, inspect the newest SQLite run and `docker logs`. Use `docker start` for an existing acquisition container if its image already contains the correction. If the code changed, build the updated image and start a fresh container with a different name and the same mounts. Pass that name to the supervisor. Acquisition reuses completed cutouts and preserves earlier run records. For analysis alone after a verified acquisition, run `bash scripts/run_roman_dense_analysis.sh` with the completed container name from the repo root. Keep the computer awake and connected during the run.

On December 10, 2026, acquisition resumed after the earlier container exhausted its retries on visit `0101802001001001103`. The downloader now checksums and reads each download through the same open scratch-file handle. The first retry reached ASDF serialization, which rejected the temporary-file wrapper. The `roman-dense-acquisition-v4` retry passes a supported file object to ASDF and publishes the cutout atomically. A fresh offline container verified the test cutout and its checksum. The science selection and output directories stayed the same.

The corrected retry verified visit `0101802001001001103` and progressed to 45 of 120 visits in SQLite. The saved cutout for that visit matched the recorded SHA-256 independently on the host.

Acquisition later completed all 120 visits and passed SQLite integrity checks. An offline `--preview 104` run began while the final downloads continued, with a separate scratch output directory at `tmp/roman-dense-overnight/preview-104/`. When using this workflow, pass the preview container name as the supervisor’s second argument so the full analysis starts after acquisition succeeds and the preview exits. Both analyses use the original Docker limits and read-only science mounts.

The 104-visit preview selected joint local photometry with common-mode correction on the development patch. Its independent patch recovered zero of 148 evaluable 1% injections out of 720 scheduled. It recovered 1, 48, 135, and 147 of 148 evaluable dips at 2%, 5%, 10%, and 20%. No unmodified light curve triggered among 25 searched controls, giving a one-sided 95% upper alert-rate bound of 11.29%. The preview archive is `outputs/roman-dense-overnight/preview-104/`.

### Verified 120-visit results

The offline run verified all 120 cutout hashes against the manifest, processed both patches, and completed at 11:09 on December 10, 2026 Israel time. The development patch selected local joint PSF photometry for the held-out evaluation. There were 864 scheduled trials at each depth and 206 passed the coverage rule. The same 35 unmodified control stars were searched once, yielding one alert and a one-sided 95% upper bound of 12.85%. The repeat-coverage, 1% sensitivity, and false-alert gates all failed.

| Injected depth | Recovered | Of 206 evaluable | Of 864 scheduled |
| --- | ---: | ---: | ---: |
| 1% | 1 | 0.49% | 0.12% |
| 2% | 34 | 16.5% | 3.94% |
| 5% | 146 | 70.9% | 16.9% |
| 10% | 196 | 95.1% | 22.7% |
| 20% | 206 | 100% | 23.8% |

Coverage was 170 of 216 scheduled trials for isolated stars and 36 of 648 for blends. The main comparison on isolated stars reduced median one-hour depth scatter from 1.22% with the transferred pooled PSF to 0.59% with local joint fitting. Decimating the joint-fit light curves to 11.91 minutes raised the scatter to 1.69%. Common-mode correction recovered five 1% trials on the same holdout, with zero control alerts. Treat that arm as exploratory since the development patch selected the uncorrected joint fit.

Acquisition and analysis databases passed integrity checks. The analysis peaked at 349 MiB working memory and 0.97 CPU cores. The full report, per-trial tables, and SQLite logs are in `outputs/roman-dense-overnight/`.

## Prepare a repeated-transit search for the Bulge survey

The follow-up includes a blind joint search on simulated seasons and real cadence-matched reference controls. [Repeated-transit search benchmark](ROMAN_REPEATED_TRANSIT_SEARCH.md)

Use the 120-visit LMC dataset to validate photometry, injection response, and coverage accounting. Use the Galactic Bulge survey for a periodic search once an independent light-curve sample contains repeated events. The planned high-cadence season includes about 70.5 days of F146 observations with nominal visits every 12.1 minutes. Retrieve the actual timestamps and exposure quality to simulate the survey window before evaluating recovery. [STScI survey implementation](https://roman-docs.stsci.edu/roman-community-defined-surveys/galactic-bulge-time-domain-survey)

1. Build a weighted phase-folded search that combines event statistics at a common period and epoch. Fit time-integrated transit shapes and jointly marginalize the local baseline. Allow undersampled events to contribute to the combined statistic without requiring each one to trigger independently. Use time shifts or block-resampled controls to calibrate the false-alert threshold after the period and duration search. [Wilson et al. transit detection model](https://arxiv.org/html/2305.16204v2)
2. Start the first survey release on low-crowding stars selected by out-of-transit precision and dilution. Compare the custom extraction with unaveraged MSOS light curves when available. For blends, log which DQ flags, neighbor fits, and missing baselines remove each epoch. Test new masks and fit rules on development stars, then evaluate magnitude- and crowding-stratified injections on independent fields. Keep failed-coverage trials in the completeness denominator. [MSOS photometry catalogs](https://roman-docs.ipac.caltech.edu/data-handbook/roman-wfi-data-pipelines/galactic-bulge-survey-pipelines/msos-photometry-pipelines) · [WFI calibration issues](https://roman-docs.stsci.edu/roman-news-hub/known-issues/known-issues-for-wfi-exposure-level-data-products)
3. Freeze the candidate search before opening the independent field. Require at least 80% blind recovery for the declared 1% search population and a one-sided 95% false-alert bound below 1%. Verify known transiting systems that overlap the survey footprint. Use cataloged binaries, difference-stamp centroid localization, odd/even depths, and secondary eclipses as rejection controls. Use independent color or follow-up photometry to validate a new candidate when feasible. [OGLE Bulge comparison sample](https://arxiv.org/abs/2311.07647) · [Crowded-field false-positive discrimination](https://arxiv.org/abs/2306.10210)

The `transit_cadence_budget.py --dense` mode consumes the frozen benchmark JSON and trial CSVs. It computes idealized seasonal phase coverage and projects repeats from each star’s median measured 1% signal-to-noise gain, using an 8-sigma planning scenario and independent or weakly correlated errors. This is a fixed-ephemeris projection conditional on stars with evaluable windows. It does not establish a blind threshold, estimate a Galactic Bulge yield, or validate actual repeated transits.

At 11.91-minute decimated cadence, the median projected requirement among 11 isolated stars was 390 complete one-hour events for 80% power under independent Gaussian event noise. The corresponding native-cadence estimate was 55 events. A gap-free 70.5-day season can cover about 35 repeats for a two-day period. Holding the event model and threshold fixed, reaching the median projection in those 35 events needs about 3.3 times the measured median per-event signal-to-noise at decimated cadence. None of the 11 stars reached the one-hour sensitivity target at 70 repeats in the independent-noise scenario. The calculation is local to the tested LMC sample. The results are archived in `outputs/roman-dense-overnight/survey-projection/`.

The ideal survey window admitted a median of zero 30-minute events under the commissioning rule. For a two-day period, the wider baseline and two-sample minimum admitted a median of 35 events per season. For a five-day period it admitted a median of 14. These are cadence calculations with no gaps or pixel losses.

The exploratory `roman_dense_photometry.py --survey-window-ablation` mode compares the original rule with a wider out-of-transit baseline and a two-sample in-transit minimum. Both searches use the same 20 decimated exposures, fitted photometry, injection positions, and threshold. This tests whether the proposed scheduling gain survives the real masks and noise. Reusing the existing holdout for this diagnostic means a candidate-release comparison still needs an independent field.

On 672 scheduled trials per depth, the wider rule raised evaluable coverage from 91 to 184, including 64 additional 30-minute trials, and increased searched controls from 22 to 29. Neither arm recovered a 1% dip or raised an unmodified alert. Across the 91 trials shared by both arms, 10% recovery fell from 56 to 42 with the wider rule. Across all scheduled trials, 10% recovery rose from 56 to 71 because the new rule evaluated additional phases. Keep the original rule as the commissioning reference. For the survey, test a periodic likelihood that accounts for uncertainty in the out-of-transit baseline and weights each event by its information. The exploratory output and verified SQLite stages are in `outputs/roman-dense-overnight/survey-window-ablation/`.

After rebuilding the image and archiving the 120-visit benchmark, run both follow-ups from the repository root.

```bash
work="$PWD/tmp/roman-dense-overnight"
mkdir -p "$work/survey-budget-final" "$work/survey-window-ablation"
limits=(--network none --cpus 1.5 --memory 2g --memory-swap 2g
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e TMPDIR=/output)
docker run --rm "${limits[@]}" \
  --mount "type=bind,source=$PWD/outputs/roman-dense-overnight,target=/input,readonly" \
  --mount "type=bind,source=$work/survey-budget-final,target=/output" \
  --entrypoint python roman-dense-analysis /app/src/transit_cadence_budget.py --dense
docker run --rm "${limits[@]}" \
  --mount "type=bind,source=$PWD/data,target=/archive,readonly" \
  --mount "type=bind,source=$PWD/data/roman-dense-lmc,target=/data,readonly" \
  --mount "type=bind,source=$work/survey-window-ablation,target=/output" \
  --entrypoint python roman-dense-analysis /app/src/roman_dense_photometry.py --survey-window-ablation
```
