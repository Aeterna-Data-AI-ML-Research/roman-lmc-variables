# Roman aperture response on held-out development stars

10 December 2026

This test uses the previously archived 72 WFI09/F146 cutouts from the `precision_fresh` patch. They cover about 149 minutes in a single LMC observing block. It measures whether aperture depth precision transfers to additional stars. The independent-field test requires three usable transits at 0.8–1.5-day periods and uses a separate Roman field. [Earlier repeated-depth development test](ROMAN_DEPTH_PRECISION.md)

## Protocol

Select isolated stars by reference-image brightness and randomly split adjacent brightness ranks between response calibration and evaluation. Training stars for the extraction ePSF and the injection template are disjoint. Both differ from the separate comparison stars used for weighted differential photometry. The first 36 visits set the comparison-star weights and build the profiles. The two apertures use fixed native detector coordinates and the same DQ rule. The template uses a 0.06-pixel alternating centroid perturbation and is scaled from the source flux inferred by the original 4.25-pixel aperture. The effective calibration includes uncertainty in that source flux estimate.

Inject a 1% single event into unflagged native pixels at five centers per star for each of 30, 45, and 60 minutes. A trial needs two usable baseline points on each side and exposure-weighted sampling of at least 65% of its expected in-transit cadence. Fit both the injected and the original curves using the supplied timing and a linear baseline. Compare radii on identical star–event pairs. For each duration and radius, divide the holdout depth and formal error by the median injected-minus-original response measured on calibration stars. Use the median of per-star summaries, so stars with more valid window placements have the same weight as other stars. Fitted depths on the unmodified light curves measure empirical scatter. Different event centers on the same star share visits.

Use 0.115 percentage points as the engineering depth-uncertainty target. It corresponds to about 80% power for a 1% dip if the estimator is unbiased and Gaussian, the ephemeris is supplied, and the frozen threshold is the only cut. Blind recovery and the false-alert rate require the independent repeated-event test.

## Reproduction

```bash
bash scripts/run_roman_aperture_holdout.sh holdout
bash scripts/run_roman_aperture_holdout.sh archive
bash scripts/run_roman_aperture_holdout.sh validation
sqlite3 -readonly tmp/roman-aperture-holdout/progress.sqlite3 'PRAGMA integrity_check; SELECT id,job,status FROM runs;'
```

The launcher reuses the existing Docker image and the 1.5 CPU, 2 GiB memory, 2 GiB memory-plus-swap and one numerical thread limits. The first and third stages run offline with read-only inputs. The archive stage queries metadata only. The report, measurements and SQLite checkpoints go under `outputs/roman-aperture-holdout/`.

## Held-out results

The split selected 15 response-calibration stars and 14 held-out stars. Eleven held-out stars contributed paired trials at each duration. The available trials passed both apertures' coverage rules at the same rates.

| Duration | Usable held-out trials | 3 px formal error | 4.25 px formal error | 3 px empirical RMS | 4.25 px empirical RMS |
| --- | ---: | ---: | ---: | ---: | ---: |
| 30 minutes | 48/70 | 0.636 pp | 0.612 pp | 0.654 pp | 0.853 pp |
| 45 minutes | 51/70 | 0.541 pp | 0.525 pp | 1.054 pp | 1.270 pp |
| 60 minutes | 50/70 | 0.506 pp | 0.494 pp | 0.650 pp | 0.879 pp |

The 3-pixel aperture reduced empirical RMS by 17–26% across the measured durations. With the response correction fixed using separate stars, a 1% injection gave median measured depth changes of 1.009–1.042% for the 3-pixel aperture and 1.003–1.025% for the 4.25-pixel aperture. Zero of 11 evaluated stars at each duration reached 0.115 percentage points on both formal and empirical precision. The best median empirical result of 0.650 pp would require about 32 equally precise independent events to average to 0.115 pp under ideal square-root scaling. That forecast uses the observed two-minute cadence and assumes independent errors. The 149-minute sequence can measure only single events in the frozen period range. The smaller aperture merits further development, with no promotion of a new extraction based on this run.

## Independent-field preflight

The MAST check queried F146 detector metadata across all detectors. It returned 100 rows for the program 1054 commissioning control at the query cap and zero for survey program 1420. No survey pixels were downloaded. STScI plans the first high-cadence season for February 12 through April 24, 2027, subject to scheduling changes. [STScI observing schedule](https://roman-docs.stsci.edu/roman-community-defined-surveys/roman-observations-in-the-first-two-years-of-science-operations)

For acquisition planning, 65,536 draws from the frozen period and duration distribution were placed on a regular 12.1-minute clock. With 20% independently selected visit loss, modeled three-event coverage was 52.4% after three days, 93.5% after five days, and 98.3% after seven days. For 30–60 minute events the corresponding coverage was 43.6%, 87.0%, and 96.5%. Real visit gaps, detector footprints, and data-quality masks determine actual coverage. [STScI planned F146 cadence](https://roman-docs.stsci.edu/roman-community-defined-surveys/galactic-bulge-time-domain-survey)

The validation preflight verified the search and calibration hashes and retained the existing threshold and release gates. The minimum independent control sample is 299 if zero alerts occur. The observed survey clock, 1% native-pixel recovery, and independent false-alert rate remain pending until eligible products are available.
