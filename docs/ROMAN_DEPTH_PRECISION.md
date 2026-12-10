# Roman repeated-transit depth precision

10 December 2026

## Development experiment

Use the 359 verified cutouts on the previously examined LMC WFI01 overlap, including 355 science exposures and four qualification exposures. Reuse the 67 archived 1% trials with three observed events across three development stars. The same stars and phase windows were used to design the cadence fill. This sample measures development performance conditional on coverage. [Cadence experiment](ROMAN_REPEATED_TRANSIT_SEARCH.md#verified-cadence-comparison)

Compare the original forced 4.25-pixel aperture and median comparison-star scaling with the same aperture and weighted scaling, a weighted 3-pixel aperture, and a weighted native-pixel PSF fit. Fit and injection PSFs for the experimental extraction use disjoint training stars. Scale the independent injection template to the target flux estimated with the original aperture and vary its center by 0.06 pixels in alternating directions. Subtract a 1% depth times the measured exposure overlap from unflagged native pixels, then rerun each extraction. Use the same event fitter and three-event eligibility rule as the frozen search, with the injection period, epoch, and duration supplied for this diagnostic.

The formal fitted uncertainty is the uncertainty from the joint event-depth fit with the original robust event disagreement correction. The RMS of fitted depths on the paired unmodified light curves is an empirical check on that uncertainty. Repeated phases share observations, so neither diagnostic treats these 67 trials as independent stars. For a nominal 1% depth, the 7.865 score threshold corresponds to 0.127 percentage points of uncertainty. At that uncertainty an ideal unbiased Gaussian estimate with exactly a 1% expected depth reaches the threshold about half the time. Even with perfect coverage and the correct ephemeris, about 0.115 percentage points would be needed for 80% power under that simple model.

## Reproduction

Run from the repository root with the cutouts and paired cadence schedule archived in `data/roman-lmc-cadence/` and `outputs/roman-lmc-cadence/`. The launcher reuses the verified Docker image, bounds it to 1.5 CPU cores, 2 GiB memory with no extra swap, and one numerical thread. All science inputs are read-only.

```bash
bash scripts/run_roman_depth_precision.sh development
bash scripts/run_roman_depth_precision.sh coverage
bash scripts/run_roman_depth_precision.sh archive
sqlite3 -readonly tmp/roman-depth-precision/progress.sqlite3 'PRAGMA integrity_check; SELECT id,job,status FROM runs;'
```

The development and curated coverage checks run offline. The archive stage requests only MAST metadata. Use the live log and resource samples in `tmp/roman-depth-precision/` during work.

## Development results

All four methods retained all 67 repeated-event trials. Percentages in the table are flux depth or percentage points of flux depth.

| Method | Median fitted uncertainty | Unmodified depth RMS | Median response to the 1% input | Fits at or below 0.127 pp |
| --- | ---: | ---: | ---: | ---: |
| 4.25 px aperture, median ensemble | 0.212 pp | 0.387 pp | 0.864% | 2/67 |
| 4.25 px aperture, weighted ensemble | 0.167 pp | 0.374 pp | 0.859% | 4/67 |
| 3 px aperture, weighted ensemble | 0.204 pp | 0.180 pp | 0.882% | 19/67 |
| Native PSF, weighted ensemble | 0.210 pp | 0.485 pp | 0.983% | 16/67 |

The weighted 4.25-pixel aperture reduced median formal uncertainty by 21%. Dividing its median fitted uncertainty by its median depth response gives about 0.195 pp on the intrinsic-depth scale. The weighted 3-pixel aperture halved the empirical RMS relative to the original estimator. Its 19 qualifying fitted uncertainties all came from star 21. Even there, unmodified depth RMS was 0.133 pp and the median injection response was 0.880%. No method reproducibly reached the target across these stars. The PSF fit preserved the most depth in aggregate and produced the highest unmodified scatter. The most promising development arm for controlling that scatter was the smaller weighted aperture. The aperture response requires further calibration before freezing a new extraction for validation.

## Independent-field coverage

Screen nominal detector footprints on the Galactic Bulge commissioning, ecliptic, M13, Kepler and NGC 6811, Euclid Deep Field North, and standard-star schedules. Use the frozen signal distribution and both event shoulders. Multi-exposure visit timing in the nominal screen uses 66, 90, and 116 seconds between exposures. This is a coarse screen, with actual detector products used where available. None of the screened footprints provided better coverage than the LMC clock, which supports 86 of 65,536 draws before quality cuts. [STScI commissioning visit lists](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets)

MAST returned 54 new WFI01 F146 commissioning rows starting December 2 across four calibration programs. For program 1043 the all-detector query found 144 products over eight distinct exposures. Four have an archive footprint enclosing the archived Kepler patch. Across 65,536 draws, the exact visit clock gave zero three-event trials both on the verified 79 science exposures and with those four recent exposures added. Even assigning all eight new exposures to the same patch yielded zero. Newer F146 timing and footprints were checked before requesting pixels.

The program 1420 query returned zero WFI01 F146 rows. STScI lists February 12 to April 24, 2027 as the first planned high-cadence Galactic Bulge season. A field with adequately sampled repeated events is still needed to test blind recovery and independent control-star false alerts. [STScI observing schedule](https://roman-docs.stsci.edu/roman-community-defined-surveys/roman-observations-in-the-first-two-years-of-science-operations)

The per-trial depths, footprint screen, archive query results, resource samples and SQLite log are stored in `outputs/roman-depth-precision/`.

The [held-out aperture response test](ROMAN_APERTURE_HOLDOUT.md) measured transfer to additional LMC stars and checked the planned Galactic Bulge field for independent validation.
