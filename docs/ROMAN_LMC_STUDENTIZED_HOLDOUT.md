# Frozen studentized Roman WFI09 holdout

11 December 2026

## Search and cohort freeze

This test applies the [studentized 1% transit search](ROMAN_LMC_TRANSIT_ERROR_CALIBRATION.md) to fresh stars in Roman Dataset M. The blind threshold is 4.2491883769 and the known-ephemeris threshold is 2.1944520190. Both come from the 26-star development calibration in run `20261211T043617Z`. The holdout contributes no threshold fit. The search uses Level 2 relative aperture errors, a first-difference MAD scale, a 2.5–7 hour period grid, and a minimum of three sampled transits. It preserves the original period and event-mask matching rules, and injects into the measured light curves.

The cohort comes from one locally verified full WFI09/F146 discovery image, visit `0101802001001001001`, outside the 438-visit test. The selection uses an upper bound on propagated discovery aperture error, a 12% limit on detected neighbor flux within 12 pixels, a saturation check, and a six-arcsecond exclusion around previous calibration and test stars. The 0.55% error cut produced 255 candidates, so the ceiling was set to 0.8% before acquisition. It yielded 496 candidates. The freeze chose the shortest detector-row interval containing 380 fully covered candidates and ranked them by discovery error. The first 300 that pass saturation and visit coverage are scored. The search does not screen on light-curve RMS, variability, or injection recovery.

The stored WCS shows complete 33 × 33 cutout coverage for all 496 candidates across the same 438 visits. The chosen interval extends from detector row 1049.6 to 3981.9 in the discovery image. Before masking individual bad visits, 99,837 of 121,600 trial schedules satisfy the three-event criterion across the frozen primary and reserve list. The observation span is 21.14 hours, and the raw cutouts require at most 2.03 GiB of pixel data. Nothing from the archive is downloaded until that coverage and disk preflight completes.

Acquisition verifies ASDF range responses against cached object sizes and ETags, and verifies each saved native science, ERR, and DQ array. The decoder was compared to the full discovery image for all 380 planned stamp bounds. The offline analysis propagates the Level 2 error through a neighbor-subtracted three-pixel aperture and uses the prior reference stamps for pointing registration. It applies no frame-gain correction.

All 438 cutout packs verified. One visit needed a retry after the first pass. The successful range receipts account for 31.19 GiB of transfer, while the compressed native stamps occupy 0.865 GiB. The difference comes from the ASDF row chunks needed to decode the requested pixels. Peak acquisition working set was 828 MiB, with 1.63 GiB total container memory including file cache.

## Results

The frozen search evaluated **300 fresh stars**. Four reserves entered the cohort after two targets showed saturation and two lacked enough usable measurements. The tested stars had 193 to 415 usable visits, with a median of 392. Their discovery aperture errors were 0.234% to 0.682%. The three-event requirement retained 78,450 of 96,000 injections (81.7%).

| Metric | Result |
| --- | ---: |
| Blind 1% recovery on covered trials | 44,753 / 78,450 (57.0%) |
| Blind 1% recovery on all trials | 44,753 / 96,000 (46.6%) |
| Recovery at known ephemeris on covered trials | 67,914 / 78,450 (86.6%) |
| Raw alerts on unmodified curves | 10 / 300 (3.33%) |
| One-sided 95% upper bound on the raw alert rate, assuming independent stars | 5.59% |

The 95% interval from resampling whole stars was 53.2–60.8% for covered blind recovery. Phase injections on each star reused its light curve. The stars also shared detector visits, so the interval and alert upper bound do not account for field-wide correlations. The ten raw alerts have no astrophysical dispositions in this benchmark.

| Registration reference patch | Stars | Median studentized visit error | Covered blind recovery | Raw alerts |
| --- | ---: | ---: | ---: | ---: |
| WFI09 development | 156 | 1.18% | 21,299 / 40,814 (52.2%) | 6 |
| WFI09 fresh | 116 | 0.80% | 23,454 / 30,385 (77.2%) | 4 |
| WFI09 holdout | 28 | 3.82% | 0 / 7,251 (0.0%) | 0 |

The new cohort did not reproduce the 82.3% covered recovery from the eight stars selected for low measured scatter. The blind sensitivity varied strongly across the three registration groups despite the same observing schedule. Median exact-ephemeris depth uncertainty was 0.188 percentage points across the 300 stars. The survey-wide 80% recovery and below-1% raw alert gates both failed.

## Reproduction

```bash
bash scripts/run_roman_lmc_holdout.sh plan 20261211T044638Z
bash scripts/run_roman_lmc_holdout.sh acquire 20261211T044638Z
bash scripts/run_roman_lmc_holdout.sh analyze 20261211T044638Z
```

The stages must finish in order. For a new run, use a new ID in all three commands. Each stage uses the same pinned Docker image, 1.5 CPU cores, 2 GiB RAM and RAM-plus-swap, and one numerical thread. Networking is enabled for the acquisition container only. Staged files and the live SQLite ledger are under `tmp/roman-lmc-holdout/`. The checksum manifest, measurements, and SQLite snapshot are under `outputs/roman-lmc-holdout/`.

Run `20261211T044638Z` finished all three stages. Its 15 archived artifacts passed SHA-256 readback and `PRAGMA integrity_check` returned `ok`. The per-source results, including the ten unmodified alerts, are in `holdout_transit_trials.csv`. The planned and realized cohort decisions are in `holdout_freeze.json` and `holdout_cohort.csv`.
