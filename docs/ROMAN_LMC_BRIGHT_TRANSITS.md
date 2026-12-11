# Bright-star transit sensitivity in 438 Roman visits

11 December 2026

## Precision screen

This run uses the 438 verified late-block WFI09/F146 Level 2 visits in the Dataset M micro-stamp archive. It checks the ASDF header and native-pixel stamp checksum for each visit. The cached footprints cover 26 target and reference positions across three patches. The screen applies to the stars that fit inside those native stamps.

Candidate brightness is in the upper third of eligible discovery detections in each patch. Detected neighbors within 12 pixels contribute at most 12% of the target's discovery flux. Stars must pass the archived discovery eligibility and saturation checks, and no visit may have a saturation flag within three pixels of the star. The original variability leads are excluded from the control cohort.

Both the joint native-pixel ePSF and neighbor-subtracted weighted three-pixel aperture use the existing discovery PSFs and mask flagged pixels. Pointing registration and differential gain exclude the star's own stamp from the local reference ensemble. The screen requires 100 usable visits and both untrimmed fractional RMS and scaled MAD below 1% across the full light curve. The per-star table also records point-to-point scatter, within-segment RMS, and formal per-visit uncertainty.

The first run checked the local frame-gain calibration from the overnight benchmark. Its best aperture RMS was 1.33%. Several aperture curves had lower RMS before applying that gain, so the second run formally screened the same photometry before and after the gain. Both extraction methods retain the native pointing correction, background subtraction, DQ masks, and flux uncertainties.

## Frozen replay

The test injects exposure-integrated 1% dips into the newly extracted light curves using the unchanged [overnight transit search](ROMAN_LMC_OVERNIGHT_RESEARCH.md#blind-transit-benchmark). The visit mask is shared by both extractions, and qualifying stars must still meet the scatter criterion on that shared mask. The blind search, phase draws, three-event coverage, and event overlap rules are unchanged. The threshold uses the existing 58-control archive and excludes the tested star and its stamp footprint. The reported raw alerts come from the original, unmodified light curves.

If no star qualifies, the routine reports the qualified cohort as empty and tests up to five nearest eligible controls as a separate sensitivity comparison. The precision screen and the search use the same 438 visits, so raw alert counts are conditional on the screen. The stars also share detector visits and calibration. This benchmark uses light-curve injections after photometry.

## Results

Eight of the 17 bright, isolated, unsaturated stars had sub-1% visit scatter. All eight used the weighted aperture without local frame-gain correction. On the visit masks used by the transit search, their RMS ranged from 0.51% to 0.95%, with 262 to 399 usable visits per star. Neither ePSF arm nor the gain-corrected aperture produced a sub-1% star.

| Patch | Source | Usable visits | Aperture RMS | Scaled MAD |
| --- | ---: | ---: | ---: | ---: |
| WFI09 fresh | 4451 | 363 | 0.51% | 0.47% |
| WFI09 fresh | 4375 | 262 | 0.54% | 0.57% |
| WFI09 fresh | 3373 | 378 | 0.72% | 0.80% |
| WFI09 fresh | 2830 | 370 | 0.79% | 0.82% |
| WFI09 fresh | 4922 | 399 | 0.83% | 0.78% |
| WFI09 fresh | 6270 | 393 | 0.86% | 0.87% |
| WFI09 development | 5287 | 314 | 0.90% | 0.99% |
| WFI09 development | 9408 | 322 | 0.95% | 0.94% |

The three-event rule covered 2,080 of 2,560 injections (81.25%). The frozen blind search recovered **1 of 2,080 covered trials (0.048%)**, or **1 of 2,560 overall (0.039%)**. The known-ephemeris test recovered **1,394 of 2,080 (67.0%)**. There were **0 raw alerts among 8 unmodified light curves**. With eight independent controls, that count would give a one-sided 95% upper bound of 31.2%. The shared detector visits and same-data precision screen limit the interpretation further. The run falls short of the 80% blind recovery and less-than-1% false-alert gates.

Across the eight stars, the median formal per-visit uncertainties ranged from 3.57% to 7.28% while the measured aperture scatter stayed below 1%. At the known ephemeris, the median depth uncertainty across stars was 0.90 percentage points. The frozen uncertainties include core-residual inflation and a per-visit contribution from differences between the two PSF models. The precision gain therefore did little for the blind search with its existing error weights and thresholds.

## Reproduction

```bash
bash scripts/run_roman_lmc_night.sh --continue-from 20261210T200512Z --bright-transits
```

The command reuses the pinned local Docker image with networking disabled, 1.5 CPU cores, one numerical thread, 2 GiB RAM, and a 2 GiB RAM-plus-swap limit. The source, discovery evidence, micro-stamps, and previous benchmark are mounted read-only. Live stage and resource logs are written under `tmp/roman-lmc-night/<run-id>/`. The archived result under `outputs/roman-lmc-night/<run-id>/` includes the SHA-256 manifest and verified SQLite snapshot.

Run `20261211T042217Z` contains the results above in `bright_precision.csv`, `bright_transit_trials.csv`, and `bright_transit_benchmark.json`. All eight archived files passed SHA-256 readback and the SQLite ledger passed `PRAGMA integrity_check`. Peak measured CPU was 1.00 core and peak container memory was 438 MiB. One earlier attempt encountered a transient SQLite write error on the external-volume bind mount. The retry completed all stages.

The original 58-control replay in run `20261211T042632Z` reproduced its archived transit CSV and JSON byte for byte.
