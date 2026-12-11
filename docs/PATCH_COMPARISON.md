# Comparing two LMC patches on Roman WFI09

9 December 2026

**Result.** The second patch had lower median held-out pixel error, more blended stars with usable light curves, and more correctly detected injections. The fitted amplitudes were nearly equally accurate when both patches sampled the injected signal. The temporal screen recovered no flares in either patch at this cadence.

## Design

The test reuses all 45 calibrated WFI09/F146 exposures from the two LMC blocks, with the same 33 discovery visits and 12 additional visits. The 512 × 512 comparison region begins at detector reference coordinates `(1088, 512)`, and the original region begins at `(512, 512)`. The common reference exposure is `0101802001001002195`. The footprints have a 64-pixel gap in reference X, and both map fully inside WFI09 in all 45 visits. The ICRS centers are approximately (80.082669°, −69.213515°) and (80.097471°, −69.197129°), respectively. The comparison patch was selected by geometry before examining the results.

Both fields use the same pooled ePSFs trained on the original field's discovery exposures, and the same joint fit, native masks, pixel weights, and quality thresholds. Each patch has its own detected source and neighbor catalog and relative flux calibration. The comparison is a test of transferring the fixed pooled model to a second detector region and crowding pattern. A difference can reflect either the scene or the local fit of the pooled PSF.

- **Held-out residuals.** Match distinct star pairs across the patches in three separation intervals from 2 to 9 pixels with similar or unequal component brightness. Require separations within one pixel and component fluxes within a factor of 1.5. Withhold five interleaved native-pixel subsets in turn and score the unseen pixels within four pixels of either star. Report the median weighted squared error over the same pair-visits in both fields. An epoch with an unavailable core in either patch is omitted from that paired residual comparison. The injection run retains the date and marks the core unusable in its own patch.
- **Blend pass rates.** A source with a nearest detected catalog neighbor within nine pixels counts as blended. The per-visit cut requires positive finite flux and error, an unflagged core, and local reduced chi-squared below 15. A source passes the field coverage cut with at least 22 usable visits and at least seven in each block.
- **Injection recovery.** The matched pairs receive identical schedules of synthetic pulsations, eclipses, and flares, each at 10%, 20%, and 30% amplitude and eight phases or onset positions for each component. The 3.5-hour pulsation and eclipse patterns and the 0.65-hour flare decay match the earlier cadence test. Signals are added through the local linear pixel-response model with a shifted, smoothed empirical injection PSF and additional shot noise for brightenings. The paired amplitude check allows 20% relative error. Detection uses the same temporal thresholds and the larger of the two fitted scatter floors in each block. The injection fitter uses its previously defined local residual cut of 40. Report survey-style recovery across the selected pairs and conditional recovery where both pairs have adequate coverage and neither triggers before injection.

The final matched sample has four pairs in each of the six separation and brightness-ratio bins, for 24 pairs per patch. The median cross-patch separation mismatch is 0.017 pixels, and the median component brightness mismatch is 2.2%. The largest mismatches are 0.069 pixels and 13.5%, respectively. The original validation blend 1272/1252 is absent from the matched sample.

## Real measurements

| Metric | Original patch | Non-overlapping patch |
| --- | ---: | ---: |
| Reference catalog stars | 1,990 | 2,188 |
| Median held-out pixel error, all 1,036 shared pair-visits | 15.69 | 12.68 |
| Median held-out pixel error, 499 shared pair-visits in block 1 | 16.46 | 13.21 |
| Median held-out pixel error, 537 shared pair-visits in block 2 | 14.82 | 12.06 |
| Quality-passing blended star-visits | 24,198/79,695 (30.4%) | 36,384/90,630 (40.1%) |
| Blended stars passing the light-curve coverage cut | 498/1,771 (28.1%) | 816/2,014 (40.5%) |

The second patch's median weighted pixel error was 19.2% lower. Across matched pair-visits, 51.6% had lower error in the comparison patch, and the median paired difference was −0.53. This improvement is in the distribution and the aggregate pass rate. Individual blends can fit better in either region. Missing central pixels or singular local fits excluded 44 of the 1,080 paired opportunities from the residual comparison.

## Injection results

| Recovery measure | Original patch | Non-overlapping patch |
| --- | ---: | ---: |
| Correct source flagged, all 3,456 trials per patch | 685 (19.8%) | 825 (23.9%) |
| Correct source flagged, 1,584 trials quiet and eligible in both patches | 384 (24.2%) | 429 (27.1%) |
| Amplitude within 20%, 2,637 trials with at least one usable signal sample in both patches | 2,610 (99.0%) | 2,603 (98.7%) |

The complete quiet-and-eligible subset consists of 11 matched pairs. At 30% amplitude, correct detections in that subset were 159/176 versus 160/176 for pulsations, 89/176 versus 98/176 for eclipses, and 0/176 in both patches for flares. Across all amplitudes, neither patch flagged only the wrong component. These simulations test the cadence, masks, local deblending, and temporal screen for the matched sample. The same underlying epochs and repeated trials limit what the rates say about survey completeness.

## Reproduction

Use the [offline Docker command](PROJECT_GUIDE.md#compare-a-disjoint-wfi09-patch). It uses 1.5 cores, 2 GiB memory, no swap, and one numerical thread. No new exposures are required. The real data and simulation outputs have separate mounts and databases.

Real run 2 logged all 45 visits, and the two simulation runs logged 24 sites and 3,456 trials each. All three SQLite databases passed integrity checks. Peak CPU usage was 1.00 core and peak working memory was 521 MiB. The first attempt stopped when a local stamp had no usable core pixels to score. Run 2 treated those measurements as missing and recorded missing-stamp counts by visit.

```sh
for db in outputs/lmc-patch-comparison/progress.sqlite3 \
  data/simulation/patch-comparison/original/progress.sqlite3 \
  data/simulation/patch-comparison/comparison/progress.sqlite3
do
  sqlite3 -header -column "$db" \
    'PRAGMA integrity_check; SELECT id, job, status, started_at, finished_at FROM runs ORDER BY id;'
done
```
