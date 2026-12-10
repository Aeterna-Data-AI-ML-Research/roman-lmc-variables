# Roman photometry qualification

10 December 2026

The matched WFI09 ePSF test gave 0.533 percentage points squared of empirical depth variance, with 0.454 predicted by the propagated Level 2 uncertainty. That formal term accounts for about 85% of the measured variance under the adopted fit. In one available Level 2 exposure, the delivered Poisson term accounted for a median 89.1% of propagated aperture variance across ten stars. These are different estimators on different samples. The measurements motivate formal-noise-normalized qualification and further tests across brightness. The pixel-phase fit increased variance in the ablation, which establishes that it failed to improve the tested extraction. [Audit and variance-plane evidence](ROMAN_AUDIT_FOLLOWUP.md#1-noise-attribution-and-photometry)

## Conventional photometry freeze criteria

- **Relative precision.** Evaluate the 60-minute control-depth RMS and formal predictions on the same stars and visits. In each brightness bin, require the median per-star empirical-to-formal ratio to be at most **1.2**. Assign bins using independent F146 qualification photometry before looking at the evaluation result. Publish the ratio, bin boundaries, sample sizes, and usable event coverage.
- **Absolute precision.** Evaluate the subset of bright, isolated, unsaturated stars with formal 60-minute uncertainty at or below **0.16 percentage points**. Require median empirical scatter at or below **0.20 percentage points**, and show the per-star passing counts. Record an empty qualifying bin as unevaluated.
- **Signal preservation.** Use paired native-pixel injections and disjoint response calibration. Report the depth response and coverage by brightness and crowding. Use the weighted 3-pixel aperture as the primary fast baseline. Compare an ePSF method on bright and blended cohorts using the same enforced masks and independent response calibration.

Machine learning stays paused until the conventional baseline qualifies. The blind transit recovery and false-alert release criteria remain in the existing search configuration. [Machine-readable photometry criteria](../config/roman-photometry-qualification.json) · [Frozen transit search](roman-short-period-freeze.json)

## Check against the archived WFI09 aperture holdout

For 60-minute trials on the common held-out mask, 11 stars contributed 50 event placements. After applying response calibration from the separate training stars, the median formal uncertainty was **0.506 pp** and the median control-depth RMS was **0.650 pp**. The median per-star empirical-to-formal ratio was **1.55** across this pooled sample. The lowest per-star median formal uncertainty was **0.169 pp**. Zero stars entered the bright precision cohort. This retrospective comparison leaves brightness-bin qualification and the absolute gate unevaluated. [Held-out aperture experiment](ROMAN_APERTURE_HOLDOUT.md)

## Brighter WFI09 stars and crowding

Use both non-overlapping 1,024-pixel patches in the 120-visit WFI09/F146 commissioning sequence. Use the first 30 visits for qualification, ePSF training, injection PSF training and the disjoint comparison ensembles. The final 90 visits supply the evaluation data. The brightest eligible objects are selected after checking seven distributed qualification exposures. A source requires a clean 4.5-pixel core on at least five of those exposures and may have no flagged saturated pixels in the screened central footprint.

Classify isolation using the sum of detected neighbor flux within 12 pixels relative to the target. The isolated class admits no more than 5% nearby flux. The blended class admits 25–150%. The three brightness bins are terciles of reference-frame F146 detection flux in the resulting study sample. These are relative brightness bins within the sampled patch population. All bins and the disjoint response-calibration and evaluation stars are locked before extracting any evaluation depths.

Compare a forced 3-pixel aperture and a forced native-pixel ePSF fit with a planar background and up to five catalog neighbors. Both use weighted differential photometry from the same disjoint ensemble stars. Six predeclared placements of a 60-minute event in the evaluation interval use a separate local linear baseline. Fit both the original images and a 1% dimming injected into unflagged native pixels using a disjoint ePSF. Use measured exposure lengths. Both arms share the per-pair visit mask and must sample at least 65% of the nominal in-transit integrations and two points on each shoulder. Keep a star in the precision summary after at least two valid placements. For each brightness and crowding stratum, calibrate the input-to-measured depth response on separate stars, pooling only by crowding when fewer than four calibration stars contribute. Use equal weight per evaluation star in the reported medians. Event placements on a given star reuse pixels and visits.

```bash
bash scripts/run_roman_bright_photometry.sh
sqlite3 -readonly tmp/roman-bright-photometry/progress.sqlite3 'PRAGMA integrity_check; SELECT job,status FROM runs;'
```

The common flux bins were sparse in two brightness and crowding intersections. While extraction was still in progress, I locked a second view using only the qualification catalog. This view uses reference-flux terciles within each crowding class, and its brightness ranks therefore compare stars within the same crowding class. The all-isolated sensitivity check also reports any star meeting the 0.16 pp formal cut, independent of its relative brightness label. Both views use the same extracted windows. Recreate the second summary by copying the archived `strata_plan.json` into the work directory and running `bash scripts/run_roman_bright_photometry.sh --within-crowding`.

The launcher reuses the verified Docker image with 1.5 CPU cores, 2 GiB memory and memory-plus-swap, one numerical thread, no networking, and read-only science inputs. [Dense WFI09 data and observing clock](ROMAN_DENSE_OVERNIGHT.md#verified-120-visit-results)

### Results on the common flux bins

The pre-run screen selected 245 stars after excluding 80 candidates with flagged saturation. Among 119 evaluation stars, 573 of 714 scheduled star–event pairs had matching usable measurements, and 100 stars had at least two paired events. The common F146 detection-flux boundaries were 283.22 and 506.92 in the reference detection catalog's flux scale.

| Crowding and brightness | Scored stars | Aperture RMS (pp) | Aperture scatter/formal | Joint ePSF RMS (pp) | Joint ePSF scatter/formal |
| --- | ---: | ---: | ---: | ---: | ---: |
| Isolated, lower | 40 | 0.671 | **1.146, pass** | 0.829 | 1.604, fail |
| Isolated, middle | 0 | — | Unevaluated | — | Unevaluated |
| Isolated, bright | 1 | 0.238 | 1.621, fail | 0.585 | 3.957, fail |
| Blended, lower | 0 | — | Unevaluated | — | Unevaluated |
| Blended, middle | 32 | 0.220 | 1.320, fail | 0.765 | 4.656, fail |
| Blended, bright | 27 | 0.272 | 1.651, fail | 1.069 | 7.216, fail |

Only one isolated star, `development-3064`, entered the absolute gate in either extraction. It had six valid placements. Its response-corrected formal errors were 0.147 pp for the aperture and 0.148 pp for the joint ePSF. Both exceeded 0.20 pp in empirical scatter, so the absolute gate failed on the tested star. The calibrated 1% injection changed its measured depths by 0.815% and 0.898%, respectively. The response calibrations for this sparse bin pool across the independent isolated calibration stars. The result does not establish bright-star performance beyond this source.

### Results using brightness ranks within each crowding class

The isolated reference-flux terciles used boundaries of 31.82 and 91.21. The blended terciles used 447.06 and 565.71. This comparison tests brightness trends within each class while preserving matched evaluation windows.

| Crowding and within-class rank | Scored stars | Aperture RMS (pp) | Aperture scatter/formal | Joint ePSF RMS (pp) | Joint ePSF scatter/formal |
| --- | ---: | ---: | ---: | ---: | ---: |
| Isolated, lower | 13 | 1.079 | **0.947, pass** | 1.091 | **0.954, pass** |
| Isolated, middle | 14 | 0.740 | 1.406, fail | 0.832 | 1.549, fail |
| Isolated, bright | 14 | 0.375 | **1.153, pass** | 0.618 | 1.841, fail |
| Blended, lower | 21 | 0.198 | 1.242, fail | 0.698 | 4.497, fail |
| Blended, middle | 23 | 0.281 | 1.651, fail | 1.302 | 7.082, fail |
| Blended, bright | 15 | 0.259 | 1.722, fail | 1.039 | 7.216, fail |

The within-class sensitivity check found the same single eligible star and neither extraction passed the absolute gate. The weighted aperture had lower median scatter in every populated comparison bin. For the brighter isolated tercile, median calibrated responses to a 1% injection were 1.228% for the aperture and 1.282% for ePSF. Together with the attenuation measured on the one absolute-gate target, this indicates that a calibration shared across stars still leaves appreciable depth-response differences. For blended stars the formal uncertainties were generally small in both extractions, while the empirical ePSF scatter was much larger. Formal precision alone would overstate the performance on this sample.

**Freeze decision.** Retain the weighted 3-pixel aperture as the development baseline. The relative isolated-bin passes do not close the absolute bright-star gate, and both methods failed the measured blended strata. These commissioning windows test precision and response to one event. The independent repeated-event search has its own qualification.

The pixel extraction finished before a numeric-type error interrupted JSON serialization. Both summaries then ran offline from the completed native-pixel trial table. The verified archive is `outputs/roman-bright-photometry/`, including the two reports, scored and scheduled trial tables, cohort lock, resource logs, and SQLite ledger.
