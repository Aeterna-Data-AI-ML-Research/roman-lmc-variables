# Diagnosing the 1272/1252 blend on 45 Roman exposures

9 December 2026

**Result.** The original scene omitted coherent light near 1252. Centroid shifts and a broader template helped only slightly on their own. Fitting the surrounding light as additional pooled-PSF components brought 1252 below the production residual cutoff on all 12 validation exposures. All eight significant excursions of 1272 in the 45-visit refit had usable neighbor measurements, with no coincident excursion in 1252.

## What explains the residuals

In the original field fits, 1252 had an unflagged core in 42 of 45 exposures. Its median reduced chi-squared was about 20.7 in the original 33 visits and 20.5 in the other 12, above the cutoff of 15. These high residuals persisted in the local baseline fit. A better center by itself made little difference. Most of the improvement in 1252 came from fitting coherent nearby light.

| Local model | 1252 median reduced chi-squared on 12 validation visits | 1252 passing visits |
| --- | ---: | ---: |
| Baseline | 20.67 | 0/12 |
| Centroid shifts | 20.20 | 0/12 |
| Broadening plus shifts | 18.62 | 1/12 |
| Broadening plus one extra component | 17.52 | 1/12 |
| Broadening plus two extra components | 12.38 | 12/12 |
| Broadening plus three extra components | 8.61 | 12/12 |
| Three extra components with free flux per visit | 8.61 | 12/12 |

The three residual peaks lie at reference offsets `(−2.1, −6.4)`, `(−2.3, −4.2)`, and `(−4.2, +2.1)` pixels from 1252. They repeat across the discovery exposures at fixed sky positions and improve predictions on the 12 exposures excluded from parameter fitting. This supports missing light in the scene model as a major contributor. The fitted components describe the residual structure. Their catalog identities and physical nature remain undetermined.

## Whether the blend clears the check

With three extra components, 1252 passed the original local quality cuts in 42/45 visits, including all 12 validation visits. Both stars passed in 40/45 visits. The residual check measured 1252 during all six target excursions found in the baseline fit and both additional 3σ excursions found in the improved fit. Across all quality-passing visits the largest standardized deviation for 1252 was 0.94σ. This clears the original missing-neighbor/coincident-excursion check in the local refit.

| Validation pixel hypothesis with three extra components | Block 1 weighted mean squared error | Block 2 weighted mean squared error |
| --- | ---: | ---: |
| Both stars constant within each block | 6.329 | 6.128 |
| Only 1272 varies | **5.344** | **5.682** |
| Only 1252 varies | 6.582 | 6.227 |
| Both vary | 5.599 | 5.783 |

Source 1272 remained variable in the targeted holdout light-curve test with nominal \(p = 5.06 \times 10^{-9}\). Source 1252 was consistent with a separate constant mean in each block under the same error model. Allowing the extra components to change flux independently in every visit preserved both findings and the preference for variability on 1272. The 12 visits were reused to compare the structural alternatives, so the results support local attribution under those alternatives. The project-wide catalog and astrophysical classification are separate from this local check.

## Experiment

The test uses 45 existing WFI09/F146 images from program 1018. The first 33 supplied the original scene and pooled block PSFs and serve as the discovery set. Local model parameters are estimated using those 33 visits alone. The other 12 exposures are used to check whether a change transfers to previously unused pixel data. Each fit keeps the pooled empirical PSF as the base template and uses the archived transparency scales, fit apertures, detector masks, and scatter floors. Models are evaluated on native detector pixels with neighboring stars and a smooth background fitted jointly.

| Model | Change to the blend |
| --- | --- |
| Baseline | Original registered centroids and pooled ePSF shape. |
| Centroids | Fit small, shared shifts for both stars within each block in reference coordinates and map them to each detector exposure. |
| Broadened neighbor | Allow the centroid shifts and replace part of the 1252 template with two symmetric displaced copies of the pooled ePSF. This can describe elongation or unresolved structure. |
| Extra components | Search within 7.5 reference pixels of 1252 for up to three coherent positive residuals at common sky positions after centroid adjustment and broadening. At every step, refit nonnegative component fluxes jointly, with one flux per observing block. Freeze locations and block fluxes for validation. |
| Free extra components | Keep the three discovered positions and fit their fluxes independently in each validation exposure. This tests whether freezing the extra components was necessary to assign the variability to 1272. |

The residual cut stays at a reduced chi-squared of 15 in the same 11 × 11 apertures. Production core DQ, valid pixel counts, and positive flux still apply. In addition to the ordinary residual, five interleaved pixel folds per exposure measure whether changes improve prediction. Each fold holds out pixels while estimating the remaining stellar fluxes and local background from the training pixels. Without changing the chosen structure, a separate four-hypothesis comparison allows neither star, either star, or both stars to vary. The structure search is exploratory on the discovery dates. Model transfer to the 12 unused visits is the validation.

The initial plus-or-minus four-pixel search placed its strongest component at the boundary, 2.3 pixels to the left and 4 pixels down from 1252 in the reference image. That provisional single-component model improved the median 1252 residual on the 12 validation visits from 20.67 to 14.43. The search was widened on the original 33 visits to see whether more complete modeling of the neighboring scene would transfer. Both runs are logged. The original limited search is saved under `outputs/lmc-blend-diagnostics/initial-search/`.

## Reproduction

The [README](PROJECT_GUIDE.md#diagnose-the-12721252-blend) gives the Docker command. It uses 1.5 cores, 2 GiB of memory, no swap, one numerical thread, and networking disabled. The 45 images and archived fits are mounted read-only.

The new outputs are under `outputs/lmc-blend-diagnostics/`. The residual-search grids and per-epoch pair measurements are CSV files. The summary JSON records frozen parameters and model comparisons. A second offline run of the script with `--review-only` writes `neighbor_veto_review.json` from the saved pair measurements and logs the original blend-veto checks.

Both 45-visit fit runs and the review completed successfully. SQLite passed its integrity check, and the expanded run produced 630 model/source/visit measurements. The expanded fit peaked at 1.01 CPU cores and 443 MiB of working memory. Total memory charged to Docker, including reclaimable cache, approached 2 GiB.

```sh
sqlite3 -header -column outputs/lmc-blend-diagnostics/progress.sqlite3 \
  'PRAGMA integrity_check; SELECT id, job, status, started_at, finished_at FROM runs ORDER BY id;'
sqlite3 -header -column outputs/lmc-blend-diagnostics/progress.sqlite3 \
  'SELECT run_id, stage, status, count(*) FROM events GROUP BY run_id, stage, status;'
```
