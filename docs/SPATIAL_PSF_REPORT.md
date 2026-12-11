# Position-dependent PSF on Roman WFI09

9 December 2026

**Result.** The spatial refit raised the median residual for every reported group. Source 1272 remained the highest-ranked source and the only one to pass the variability threshold under either refit. The neighboring source still failed the quality screen, so 1272 remains provisional.

## Residual comparison

Median local reduced chi-squared, computed on matched measurements. Lower values indicate a better fit.

| Held-out group | Stars | Star-visits | Archived | Matched pooled | Position-dependent |
| --- | ---: | ---: | ---: | ---: | ---: |
| All | 1,909 | 45,020 | 16.57 | 17.34 | 18.04 |
| Crowded | 655 | 15,511 | 16.27 | 17.03 | 17.75 |
| Isolated | 199 | 4,736 | 16.02 | 16.96 | 17.57 |

For crowded stars the spatial model raised the median by **4.3%** versus the matched pooled fit. The degradation was larger in block 1 (18.06 to 19.58) than block 2 (16.33 to 16.66). The spatial model improved residuals in 38.8% of the matched crowded measurements. On the same 79 high-SNR isolated stars, robust flux scatter increased from 2.27% to 2.47% in block 1 and from 1.84% to 1.96% in block 2. Both were below the roadmap's 5% repeatability target. The spatial model missed the crowded-residual target, and the archived production run still had the lowest residual median on the matched set. The archive trained its pooled PSFs on a different set of stamps. The comparison between the two new refits isolates the spatial-model change.

## Candidate 1272

| Screen | Archived | Matched pooled | Position-dependent |
| --- | ---: | ---: | ---: |
| Field sources passing coverage and fit quality | 416 | 348 | 284 |
| Source 1272 usable visits | 30 | 30 | 30 |
| Source 1272 excursions of at least 3σ | 3 | 3 | 3 |
| Source 1272 corrected q | 8.41 × 10⁻¹¹ | 7.85 × 10⁻⁹ | 2.49 × 10⁻⁶ |

With the spatial model, letting only 1272 vary reduced held-out pixel prediction error by 5.0% and 3.1% in the two blocks relative to keeping both stars constant within each block. The same hypothesis won under the pooled refit. Neighbor 1252 had zero visits passing the production fit-quality cuts in either refit, and the held-out pixel scores remain much higher than expected from the recorded uncertainties. The signal still warrants follow-up and the blend veto remains in force.

| Spatial hypothesis | Block 1 weighted mean squared error | Block 2 weighted mean squared error |
| --- | ---: | ---: |
| Neither varies within block | 11.758 | 10.081 |
| Only 1272 varies | **11.169** | **9.767** |
| Only 1252 varies | 13.117 | 10.450 |
| Both vary | 12.527 | 10.144 |

## Experiment

This test uses the same 33 Roman WFI09/F146 exposures, the same 512 × 512 common sky footprint, and the archived detector positions for all 1,990 sources. The fit uses native detector pixels. Both models share the catalog, data-quality masks, pixel weights, and smooth background model. A pooled empirical PSF is trained independently in each observing block. The spatial model trains four overlapping local ePSFs per block on the same pool of stamps. Each local ePSF is averaged equally with the pooled model, and the four models are interpolated bilinearly by absolute detector position. The weights are clamped beyond the interpolation nodes. This is a test of one smooth, regularized spatial model on one detector patch.

Training stamps come from isolated, bright detections within 0.7 pixels of their registered reference positions. The split uses source identity so repeated observations of a reserved source stay out of the training set. Source 1272 and its nearest neighbor, 1252, are explicitly excluded from training. The residual comparison uses the same finite measurements with an unflagged core in the archived and both refitted catalogs, and withholds every training source from the comparison. Crowded stars have a reference-catalog neighbor within five pixels. Isolated stars have no reference-catalog neighbor within nine pixels. The isolated-star repeatability check uses the same high-SNR sources, measurements, and archived visit transparency scales for both refits.

The candidate check runs the original variability and neighbor screen on both refits. It also compares four source-attribution hypotheses on the same five interleaved pixel folds across all visits. Either source can have a separate mean per observing block. The fitted variability models allow individual epoch amplitudes. Pixel folds test whether the model predicts unused detector pixels in the existing visits. Independent visits remain necessary for astrophysical confirmation.

## Reproduction

Use the [Docker commands in the README](PROJECT_GUIDE.md#compare-a-position-dependent-psf). The run uses 1.5 cores, 2 GiB RAM, equal memory and memory-plus-swap limits, one numerical thread, and no network. Real data and the original photometry archive are mounted read-only. The pilot uses no additional exposures and no new packages.

The new outputs live in `outputs/lmc-spatial-psf/`. The `comparison.json` file contains residual statistics and the blend results. The `pooled/` and `spatial/` subdirectories contain the per-visit photometry, ranked variability table, and held-out pixel predictions summarized by hypothesis and block.

SQLite run 2 completed all 33 paired fits. Each model produced 65,670 source-visit rows and 660 held-out pixel score rows. SQLite passed its integrity check. During the 5-minute run, the resource log sampled a peak of 1.00 CPU core and 414 MiB of working memory. Memory including reclaimable cache reached the 2 GiB cap. The first attempt stopped before fitting epochs because four training visits supplied only 31 usable stamps in block 1. The successful run drew 70 stamps from 41 stars in block 1 and 163 stamps from 38 stars in block 2 using additional visits from the same 33 exposures. A separate offline Docker check verified coordinate translation and the existing injection cutout path.

```sh
sqlite3 -header -column outputs/lmc-spatial-psf/progress.sqlite3 \
  'PRAGMA integrity_check; SELECT id, job, status, started_at, finished_at FROM runs ORDER BY id;'
sqlite3 -header -column outputs/lmc-spatial-psf/progress.sqlite3 \
  'SELECT run_id, stage, status, count(*) AS checkpoints FROM events GROUP BY run_id, stage, status;'
```
