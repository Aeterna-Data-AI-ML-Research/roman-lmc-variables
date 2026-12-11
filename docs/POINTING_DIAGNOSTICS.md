# Pooled Roman PSF pointing and subpixel tests

9 December 2026

## Block 1 residuals

The production pooled PSF was retained. The tests use the same 33 WFI09/F146 exposures and their existing native-pixel fits. The primary comparison uses the matched pooled control from the spatial-PSF experiment. The original production pooled results provide a sensitivity check with a different training set. Both archives describe the same exposure dates and stars.

Block 1 had larger measured image shifts and broader guide-star jitter kernels. The median WCS displacement of a fixed sky position from its block center was **13.79 pixels in block 1 and 1.52 pixels in block 2**. Median guide-star major/minor jitter widths were **8.31/4.40 mas in block 1 and 6.40/2.28 mas in block 2**. All 33 metadata entries reported guide-star estimates. These widths describe the guide-star jitter kernel. The WCS displacement measures visit-to-visit image movement and can include planned dithers. [Roman guide-star metadata schema](https://rad.readthedocs.io/en/latest/generated/schemas/meta/guidestar-2.1.0.html)

| Matched pooled residuals | Block 1 | Block 2 |
| --- | ---: | ---: |
| Median local reduced chi-squared | 18.17 | 15.91 |
| Change in held-out prediction error using subpixel phase | −0.11% | −0.09% |
| Change using WCS shifts and registration | −0.06% | +0.18% |
| Change using jitter widths | −0.76% | +1.27% |
| Change using all three predictor sets | −0.66% | +0.33% |

Prediction error is mean squared error in log reduced chi-squared, with equal weight for each omitted visit. Negative changes indicate better predictions. The test covered 1,425 stars with a minimum of seven valid measurements in each block, excluding 1272, 1252 and all identified training stars from the matched pooled fit. The phase, pointing and jitter adjustments each left the block 1 excess in place. In the production pooled archive the median was 16.87 versus 15.50, and even the best block 1 predictor improved held-out error by only 1.6%. These results provide little predictive evidence that the measured shifts or jitter widths drive the excess. Block-dependent changes in guide stars, detector position, or the PSF remain possible.

## Source 1272

The comparison-star corrections use 278 eligible blends in the matched pooled archive and 321 in the production archive. Both samples exclude 1272 and 1252. Applying the combined correction to the 30 usable visits retained all three 3σ excursions and a large deviation from constant brightness with separate block means. The matched pooled chi-squared changed from **108.23 to 107.18** for 28 degrees of freedom. The production result changed from **120.36 to 118.72**. The probabilities in the JSON condition on the archived error model and on the prior selection of 1272 as a candidate.

A separate source-specific test trained on 1272's other visits in the same block before predicting each omitted visit. Subpixel phase reduced the held-out weighted flux error by **32.7%** in block 2 with the matched pooled archive and **36.7%** with the production archive. It increased prediction error in block 1. The pointing and jitter models worsened predictions in both blocks. The phase association in block 2 may represent a contribution to the measured variability. The corrected signal, the remaining predictive scatter, and the poor results in block 1 leave phase alone insufficient under the tested model. Neighbor 1252 still lacks quality-passing pooled photometry, so 1272 remains provisional.

The phase-only sandbox used 4,096 draws per block from a fitted phase curve plus independent Gaussian errors at the archived uncertainty of each visit. It reran the same leave-one-visit-out predictor for each draw. In the matched pooled archive, block 1 observed standardized prediction error was 4.96 versus a simulated 95th percentile of 2.69. Block 2 was 3.22 versus 2.81. The production archive gave 5.92 versus 2.77 and 3.20 versus 2.85, respectively. This check is conditional on the functional form and the error model. Correlated noise or an incomplete error model could contribute to the remaining scatter.

## Methods and reproduction

The phase terms are the first sine and cosine harmonics of the fractional detector coordinates. The pointing terms are the two registered WCS displacement components, their radius relative to the block median, and the archived registration corrections and alignment scatter. The jitter model uses the major and minor widths from the Level 2 metadata. The fit uses separate per-star, per-block means and a fixed ridge penalty for the standardized feature coefficients. A held-out fold omits the entire visit from all stars and from estimation of the per-star means. For the target-specific check, the fit omits one visit from 1272 at a time and learns the coefficients from its other usable visits in the same block.

The fit tests simple associations in the sampled cadence and uses the archived PSFs and exposure-level pointing summaries. The two archives share the same exposure dates and detector pixels, and consecutive visits can share systematics.

The [README](PROJECT_GUIDE.md#diagnose-phase-pointing-and-guide-jitter-with-the-pooled-psf) gives the offline Docker command and mounts. The cap is 1.5 CPU cores, 2 GiB memory, and no swap. Outputs are in `outputs/lmc-pointing/`. The two candidate CSVs contain the observed, comparison-star corrected, and leave-one-visit-out predicted fluxes. `visit_pointing.csv` contains the WCS and guide metadata for all visits.

SQLite run 3 completed all 33 metadata reads and both archived photometry comparisons. The three CSV outputs each contain 33 distinct visits, the uncorrected 1272 statistic reproduces its original screen, and SQLite passed its integrity check. Peak samples were 0.91 CPU core and 169 MiB working memory. The first attempt failed on integer weights before regression and succeeded after casting the weights to floats.

```sh
sqlite3 -header -column outputs/lmc-pointing/progress.sqlite3 \
  'PRAGMA integrity_check; SELECT id, job, status, started_at, finished_at FROM runs ORDER BY id;'
sqlite3 -header -column outputs/lmc-pointing/progress.sqlite3 \
  'SELECT run_id, stage, status, count(*) FROM events GROUP BY run_id, stage, status;'
```
