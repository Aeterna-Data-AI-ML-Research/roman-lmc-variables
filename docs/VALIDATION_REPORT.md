# Roman LMC candidate validation

9 December 2026

**Result.** Source 1272 remains the sole follow-up candidate from this patch. A model that lets only 1272 vary predicts unseen detector pixels better than the other three blend models in both blocks. The available data support that attribution. Its astrophysical origin, period, and class remain unconfirmed.

## Data and baseline

The pilot uses one shared 512 × 512 patch in 33 calibrated WFI09/F146 exposures from Roman program 1018. It samples 15 visits in observing block 1 and 18 visits in block 2, spanning 13.18 elapsed days with a roughly 12-day gap. This validation reused the local files and fetched only public variable-star catalog tables. The visit manifest SHA-256 is `aba25a171997ff4abc6e6f7c0cb0ec069fff8f309f1948d57ed82741bdb803f9`. The archived pilot was committed and pushed to GitHub `main` before running validation. [Baseline commit](https://github.com/Aeterna-Data-AI-ML-Research/roman-lmc-variables/commit/bb23ad314f2326c36a3a686b7818c573817e741d)

| Observing block | Visits | Time between first and last sample | Median gap between samples |
| --- | ---: | ---: | ---: |
| 1 | 15 | 6.88 h | 29.6 min |
| 2 | 18 | 21.21 h | 87.0 min |

| Prior step | Observed result |
| --- | --- |
| Independent native-pixel fits on three visits | 1,204 of 1,981 matched sources had a partial-window flag in at least one visit. Of the 777 that survived the preceding quality cuts, only 2 met the reduced chi-squared cut in all three visits. |
| Joint fit with neighbors and background | 37 met fit and core-DQ cuts and 24 did so with fully unmasked fitting windows. For stars with a neighbor within five pixels, median reduced chi-squared fell from 79.46 to 16.17. Isolated-star repeatability changed from 4.82% to 5.08%. |
| Review of 34 sources rejected only for crowding | Zero preliminary candidates. The strongest local variability score was 2.14σ. |
| Three-visit synthetic blend tests | 408/408 injected amplitudes passed the sign, amplitude and leakage tolerances. The separate 5σ screen recovered 157/204 of the 30% changes and 0/204 of the 10% changes. |
| Real 33-visit screen | 1,990 sources measured, 416 met quality and coverage, and zero cleared every gate. Source 1272 triggered blend review at q = 8.41 × 10⁻¹¹, with 30 usable visits. Neighbor 1252 failed the neighboring fit-quality check. |
| Eight-visit targeted refit | High-minus-low flux for 1272 was +26.83 and +23.45 on the archived relative rate scale. Differences for 1252 were −0.05 and −0.34. |

## Held-out detector pixels

The new validation reconstructs the archived centroids, shares the stellar catalog across exposures, and uses a separate empirical PSF for each block. It fits a 47 × 47 native-pixel stamp covering 1272 and 1252 in all 33 visits. The pixel model includes both stars, other nearby stellar templates, and a smooth local background. Each hypothesis is trained on four of five interleaved pixel folds per visit and predicts the fifth fold within four pixels of either star. A constant star can have a separate mean flux in each block. A variable star can have a different flux in each visit. A lower mean squared residual in units of the archived per-pixel variance gives a better held-out prediction. The folds reuse the visit dates and a common PSF, and the target came from a screen of these same exposures. Temporal confirmation therefore requires new data or a preregistered analysis of an unused set of visits.

| Model | Block 1 mean weighted squared error | Block 2 mean weighted squared error |
| --- | ---: | ---: |
| Both constant within each block | 11.397 | 10.169 |
| **Only target 1272 varies** | **10.793** | **9.779** |
| Only neighbor 1252 varies | 12.798 | 10.566 |
| Both vary | 12.197 | 10.187 |

Allowing 1272 to vary reduced prediction error by 5.3% and 3.8% against the two-constant model in blocks 1 and 2, respectively. Freeing 1252 as well increased prediction error relative to freeing only 1272. The best model still has mean weighted squared errors near 10 and 11, so the residuals are substantially larger than the per-pixel uncertainties predict. These scores and the existing blend veto support retaining 1272 for follow-up without promoting it to the candidate catalog.

## OGLE counterpart search

I matched both Roman positions, derived from the archived reference visit WCS, against 125,570 rows in the seven publicly listed OGLE LMC identification tables. The search used a 2 arcsecond radius and included anomalous, classical and type II Cepheids, δ Scuti stars, eclipsing and ellipsoidal binaries, heartbeat stars, and RR Lyrae. [OGLE LMC archive](https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/)

| Roman source | ICRS RA | ICRS Dec | Matches within 2″ | Closest entry |
| --- | ---: | ---: | ---: | --- |
| 1272 | 80.088748864° | −69.213843819° | 0 | OGLE-LMC-RRLYR-11912 at 13.971″ |
| 1252 | 80.088387698° | −69.213874244° | 0 | OGLE-LMC-RRLYR-11912 at 14.119″ |

This sets a catalog-specific limit. An optical match may be missing because of survey sensitivity, resolution, or catalog coverage. A lack of entries here leaves the source unclassified.

## Cadence and blend injection experiment

The simulation uses the observed pixel masks, timestamps, noise residuals and photometric scale. Synthetic signals come from an alternate positive empirical PSF shifted by ±0.08 pixel. The fit uses the nominal block PSF and propagates injected pixel changes through the joint fit's two-source linear response. It adds shot noise to brightenings using a representative gain of 1.67 e⁻/DN and the recorded effective exposure. Dips retain the underlying noise, pixel weights stay fixed, and the test conditions on residuals after subtracting a centered three-visit running median of each component. Recovery therefore measures the local fitter and cadence under this model. It does not rerun detection, PSF training or detector calibration. [Roman WFI exposure time calculator inputs](https://roman-docs.stsci.edu/simulation-tools/roman-wfi-exposure-time-calculator/etc-appendix-inputs-and-calculations)

Amplitudes are relative to each star's fitted block baseline. The pulsation is a 3.5-hour sinusoid, the eclipse covers 15% of a 3.5-hour cycle, and the flare has a 0.65-hour decay. Each is sampled at eight phases or onset positions. The detection rule uses at least 22 usable visits with at least seven per block, two excursions of at least 3σ, and a corrected probability threshold of 0.01/416. This experiment uses a local residual cutoff of 40 and therefore represents a different operating point from the production cut of 15. The amplitude check uses the paired injection-minus-control result, allowing an error of up to 20%.

Across the candidate pair and six comparison pairs, 962/1,008 injections passed the amplitude check. Of the 975 trials with at least one usable visit during the signal, 98.7% passed. All 33 trials with zero usable signal samples were flares. This shows why a local fit can recover injected flux accurately and still yield few useful detections in the sampled light curves.

Source 1272 still triggered the temporal screen before injection. Its pre-existing signal can make a trial look successful when it is the injection target, or make it appear that the signal was assigned to the wrong component when it is the neighbor. The recovery table therefore uses the trials where both stars met the coverage cuts and neither component triggered before injection. This controls for pre-existing flags and leaves performance for the full field to a separate blind test.

| Signal and amplitude | 10% | 20% | 30% |
| --- | ---: | ---: | ---: |
| Pulsation | 0/48 | 23/48 | 39/48 |
| Eclipse | 0/48 | 0/48 | 13/48 |
| Flare | 0/48 | 0/48 | 0/48 |

The table counts detections assigned only to the injected star. Three pairs were eligible and quiet before injection, for 432 trials. None flagged the wrong component in this subset. With only three pairs, these counts describe repeat trials on a few blends. They cannot establish a survey-wide misattribution rate. The two-excursion rule and the wide sampling intervals warrant a dedicated single-event test for flares.

## Reproducibility and logs

The [README](PROJECT_GUIDE.md#validate-the-33-visit-candidate) gives the commands. Both validation scripts ran in Docker with 1.5 CPU cores, 2 GiB RAM and swap disabled. The pixel model and injection run used `--network none`, with the real inputs and archived photometry mounted read-only. The rebuilt image also passed the original `--verify-only` check offline for all three pilot files. The first pixel-validation attempt failed while encoding NumPy source IDs as JSON for a SQLite checkpoint. Converting the IDs to Python integers fixed the failure. The run history preserves that attempt.

All 33 exposure files passed the manifest SHA-256 check. Both validation SQLite databases passed `PRAGMA integrity_check`. Real validation run 4 logged all 33 visits and four pixel hypotheses. Its 480 resource samples showed a peak of 1.00 CPU cores, 441 MiB of working memory, and 1,264 MiB including inactive cache. Simulation run 2 logged all seven blend sites and 1,008 trials.

| Location | Files |
| --- | --- |
| `outputs/lmc-33/` | Baseline `run.json`, `photometry.csv`, `variability.csv` and `BLEND_FOLLOWUP.md` |
| `outputs/lmc-validation/` | Four-model scores, per-fold held-out residuals, OGLE matches, resource samples and `progress.sqlite3` |
| `data/simulation/cadence-validation/` | Trial-level and aggregate injection results and a separate `progress.sqlite3` |

From the repository root, inspect both databases for completed and failed attempts.

```sh
for db in outputs/lmc-validation/progress.sqlite3 data/simulation/cadence-validation/progress.sqlite3
do
  sqlite3 -header -column "$db" \
    'PRAGMA integrity_check; SELECT id, job, status, started_at, finished_at FROM runs ORDER BY id;'
  sqlite3 -header -column "$db" \
    'SELECT run_id, stage, status, count(*) AS checkpoints FROM events GROUP BY run_id, stage, status;'
done
```

## Roadmap to a completed pilot

| Order | Work | Proposed completion criterion |
| --- | --- | --- |
| 1 | Improve the native-pixel scene fits. Map residuals against detector location, subpixel phase, pointing, background, core DQ, jump flags and persistence history. Test position-dependent PSFs and common-mode calibration on held-back comparison stars. | On held-back stars, decrease the median crowded-pair residual relative to the present baseline while keeping isolated-star repeatability at or below 5%. Publish the residual breakdown by quality flag and separation. |
| 2 | Validate against known variables and quantify selection effects. Cross-match the patch in additional catalogs and build bright/faint, separation and flux-ratio controls. Use blind injections with no-signal controls and keep a test set separate from tuning. | Recover known variables where the injected analogues demonstrate sensitivity. Publish confidence intervals for completeness, wrong-neighbor attribution and false flags in each populated bin. A proposed release target is ≥80% correct attribution and ≤1% false flags for a preregistered, signal-to-noise-complete subset. |
| 3 | Use contiguous observing windows to resolve aliases and broaden the search. Choose blocks by cadence and common footprint, preserve a temporal validation set and use the actual window function when fitting periods. | Report injection-calibrated period and event recovery for the proposed sample. Require any quoted period to beat its aliases in independent windows. Use an event-specific screen for flares so an isolated excursion can be evaluated with pixel and detector checks. |
| 4 | Resolve 1272 and publish a reproducible candidate audit. Compare independent epochs, inspect residual stamps and account for any neighboring alternatives. Release the pinned Docker recipe, checksum manifest, light curves, catalog matches, quality flags, injection results and SQLite history. | Assign a confirmed classification only when supported by independent data and stable source attribution. Publish provisional sources with the evidence and remaining ambiguity. |
| 5 | Evaluate ML after the controls are in place. Compare a small feature-based classifier or anomaly ranker against the photometric statistics using independent stars and epochs. | Retain ML if it improves held-out recall at the same false-positive rate and keeps performance across crowding and magnitude bins. |

The immediate next scientific step is to improve the residual model and verify 1272 on independent visits. A better PSF fit also gives fainter signals a chance to pass the detection screen.
