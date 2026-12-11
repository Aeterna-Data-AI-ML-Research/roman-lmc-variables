# Roman audit follow-up

10 December 2026

This report follows the four priorities in the [project audit](PROJECT_AUDIT_REPORT.md). The detector-pixel runs reuse the existing ARM64 Docker image, 1.5 CPU cores, 2 GiB memory with no extra swap, and one numerical thread per container. The scripts write measurements and SQLite checkpoints under the project workspace. The source catalogs stage uses public network queries. The pixel analyses run offline.

## 1. Noise attribution and photometry

Use the same 11 WFI09 evaluation stars and the 60-minute event placements from the earlier [aperture holdout](ROMAN_APERTURE_HOLDOUT.md). Compare the weighted 3-pixel aperture with a factorial set of native-pixel ePSF fits. The three factors are simultaneous neighbor fitting, two ensemble principal components learned from disjoint comparison stars, and sinusoidal pixel-phase terms plus measured centroid offsets. Refit target detrending coefficients outside each injected transit plus a ten-minute guard on each side. Hold those coefficients fixed for the 1% injection and paired original measurement.

Use identical star–event pairs across all comparison arms. The Level 2 `ERR` array and the linear depth fit give a propagated formal noise estimate that includes contributions to the delivered per-pixel uncertainty. The cutouts retain science, `ERR`, and `DQ`, which supports a combined formal-noise estimate across all visits. A complete photon and read split across the sequence requires matching variance arrays or ramp-level calibration. Ensemble, phase, and neighbor contributions are estimated by controlled ablation. Their covariance and any unresolved scatter limit physical attribution.

One of the 72 visits has a full local Level 2 product with a `var_poisson` plane. Projecting that plane through the same aperture and background weights on its 10 usable stars gave a median **89.1% of the propagated `ERR` variance** from the delivered Poisson term. This specific file contains no separate read-noise or flat-field variance plane. The remaining delivered variance is unassigned here. This is a single-visit diagnostic, distinct from the repeated depth fits. [Roman Level 2 science products](https://roman-pipeline.readthedocs.io/en/latest/roman/data_products/science_products.html)

**The 0.20 pp freeze criterion remains unmet.** The stricter common mask retained 45 of 50 event placements from 10 of the original 11 stars. The weighted aperture replay measured **0.569 pp** median empirical scatter after applying its independent depth-response calibration on that subset. The full original aperture result remains 0.650 pp across 11 stars. The ePSF comparisons below use measured median injection response to place them on approximately the same intrinsic-depth scale.

| Native-pixel method on the matched sample | Median empirical depth scatter |
| --- | ---: |
| Weighted 3-pixel aperture | 0.569 pp |
| ePSF with isolated-source fit | 0.877 pp |
| ePSF with neighbors | 0.819 pp |
| ePSF with neighbors and pixel-phase terms | 0.789 pp |
| ePSF with neighbors, phase, and ensemble components | 0.809 pp |

**Noise budget.** In the uncorrected ePSF arm, equal-star mean squared depth scatter was 0.533 pp² in detector-flux units, of which Level 2 formal uncertainty predicts 0.454 pp². This is about 85% of the observed variance under that error model. The uncorrected aperture had larger equal-star mean squared scatter (1.158 pp²) despite its lower median star scatter. The two summaries respond differently to the noisiest stars.

| Component | Estimated contribution or change in variance |
| --- | ---: |
| Propagated formal noise in the uncorrected ePSF fit | 0.454 pp² |
| Simultaneous neighbor fitting | 0.025 pp² reduction |
| Ensemble frame drift captured by two principal components | 0.012 pp² reduction |
| Pixel-phase and centroid-offset decorrelation | 0.035 pp² increase |
| Remaining variance after the full correction and propagated formal term | 0.079 pp² |

The three signed reductions average the gain over the six possible orders for adding the factors to the same observations (Shapley attribution). The residual uses the full arm's own formal variance. The factors share detector and source information, and a negative gain reports degraded predictions from adding that correction. The local ePSF and comparison-star detrending have yet to give the required isolated-star scatter without a response penalty.

## 2. Unmodified controls

Inventory existing non-overlapping WFI09 patches and include the six archived WFI01 controls once. Qualify WFI09 sources with the same 5% summed-neighbor threshold within nine pixels and median formal noise of at most 0.7% on at least three of four separate visits. Require at least eight calibrated science visits to run the frozen short-period search. Every WFI09 sequence used here is shorter than the minimum search period of 0.8 days and can support at most one event for a given ephemeris. This is a test of the reachable control inventory and pipeline behavior on sparse clocks.

**The unmodified inventory expanded from 6 to 33 unique stars, with zero raw alerts.** The WFI09 precision cut reduced 2,622 candidates from the isolation pre-screen to 27 qualified stars. All 27 supplied eight or more accepted science visits. Their guaranteed one-event ceiling makes them useful for pipeline verification and leaves the release false-alert bound unchanged.

| Dataset | Prescreened WFI09 candidates | Scored controls | Raw alerts |
| --- | ---: | ---: | ---: |
| Dense WFI09 development patch | 912 | 14 | 0 |
| Dense WFI09 holdout patch | 838 | 7 | 0 |
| WFI09 aperture-test patch | 872 | 6 | 0 |
| WFI01 overlap | Archived cohort | 6 | 0 |
| Total | 2,622 new prescreened candidates | 33 | 0 |

For the repeated-event benchmark the existing limit remains 0/6 unmodified stars, a 39.3% one-sided 95% upper bound. A full cohort needs at least 299 independent controls with zero alerts and comparable observing windows. The six WFI01 stars have a three-event telescope clock in some phases, with smaller per-star usable coverage after masking.

The January High Latitude Time Domain Survey pilot has two planned epochs before the Bulge season. Its nominal five-day program cadence and imaging filter plan differ from the F146 search and its shoulder requirements. It can add independent stars for photometry and DQ diagnostics. Controls for the release gate require viable repeated-event timing in the search band. [STScI observing plan](https://roman-docs.stsci.edu/roman-community-defined-surveys/roman-observations-in-the-first-two-years-of-science-operations) · [High Latitude survey design](https://roman-docs.stsci.edu/roman-community-defined-surveys/high-latitude-time-domain-survey)

## 3. LMC source 1272

Refit the native-pixel scene at the four brightest and four faintest usable 1272 visits in each observing block. Use the earlier three-component neighbor model to retain the scene and estimate each star’s centroid. Project uncertainties in the varying target against the fitted background and neighbor light, and measure the mean relative centroid of 1272 against 1252 at high and low flux. Resample visits within those groups for the intervals. The selection uses the archived flux ranks and this is a targeted check.

| Block | High minus low relative x | High minus low relative y |
| --- | ---: | ---: |
| 1 | −0.056 px, interval −0.178 to +0.073 | −0.011 px, interval −0.083 to +0.049 |
| 2 | +0.056 px, interval −0.062 to +0.185 | −0.006 px, interval −0.036 to +0.021 |

Both fitted centroids stayed inside the allowed displacement region on all 16 visits. Both coordinate intervals include zero in each block. Together with the earlier held-out pixel prediction, the result supports variability near 1272 under the fitted scene. Flux extrema and intervals quantify this localization on the existing observations. The astrophysical class and period remain open. [Original held-out attribution](HOLDOUT_VALIDATION.md) · [Expanded scene model](BLEND_DIAGNOSIS.md)

No source lies within 2 arcsec in the queried variable catalogs. The seven archived OGLE-IV class tables give a nearest entry of 13.97 arcsec. The supplemental OGLE-III long-period table gives 12.16 arcsec. Gaia DR3 has a general-source entry 2.53 arcsec away and a nearest variability-summary entry at 12.08 arcsec. The MACHO variable index has a nearest source at 28.44 arcsec, and the dedicated eclipsing-binary table returned zero rows within the 30-arcsec search. The EROS-2 periodic-variable table gives 21.69 arcsec. Separations were independently recomputed from catalog sky coordinates after checking the downloaded table hashes. The search establishes the outcome for these catalog footprints and source classes, with the 2-arcsec cutoff and published coordinates. [OGLE variable collection](https://ogle.astrouw.edu.pl/main/collections.html) · [Gaia DR3 variability](https://vizier.cds.unistra.fr/local//viz-bin/VizieR-3?-source=I%2F358) · [MACHO variable index](https://cdsarc.cds.unistra.fr/viz-bin/cat/II/247) · [EROS-2 catalog paper](https://arxiv.org/abs/1403.6131)

A short [RNAAS working draft](discoveries/variable-stars/lmc-1272/RNAAS_DRAFT.md) combines the commissioning benchmark with the 1272 measurements. Preparation uses the AAS abstract and length limits. Authorship and a durable public data deposit still require project-team input before submission. [RNAAS preparation guidance](https://journals.aas.org/research-note-preparation-guidelines)

## 4. Storage and machine learning

The workspace staging volume had **12.89 GiB free**. The other mounted local filesystem had about 26 GiB free. Neither offers 100 GiB of free space for the survey staging policy. On the 359 representative cutouts, the 95th-percentile footprint used for sizing was 3.46 MiB per visit and patch. A full nominal 8,390-visit field at this footprint would retain about **28.3 GiB per patch**. Allowing a second copy and three in-flight Level 2 products needs about 57.5 GiB before the 100 GiB policy floor. A 120-visit pilot fits under the same sizing formula. Actual detector sampling and patch sizes determine storage.

The [capacity preflight](../src/roman_storage_preflight.py) checks an existing staging path, measures representative cutouts, and fails if free capacity is below the larger of the operational floor and the sizing estimate. The [audit launcher](../scripts/run_roman_audit_followup.sh) accepts `ROMAN_AUDIT_WORK` for testing an alternate staging path. Keep the existing archives on the current volume until a larger writable volume or an approved Nexus team allocation is available. Nexus supports colocated compute and team storage. Check the institution’s actual allocation, available storage tier, compute credits, and replay on a small pilot before switching the acquisition stage. [Nexus compute](https://roman-docs.stsci.edu/data-handbook/roman-research-nexus/compute-resources) · [Nexus storage](https://roman-docs.stsci.edu/data-handbook/roman-research-nexus/storage-resources) · [Nexus team accounts](https://roman-docs.stsci.edu/data-handbook/roman-research-nexus/accounts-and-credit-allocations)

The ML workstream remains paused. The updated photometry freeze uses the empirical-to-formal ratio within brightness bins and an absolute precision target on the bright, unsaturated cohort. The audit measurements above remain the original development comparison. [Updated photometry qualification](ROMAN_PHOTOMETRY_QUALIFICATION.md)

## Reproduction

```bash
bash scripts/run_roman_audit_followup.sh noise
bash scripts/run_roman_audit_followup.sh variance
bash scripts/run_roman_audit_followup.sh controls
bash scripts/run_roman_audit_followup.sh catalogs
bash scripts/run_roman_audit_followup.sh centroid
python3 src/roman_storage_preflight.py --stage tmp/roman-audit-followup \
  --sample data/roman-lmc-cadence --report-only
```

Results and verified SQLite ledgers are archived under `outputs/roman-audit-followup/`.
