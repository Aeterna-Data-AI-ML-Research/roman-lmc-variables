# Roman transit search project audit

**Status date** 10 December 2026, Asia/Jerusalem\
**Repository baseline** `57023b3d95bd58d38156934f97b9932255b3f1b4` on GitHub `main`\
**Scope** Internal evidence and readiness review of Roman data acquisition, crowded-field photometry, transit recovery, TESS validation, and reproducibility.

## Executive assessment

The project has an operational pipeline for retrieving and verifying Roman Level 2 images, measuring native-pixel light curves, and benchmarking signal recovery. It has demonstrated that denser cadence improves transit timing and that aperture choice improves photometric repeatability. **Roman is at the commissioning benchmark stage. A blind search for planets has yet to pass the Roman release gates.**

The strongest repeated-event Roman trial recovered **1 of 67** previously covered 1% injections. The same expanded data recovered **0 of 20,000** randomly phased injections, with only **9** meeting the required coverage. Zero alerts on six unmodified stars imply a one-sided 95% upper alert bound of **39.3%**. The required bound is below 1%. [Three-window Roman benchmark](ROMAN_REPEATED_TRANSIT_SEARCH.md#verified-cadence-comparison)

The separate TESS workflow passed its predeclared recovery and unresolved-alert gates on a fresh 300-star cohort. Its 1,000-star candidate search rediscovered WASP-77 A b. The two initially unresolved signals were subsequently explained by an eclipsing binary and stellar pulsation. The project has no confirmed new planet. [TESS held-out benchmark](TESS_DISPOSITION.md#fresh-holdout-and-reserved-search) · [TESS candidate follow-up](TESS_CANDIDATE_SEARCH_1000.md#results)

## Scope and workstream status

| Workstream | Audited evidence | Status |
| --- | --- | --- |
| Roman archive pilot | Three real WFI09/F146 Level 2 files verified. The native-image smoke test uses an independently archived STScI simulated control. | Operational |
| LMC crowded-field photometry | Only 2 of 1,981 sources passed the original all-visit residual test. Partial windows, scene modeling, and blending explain the severe attrition. Joint native-pixel fitting and explicit neighbor models improved the diagnostic fits. | Operational for research and targeted validation |
| LMC source 1272 | Variability persisted on 12 unused visits. On the expanded 45-visit analysis, fitting extra coherent light brought neighbor 1252 below the residual threshold on all 12 validation visits. The evidence favors localization to 1272 and leaves its period and astrophysical class open. | Provisional variable-star lead |
| M13 short-period control | All 48 native-pixel fits for the four known variables in the targeted crowded patch exceeded the residual cut. The separate 52-exposure outer-patch benchmark recovered 0/2,341 usable 1% injections. At 20% depth it recovered 2,058/2,341 usable trials and 2,058/7,200 scheduled trials. | Strong-signal and cadence control |
| Roman dense single-event benchmark | On 120 WFI09 exposures spanning 4.10 hours, local joint PSF extraction recovered 1/206 usable 1% dips and 1/864 scheduled dips. It raised one alert among 35 controls. At 20%, all 206 usable injections were recovered. | Single-event sensitivity demonstrated |
| Roman repeated-event benchmark | The WFI01 LMC overlap grew from 98 to 359 verified cutouts. The expanded set contains 355 science exposures and four qualification exposures. Correct timing matches rose from 0/67 to 45/67, and 44 of those matches fell below threshold. | Insufficient coverage and depth precision for release |
| Roman held-out aperture test | On 72 WFI09 exposures, the weighted 3-pixel aperture reduced single-event empirical depth scatter by 17–26% relative to 4.25 pixels. Eleven held-out stars yielded usable comparisons per duration. The best median empirical scatter was 0.650 percentage points. Zero stars met the 0.115-point target on both precision measures. | Improvement demonstrated on development data |
| Independent Roman field | The Kepler/NGC 6811 overlap gave no usable repeated-event trials. Four recent overlapping Kepler exposures did not change three-event coverage. Program 1420 returned zero F146 detector products in the archived MAST check, with 100 products returned for the commissioning control at the query cap. | Survey validation pending |

[Roman archive pilot](PROJECT_GUIDE.md#verify-locally) · [Crowded-field validation](VALIDATION_REPORT.md) · [Source attribution](BLEND_DIAGNOSIS.md) · [M13 known periods](M13_PERIOD_RECOVERY.md) · [M13 cadence and depth sweep](M13_CADENCE_SPREAD.md) · [Dense LMC benchmark](ROMAN_DENSE_OVERNIGHT.md#verified-120-visit-results) · [Held-out apertures](ROMAN_APERTURE_HOLDOUT.md)

## Roman planet-search release gates

The frozen benchmark applies to isolated F146 targets with 1% native-pixel box injections, periods of 0.8–1.5 days, durations of 30–120 minutes, and at least three usable events. The search threshold is 7.864883824453409. The recovery rule includes period and timing agreement and physical vetting. [Frozen configuration](roman-short-period-freeze.json)

| Gate | Evidence and decision |
| --- | --- |
| At least 80% blind recovery over all injections on an independent usable field | **Open.** On the expanded LMC schedule the result was 0/20,000. The 1/67 coverage-conditioned result uses the same 67 pairs from three stars that helped select the added visits. |
| One-sided 95% false-alert upper bound below 1% on independent controls | **Open.** The two LMC trial arms share six control stars. Their zero alerts count once. At least 299 independent stars are required if zero alert. |
| A qualified independent Roman field | **Pending observing data.** Program 1420 is the planned next survey dataset. STScI lists February 12 through April 24, 2027 for the first high-cadence season, subject to change. The MAST result is a dated observation. |

The 337/400 recovery from a modeled Roman season used noise profiles from three preselected stars. It supports survey planning. The short-period recovery projection, fixed-ephemeris tests, native-pixel injection results, and real candidate dispositions each answer a different question. In particular, fitting a supplied ephemeris measures sensitivity conditional on known timing. [Roman repeat search and simulation](ROMAN_REPEATED_TRANSIT_SEARCH.md) · [STScI observing schedule](https://roman-docs.stsci.edu/roman-community-defined-surveys/roman-observations-in-the-first-two-years-of-science-operations)

The catalog-aware TESS gate uses *unresolved alerts after vetting and catalog classification*. It recovered 267/300 blind 1% injections and had zero unresolved alerts, with a 0.9936% one-sided 95% upper bound. One known planet and four physical vetoes were recorded separately. That metric measures follow-up workload on the selected TESS sample. The Roman control count above is **raw alerts** and measures performance on a different instrument and cadence. [TESS assessment](TESS_DISPOSITION.md#fresh-holdout-and-reserved-search)

## Evidence and operating controls

- **Configuration.** GitHub `main` matched the baseline above. The latest benchmark launchers use Docker image `sha256:e30b983ce15858ae8408e6eb3e730d16e1580c4f93fb8809b864e65acc5ec502` on `linux/arm64`, cap CPU at 1.5 cores and memory and memory-plus-swap at 2 GiB, and set one numerical thread. The base image has a pinned digest and Python dependencies are version-pinned. Recent launchers also mount repository source into the image. Both source and image identity matter for replay. [Dockerfile](../Dockerfile) · [Pinned dependencies](../requirements.txt) · [Benchmark commands](ROMAN_APERTURE_HOLDOUT.md#reproduction)
- **Data provenance.** Verified cutout manifests record product IDs, detectors, exposure times and SHA-256 digests. Acquisition checks pointing and coverage before larger downloads, uses temporary files or bounded in-memory transfers, and retains the relevant native pixels with DQ. The earlier simulated control and the real-data injection archives have separate paths and provenance. [Archive and verification procedure](PROJECT_GUIDE.md#archive-troubleshooting) · [Stage logs](PROJECT_GUIDE.md#sqlite-progress)
- **Execution.** Recent science runs use network-disabled Docker with read-only inputs and SQLite stage records. Git excludes large science inputs, generated outputs and SQLite files. The existing checkout and archived files support local reproduction. A fresh clone needs the archive products, reference inputs, and matching image or build environment. The checked-in workflow deploys the dashboard. Automated scientific verification is a remaining release-engineering task. [Git exclusions](../.gitignore) · [Deployment workflow](../.github/workflows/pages.yml) · [Agent handoff](AGENT_HANDOFF.md)
- **Repository state.** The science baseline is on GitHub. The working copy had separate dashboard and GitHub Pages edits outside that baseline. This review used the published science configuration and preserved the local work.

## Findings and closeout

| Priority | Finding | Evidence needed to close |
| --- | --- | --- |
| High | Regular cadence within three known windows improved sampling without providing broad phase coverage. | Use actual survey timestamps, detector footprints, integration lengths, and quality masks to establish usable coverage before selecting independent fields and downloading pixels. Include coverage failures in the denominator. |
| High | Event-depth scatter and detector/crowding effects remain larger than the engineering target. A weighted 4.25-pixel aperture reduced median formal depth uncertainty to 0.167 pp on the repeated development trials. On a separate single-event test the smaller aperture improved empirical scatter and retained a calibrated depth response. | Freeze photometry only after a development comparison across brightness and crowding. Measure multi-event covariance and depth response, then validate on independent stars. |
| High | The current unmodified Roman cohort is too small to quantify the release alert rate. | Search independent unmodified stars once per frozen pipeline. Report raw alerts, dispositions, and the one-sided confidence bound. Include field-level checks for shared detector and processing effects. |
| Medium | The project’s current evidence package depends on workspace-local archival files and an available Docker image. | Publish a versioned artifact inventory with checksums and exact reconstruction commands. Add an automated offline smoke check and verify replay from a clean checkout. |
| Medium | The workspace volume had about 13 GiB free. At the measured median of 3.46 MiB per cutout, 8,000 exposures of the same cutout size would require about 27 GiB for one patch before staging and output. | Size the actual patch and visit selection against scratch and archive capacity. Verify a resumable pilot before scaling acquisition. |
| Low | Dense LMC acquisition ledger run 9 retains an open status. Run 10 succeeded and no acquisition container was active during this audit. | Record an interruption or supersession event on future recoveries and preserve the prior ledger history. |
| Medium | Candidate attribution and classification remain open for source 1272. The original plan's machine-learning goal also lacks a validated incremental result on Roman data. | Keep 1272 provisional pending independent astrophysical confirmation. Establish a strong conventional baseline before evaluating learned features on a disjoint cohort. |

[Repeated depth precision](ROMAN_DEPTH_PRECISION.md) · [Aperture holdout and survey preflight](ROMAN_APERTURE_HOLDOUT.md) · [Original science plan](ROMAN_VARIABLE_STAR_PLAN.md)

## Audit checks and evidence locations

| Audit check | Result and evidence |
| --- | --- |
| Pilot offline verification | Reran the three-image verifier with no network and a read-only science mount. All three real WFI09 products matched the recorded checksums and passed the image, uncertainty, and DQ checks. [Pilot hashes and command](PROJECT_GUIDE.md#verification-status) |
| Runtime and search identity | Checked the installed image ID and architecture. The capped offline `pip check` found no broken dependencies. Recomputed the frozen search and calibration digests and verified the threshold. [Frozen search](roman-short-period-freeze.json) |
| Roman and TESS benchmark figures | Recounted Roman usable injections, recoveries and unique controls from the expanded LMC CSVs and recalculated the 39.3% upper bound. Checked the TESS 300-star gate and 1,000-star disposition counts against their stored JSON. |
| Survey availability | Read the archived all-detector F146 archive response and validation status under `outputs/roman-aperture-holdout/`. This audit used the recorded MAST check and independently checked the published STScI schedule. |
| Cutout integrity | Rehashed 732 archived cutouts across five manifest sets. All matched. The count includes reused cutouts across benchmarks. The five sets contain 120 dense WFI09, 98 original WFI01 overlap, 359 expanded WFI01 overlap, 83 Kepler/NGC 6811, and 72 WFI09 aperture-holdout entries. |
| SQLite integrity | All 28 sampled Roman, M13, and TESS ledgers passed `PRAGMA integrity_check`. One historical dense LMC row remains open as documented above. |

The primary local evidence directories are `outputs/roman-lmc-cadence/` for the paired repeated benchmark, `outputs/roman-depth-precision/` for the depth comparison, `outputs/roman-aperture-holdout/` for the held-out photometry and survey status, and `outputs/tess-disposition/` and `outputs/tess-candidate-search-1000/` for TESS. The audit spot checks use material from the existing research archive and the pilot replay.

The [audit follow-up](ROMAN_AUDIT_FOLLOWUP.md) records the noise ablation, expanded control inventory, source 1272 localization checks, manuscript draft, and storage preflight.
