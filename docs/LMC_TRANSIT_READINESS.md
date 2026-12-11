# LMC transit-search readiness

9 December 2026

The first comparison uses verified WFI09/F146 data from Roman program 1018. It selects the 24 late November exposures already downloaded. The original comparison patch supplied too few isolated reference stars, so the run screened five common 1,024 × 1,024 detector windows based on reference-frame counts alone. The chosen window starts at reference pixels `(224, 2304)` and supplied 80 clean, high-contrast stars with at most 5% of their reference detection flux in cataloged neighbors within 12 pixels. The previous 52-frame M13 benchmark recovered no blind 1% transits. [LMC comparison patch](PATCH_COMPARISON.md) · [M13 cadence experiment](M13_CADENCE_SPREAD.md)

The source catalog is restricted to isolated stars and split by brightness rank into disjoint fit-PSF, injection-PSF, ensemble calibration, noise calibration, and test groups. The same masked native pixel cutouts supply a local empirical PSF fit with a planar background and a fixed-radius aperture with annulus subtraction. Both methods see the same injected flux decrement, derived from an independently trained profile shifted by 0.06 pixel. A fixed linear pixel operator propagates the injected decrement through each estimator. The alternative light curves apply a leave-one-epoch-out regression against the global pointing shift and background. The injected pixel signal goes through the same regression, so any attenuation from the correction enters the recovery measurement.

The trial periods, durations, phases and one-sided blind detection rule match the M13 study. A detection requires eight usable observations overall, including at least two in transit and four out of transit, as well as a trial-adjusted alert and substantial overlap with the actual sampled window. Period agreement is reported separately. These 24 frames subsample one commissioning night, so the test measures the pilot's short-period sensitivity. Independent repeated events on a longer dataset are required for a planet search.

Reproduce under the [README Docker command](PROJECT_GUIDE.md#compare-lmc-extraction-for-1-transits). The run keeps the previous 1.5 CPU and 2 GiB limits, disables networking, mounts science inputs read-only, and stages in the workspace's `tmp/lmc-transit-readiness/`. Simulation results and SQLite stages go under `data/simulation/lmc-transit-readiness/`.

## LMC comparison

The 24 exposures span 21.21 hours, with a median interval of 52.66 minutes in the downloaded subset. There were 16 test stars, of which 12 yielded searchable curves. Each method had 1,305 evaluable trials out of 1,920.

| Method | 1 h binned RMS | 2 h binned RMS | Blind 1% recoveries | Fixed-timing 1% recoveries | Null alerts |
| --- | ---: | ---: | ---: | ---: | ---: |
| PSF | 3.83% | **3.48%** | 0 / 1,305 | 5 / 1,305 | 0 / 12 |
| Aperture | 7.13% | 7.83% | 0 / 1,305 | 1 / 1,305 | 1 / 12 |
| PSF with pointing/background correction | 3.99% | 3.66% | 0 / 1,305 | 8 / 1,305 | 0 / 12 |
| Aperture with pointing/background correction | 6.57% | 8.23% | 0 / 1,305 | 2 / 1,305 | 1 / 12 |

The RMS values use means of bins with at least two usable samples on the test stars. The PSF fit had the lowest transit-timescale scatter. Its median injected signal-to-noise gain was 0.105, well below the blind alert threshold. The correction failed to improve PSF repeatability on either transit timescale. The candidate pool and cadence differ from the 52-frame M13 test, so these results do not isolate a detector-wide difference in precision.

The first two attempts left too few independent stars at the strict cuts. The final common-window selection was based on reference-frame counts before examining transit scores. The successful Docker run peaked at 1.00 CPU core and 897 MiB working memory. SQLite integrity returned `ok`.

## Known-planet control

A separate blind box-least-squares scan of the public TESS Sector 2 light curve recovered WASP-18 b at **0.9415 days**, compared with **0.9414522 days** in Exo.MAST. The fitted depth was **0.98%**. The 27.41-day light curve contained 28 sampled transits. This validates the search on a calibrated repeated-transit light curve. Native Roman extraction is a separate validation. [TESS data release](https://stdatu.stsci.edu/prepds/tess-data-alerts/index.html) · [Exo.MAST published period](https://exo.mast.stsci.edu/exomast_planet.html?planet=WASP18b)

The control uses `src/tess_transit_control.py`. Run once with `--fetch` and a writable `/control` mount, then without `--fetch` using `--network none` and the same `/control` mount read-only. Mount the workspace scratch directory as `/output` and set the same Docker resource caps. The report and SQLite history are under `outputs/tess-transit-control/`. SQLite integrity returned `ok`.

## Readiness decision

Use the longer TESS light curves for near-term transit candidate work. Keep Roman in validation until a better-sampled, lower-scatter Roman set demonstrates the predeclared 80% held-out recovery target for 1% dips and an acceptable false-alert rate on substantially more independent controls. The 24 downloaded LMC frames and the 52 M13 frames each cover less than one WASP-18 b orbital cycle. A larger download of these sparsely sampled commissioning light curves alone cannot extend those observing windows. [Pilot success criteria](ROMAN_VARIABLE_STAR_PLAN.md#success-criteria)

## Ramp-fit ablation

STScI documents the sum of the Level 2 science array and its `dumo` array as a possible workaround for excessive jump flagging in some commissioning exposures. The cached WFI09 files contain that array. This experiment used `data + dumo` on the same 24 exposures, with the original quality masks, centroids, PSFs, and uncertainty arrays held fixed. Both arms used the same ensemble stars to calibrate relative throughput. [STScI known exposure issues](https://roman-docs.stsci.edu/roman-news-hub/known-issues/known-issues-for-wfi-exposure-level-data-products)

| Extraction | Standard data 2 h RMS | Data plus DUMO 2 h RMS | Blind 1% recovery, standard / DUMO |
| --- | ---: | ---: | ---: |
| PSF | 3.48% | 3.57% | 0 / 1,305 in both arms |
| Aperture | 7.83% | 8.07% | 0 / 1,305 in both arms |
| PSF with pointing/background correction | 3.66% | 3.73% | 0 / 1,305 in both arms |
| Aperture with pointing/background correction | 8.23% | 8.36% | 0 / 1,305 in both arms |

The PSF baseline had no blind alerts in 12 searchable controls in either arm. Aperture had one alert in each arm. The alternate ramp-fit image did not improve the best extraction on this sample. The test retained the existing flagged-pixel exclusions.

[Reproduce the ramp-fit test](PROJECT_GUIDE.md#test-the-alternate-roman-ramp-fit-image). Results and SQLite history are in `data/simulation/lmc-ramp-ablation/`.

## Cadence sensitivity budget

A separate model uses the **5.95%** scatter measured from the independent LMC PSF noise controls and the observed median blind threshold of **4.41σ**. It assumes all visits outside gaps are usable, three out-of-transit samples per in-transit sample, and independent complete transits. It evaluates 2-minute and 12-minute cadences and several additional transit-timescale correlations. The fixed blind threshold is a planning assumption. Actual thresholds depend on the observing window and the number and dependence of searched templates.

For a two-hour 1% transit with two-minute sampling, treating all measured per-exposure scatter as independent yields **0.89%** uncertainty in one event depth and a modeled need for **22 complete transits** to reach 80% detection power. Adding a 0.3% transit-timescale noise term raises the estimate to **25 events**. To reach 80% power in three complete transits under the same threshold, the required per-event depth uncertainty is about **0.33%**. Roman Dataset M's later block spans 21.2 hours. Its densely sampled window is useful for measuring noise, but the modeled experiment requires repeated transits across a longer baseline at this precision. [STScI Dataset M](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/high-cadence-time-series-datasets)

[Reproduce the cadence model](PROJECT_GUIDE.md#calculate-the-cadence-sensitivity-budget). The scenario table and SQLite history are in `outputs/roman-transit-cadence-budget/`. Both calibration and cadence-model SQLite checks passed.

## Centroid sensitivity

A second paired comparison added numerical x and y derivatives of the empirical PSF to the native-pixel fit. This lets the fit absorb small centroid errors alongside the background without changing the pixel masks. The two arms used identical native-pixel injections based on the same baseline target rates. Aperture weights stayed fixed as a control.

| PSF extraction | 1 h RMS | 2 h RMS | Blind 1% recovery |
| --- | ---: | ---: | ---: |
| Standard | 3.83% | 3.48% | 0 / 1,305 |
| With centroid derivatives | 4.15% | 3.39% | 0 / 1,305 |
| Standard plus pointing/background correction | 3.99% | 3.66% | 0 / 1,305 |
| Centroid derivatives plus pointing/background correction | **3.43%** | **3.28%** | 0 / 1,305 |

The derivative fit with pointing and background correction lowered the two-hour scatter by about **5.7% relative to the best prior extraction**. The median fixed-timing signal-to-noise gain moved from **0.105 to 0.107**. Neither arm generated a blind PSF alert on the 12 unmodified controls. This makes the derivative fit a useful candidate for a new held-out field test. The current 24-exposure sample still falls short of the 1% recovery goal.

Reproduce with `--centroid-ablation` in place of `--ramp-ablation` and stage in `tmp/lmc-centroid-ablation/`. Results are under `data/simulation/lmc-centroid-ablation/`. The analysis peaked at 1.00 CPU core and 886 MiB working memory, and SQLite integrity returned `ok`.

## Independent patch and dataset decision

The established 512 × 512 comparison patch at `(1088, 512)` had 19 eligible stars and fell below the existing 50-star minimum. A 1,024 × 1,024 window anchored at the same origin contained 63 eligible stars at a 15% neighbor-flux limit. It is disjoint from the `(224, 2304)` development window. The two arms used the same 24 verified WFI09/F146 exposures, local ePSF training split, targets, masks and injection grid. The test is independent in detector area and stars, and shares the observing epochs. There were 861 evaluable trials out of 1,440 per method, with identical evaluable trial keys in both arms.

| Extraction | 1 h RMS | 2 h RMS | Blind 1% recovery | Fixed-timing recovery | Null alerts |
| --- | ---: | ---: | ---: | ---: | ---: |
| Standard PSF | 2.81% | 3.52% | 0 / 861 | 8 / 861 | 0 / 8 |
| Standard PSF with pointing/background correction | **2.75%** | **3.37%** | 0 / 861 | 4 / 861 | 0 / 8 |
| Centroid derivatives | 3.90% | 5.04% | 0 / 861 | 11 / 861 | 2 / 8 |
| Centroid derivatives with pointing/background correction | 3.52% | 4.25% | 0 / 861 | 3 / 861 | 0 / 8 |

With pointing and background correction in both arms, centroid freedom increased the two-hour scatter by 26%. The separate noise-calibration group also showed higher one- and two-hour scatter with centroid freedom. Eight searchable controls provide a limited test of the false-alert rate.

The centroid improvement failed to transfer, so the conditional contiguous Roman download did not run. Using this patch's standard PSF noise and assuming independent samples at a two-minute cadence, the model projects **0.68% depth uncertainty per fully sampled two-hour event** and **13 complete events** for 80% power at 1% depth. The modeled uncertainty target for a three-event search is about **0.33% per event**. These estimates describe a hypothetical cadence. The cached sample spans 21.21 hours and its median gap is 52.66 minutes.

Choose **calibrated TESS light curves with repeated-transit coverage** for the next search validation. An offline repeat of the existing Sector 2 control recovered WASP-18 b at 0.9415 days and 0.98% depth, with 28 sampled events over 27.41 days. This repeat checks reproducibility on one known planet. A blind candidate search still requires recovery and false-alert measurements on independent stars. Keep the standard pooled PSF as the Roman extraction baseline and use commissioning data to test crowded-field photometry.

Reproduce the patch runs with the [README commands](PROJECT_GUIDE.md#validate-centroid-correction-on-the-independent-lmc-patch). The 512-pixel screen is under `outputs/lmc-centroid-independent-screen/`, the simulation and event histories under `data/simulation/lmc-centroid-independent/`, the projection under `outputs/lmc-centroid-independent-budget/`, and the TESS repeat under `outputs/tess-transit-selection/`. The paired Roman run peaked at 1.00 CPU core and 896 MiB working memory. All analyses ran offline with the existing Docker caps and SQLite integrity checks passed.
