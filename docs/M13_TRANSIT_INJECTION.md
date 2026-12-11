# Native-pixel 1% transit injection on M13

9 December 2026

The experiment uses the same 12 real WFI14/F146 Level 2 exposures from program 1055 and the previously selected 512 × 512 outer patch at reference pixels `(3104, 224)`. The 16.63-hour span is sampled about every 1.5 hours. This is a sensitivity test for this patch and cadence. [Outer-patch PSF benchmark](M13_LOCAL_PSF.md)

## Experiment

The sample consists of the 40 stars in the 20 archived blend pairs plus 20 isolated sources sampled across brightness ranks. The fitted scene includes the other component of each blend and nearby sources and sky. The local focus-aware PSF and throughput calibration are rebuilt with the test stars excluded. The injection template comes from disjoint stars, with the same small ±0.08 pixel centroid perturbation as in the earlier injection benchmark.

Each target receives an exposure-integrated, 1%-deep box transit at periods of 4, 6, 8, 10, and 12 hours, with durations of 1 or 2 hours and 12 phases. These periods include deliberately rapid repeats to probe the cadence. The signal is subtracted from the unflagged native pixels in each affected exposure before extracting the modified flux. The independent injection template is normalized over the full stamp before masking. The calculation uses the cached weighted linear fit with a fixed PSF, neighboring-source design, sky design, and noise model. A direct refit on a modified native image checks that the cached calculation gives the same flux. The real noise and time variability are preserved, with no extra photon-noise realization or detrending applied.

The blind scan searches periods from 4 to 12 hours in 0.125-hour steps, both durations, and 48 phases. It fits a one-sided dip against a constant baseline using residual-inflated uncertainties and the local calibration floor. The per-light-curve threshold is 1% after a Bonferroni adjustment for distinct sampled transit templates. A recovery requires an alert from the injected curve, no alert from its matched unmodified curve, and at least 80% overlap between the predicted and injected in-transit visit sets. This tests recovery of the sampled event. Sparse cadence can leave the underlying period ambiguous.

The coverage gate requires six quality-passing visits, including two at least half in transit and four out of transit. Photometry quality is established on the unmodified measurements and held fixed for the paired experiment. The control run searches the same unmodified curves with the same templates. An additional fixed-ephemeris test scores the injected and unmodified curves at the exact injection timing. The control windows repeat on the same stars, so the blind false-alert denominator is the number of searched control light curves.

## Results

**The search recovered zero 1% transits, including when the injected ephemeris was supplied.** Of 7,200 trials, 6,780 overlapped at least one native exposure and 1,619 (22.5%) passed the Roman measurement and transit-coverage gates. In 4,904 trials, no quality-passing visit was at least half in transit. The 1,619 evaluable trials repeat at different phases and periods on 19 distinct stars.

| Group | Targets | Injection trials | Evaluable | Blind recoveries | False alerts on searched controls |
| --- | ---: | ---: | ---: | ---: | ---: |
| Blended | 40 | 4,800 | 573 | 0 | 0 / 7 |
| Isolated | 20 | 2,400 | 1,046 | 0 | 0 / 12 |
| Total | 60 | 7,200 | 1,619 | 0 | 0 / 19 |

There were 587 evaluable one-hour trials and 1,032 two-hour trials. At the exact injection timing, no matched unmodified control window triggered either. The 19 searched control curves provide limited evidence about the false-alert rate. The unmodified stars and trial windows share the same visits, and adjacent phase trials are correlated.

The median difference between injected and unmodified flux at the true ephemeris retained 100.7% of the input transit depth. This paired difference measures how much of the signal passed through the photometry. A standalone detection still had to distinguish the dip from real scatter. The median gain in fixed-ephemeris signal-to-noise was only 0.23 and the maximum gain was 0.34, with the 3.43% fractional uncertainty floor used for detection. Both coverage and sensitivity limited this experiment.

## Reproduction

Use the [Docker commands](PROJECT_GUIDE.md#inject-1-transits-into-native-m13-pixels) with 1.5 CPU cores, 2 GiB of memory, no additional swap, and no network. Inputs are mounted read-only. Simulation outputs are under `data/simulation/m13-transits/`. The first attempt was stopped before running trials to hold the additional isolated test stars out of PSF training and calibration. The second attempt stopped on an array shape error in the exposure integration. The corrected run passed a deterministic constant-light-curve and 1% dip smoke check inside Docker. It also verified that the cached native-pixel extraction agreed with a full image refit to within `3.56e-10` flux units on the test stamp. Run 3 completed all 60 target stages and the SQLite integrity check returned `ok`. Peak measured use was 1.00 CPU core and 412 MiB working memory.

## Depth sweep

The paired sweep repeated the 1% baseline and added 2%, 5%, 10%, and 20% dips. The stars, period and duration grid, exposure-integrated phases, PSF, measurement cuts, uncertainty floor, and detection thresholds were shared across depths. The 7,200 baseline trial rows reproduced the original results, and the unmodified control CSV was byte-identical. Each depth had 1,619 evaluable trials, including 573 blended and 1,046 isolated trials. The full 36,000 trial rows repeat on 60 target stars.

| Depth | Blind recovered / evaluable | Blind recovered / all trials | Exact ephemeris recovered / evaluable |
| --- | ---: | ---: | ---: |
| 1% | 0 / 1,619 (0%) | 0 / 7,200 (0%) | 0 / 1,619 (0%) |
| 2% | 0 / 1,619 (0%) | 0 / 7,200 (0%) | 0 / 1,619 (0%) |
| 5% | 0 / 1,619 (0%) | 0 / 7,200 (0%) | 19 / 1,619 (1.2%) |
| 10% | 6 / 1,619 (0.4%) | 6 / 7,200 (0.08%) | 707 / 1,619 (43.7%) |
| 20% | 1,017 / 1,619 (62.8%) | 1,017 / 7,200 (14.1%) | 1,449 / 1,619 (89.5%) |

**20% was the only tested depth that reached the pilot’s 80% recovery target when the ephemeris was supplied and enough visits were usable.** No tested depth reached that target in the blind search. At 20%, the blind search generated 1,038 alerts, including 21 with insufficient overlap with the injected in-transit visits. It recovered 336 of 587 evaluable one-hour trials and 681 of 1,032 two-hour trials.

The shared controls produced **0 false alerts in 19 searched light curves**, and **0 alerts in 1,619 matched fixed-ephemeris windows**. These control counts apply to every depth. The windows reuse the same 19 stars and 12 exposures. The empirical false-alert rate is poorly constrained by this sample.

The sweep keeps the observed pixel noise and fit-quality gates fixed, including for 20% dips. These results measure the recovery of these injected signals on this cadence. They do not establish a continuous depth threshold or the recovery fraction of a longer observing campaign.

Reproduce with the [depth-sweep command](PROJECT_GUIDE.md#compare-transit-depths). The results are under `data/simulation/m13-transit-depths/`. SQLite recorded 60 target stages, five depth summaries, and the direct native-image refit check at 20%. The refit agreed with the cached extraction to within `7.12e-9` flux units. SQLite integrity returned `ok`. Peak measured CPU usage was 1.00 core and peak working memory was 449 MiB.
