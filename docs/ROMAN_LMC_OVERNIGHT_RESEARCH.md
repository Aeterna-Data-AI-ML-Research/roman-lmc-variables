# Overnight Roman LMC research

10 December 2026, Asia/Jerusalem

The work started at 22:00 and had a five-hour ceiling. It used the 438 previously verified WFI09/F146 visits and retrieved no exposures. The detached containers reused the pinned Docker image with networking disabled, 1.5 CPU cores, 2 GiB memory and memory-plus-swap, and one numerical thread. The host sleep inhibitor was bound to the analysis container's lifetime. Each job logged stage status and resource use to its own SQLite ledger, then verified the archived results.

## Source 7751 and its neighbors

The overnight pipeline fit the existing 122.95-minute frequency to native detector pixels with 7751 and neighbors 7810, 7738, and 7769 estimated jointly. It replayed both archived PSFs and measured the signal on 255 visits in the held-out segments. The two PSFs yielded 1.46% and 1.40% semi-amplitude in units of the target's median light. The fitted responses of the three neighbors were below 0.12% in the same units. Injecting the alternate PSF into actual pixels verified the cached joint response to numerical precision. The median response to variability injected at the target was 1.005, and the absolute median coupling from each fitted neighbor into the target was below 0.005.

The nominal target p-values were 0.00376 and 0.0105. Circular shifts within observing segments gave empirical p-values of 0.234 and 0.270, and exact whole-segment sign flips gave 0.367 and 0.422. The phase evidence is therefore sensitive to assumptions about the null. The joint fits favor the target over the three modeled neighbors in amplitude. They leave the coherent period and astrophysical classification provisional.

## Dense controls and ML

The expanded cohort used 58 unmodified stars in 25 stamp footprints. The code selected them using only the archived discovery scores and detector geometry. At the study frequency, neither native PSF nor aperture photometry triggered any alert among the 58 controls. The one-sided 95% binomial upper bound is 5.03% under independent stars. The controls share visits and some share a detector stamp.

The reference-only model tested linear and nonlinear ridge regression on pixel phase, pointing, sky, and pixel masks. With the original seven references, both models worsened held-out photometry. With the expanded control cohort, the best nonlinear model reduced median held-out RMS from **4.05% to 3.83%**, a **5.4% improvement** with a whole footprint and time segment held out. In the paired response simulation for 7751, nominal recovery at 1.38% semi-amplitude rose from 67.4% to 70.5%. These trials shift 7751's own measured residuals and use a nominal F cutoff. They are neither independent controls nor a discovery release test. The model comparison is limited to this cached field and stamp selection.

A separate covariance check compared white noise with exponential correlations at six, 15, and 40 minutes. The stamp-held-out likelihood selected white noise in this grid for all 58 controls. This does not establish white noise for 7751. In the matched-frequency light-curve injections on the controls, mean recovery was **33.1% at 1%**, **55.1% at 1.38%**, and **79.6% at 2%** semi-amplitude. Those simulations use an exact known period and a nominal p-value. They measure sensitivity to sinusoids.

## Blind transit benchmark

The benchmark injected time-series dips into the two photometry arms using the same valid visits of each control star. It scanned 2.5–7 hour periods, 15–60 minute durations, and 32 trial phases. The three-event coverage rule requires two half-covered visits per event and ten out-of-transit visits. A recovery needs a quiet original curve, an alert above threshold, a period match within 0.126 hours, and at least 50% overlap with the true event mask.

The blind alert threshold is the 99th percentile of segment-shifted peak scores from all other stamp footprints. The known-ephemeris control calibrates a separate threshold on fixed-template scores using those same disjoint footprints. These are time-series injections rather than new native-pixel transit injections. The 58 stars give a limited bound on the raw false-alert rate.

Of 18,560 trials per depth and method, 15,116 (81.4%) met the three-event coverage requirement. All methods used the same visits and injected phases.

| Photometry | Depth | Blind recovery, covered trials | Recovery at the known ephemeris | Alerts on unmodified controls |
| --- | ---: | ---: | ---: | ---: |
| Native joint PSF | 1% | 82 / 15,116 (0.54%) | 2,415 / 15,116 (16.0%) | 1 / 58 |
| Native joint PSF | 2% | 819 / 15,116 (5.42%) | 6,264 / 15,116 (41.4%) | 1 / 58 |
| Weighted aperture | 1% | 24 / 15,116 (0.16%) | 3,195 / 15,116 (21.1%) | 2 / 58 |
| Weighted aperture | 2% | 790 / 15,116 (5.23%) | 8,648 / 15,116 (57.2%) | 2 / 58 |

The median formal error in the exact-depth fit was 2.57 percentage points for native joint PSF and 1.90 for weighted aperture. None of these 58 controls had a median formal per-visit error below 1%. Supplying the period and event times improved recovery substantially, but the recovered fraction still fell short of the 80% gate. The raw alert upper bounds are 7.92% and 10.46% under independent stars. The next sensitivity test needs a brighter unsaturated control cohort with measured sub-1% visit precision. The dense cadence alone did not make these data adequate for a 1% discovery search.

## Reproduction

```bash
bash scripts/run_roman_lmc_night.sh --seconds 18000 --trials 20000
bash scripts/run_roman_lmc_night.sh --seconds 18000 --continue-from 20261210T200512Z --transits-only
```

`--continue-from` verifies the input archive's checksums. Supply the time remaining in the work window when continuing an already active research window. The separate working and result folders live under `tmp/roman-lmc-night/` and `outputs/roman-lmc-night/`. Each working folder has a `container` file, a live SQLite ledger, and resource samples. The corresponding output folder has a verified summary, the SQLite snapshot, score tables, and `SHA256SUMS`.

The completed native, control, and ML stages are in run `20261210T200512Z`. Run `20261210T200714Z` contains the covariance check and run `20261210T201057Z` contains the final transit benchmark. All three archived SQLite ledgers passed integrity checks and all 24 manifest artifacts passed SHA-256 read-back. The stages finished before the five-hour deadline and their containers exited. Peak measured working memory for these three runs was 386 MiB and peak CPU was 1.00 core.
