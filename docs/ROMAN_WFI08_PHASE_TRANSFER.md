# WFI08 phase sensitivity for source 212287

The [two-source analysis](discoveries/variable-stars/PERIODS_AND_BLEND_CHECKS.md) found a 10.067-hour WFI09 signal in source 212287. Its earlier WFI08 observations left cross-detector phase coherence unresolved. This follow-up tests how much of that uncertainty comes from the requirement that the entire target core be clean. It uses the 216 cached early WFI08/F146 stamps and archived late WFI09 photometry.

## Method

The mask census counts 62 visits with no masked pixels within 1.75 pixels of the predicted center. The other 154 visits contain 415 masked core samples, including 406 flagged only for a detected jump, eight with telegraph and do-not-use flags, and one with all three flags. These are flag counts, and the same detector pixel can appear in multiple visits. [Roman pixel data-quality flags](https://roman-datamodels.readthedocs.io/en/latest/roman_datamodels/datamodels/generated/roman_datamodels.dqflags.pixel.html)

The strict fit reproduces the archived WCS-centered PSF photometry. The partial-core fit keeps every valid strict measurement and can add a visit when its unflagged pixels retain at least 25% of the target template's squared PSF power and the alternate-PSF response is between 0.5 and 1.5. Both fits exclude all flagged pixels. They fit neighboring sources and a local background on native pixels at the same WCS positions. The alternate PSF uses a disjoint set of training stars.

The paired mask replay takes the four recovered visits nearest each clean visit in WCS subpixel phase. It transfers their masked core offsets onto the clean image and applies the same partial-core acceptance rule. This measures the flux change on identical exposures. The offsets are summarized first per clean visit because donor masks and measured pixels are reused.

The test locks the frequency, phase, and amplitude using WFI09 alone. The WFI08 scorer tests for a sine and cosine at that frequency, with a free phase and a separate constant flux baseline. Synthetic signals use the measured linear response to inserting the alternate PSF into native pixels with the actual masks. Explicit pixel insertion and refitting check the response on strict and recovered visits. The injection retains each visit's uncertainty and the observed sampling.

The recovery estimate samples 24 insertion phases. It enumerates time-block sign flips of the residuals after the fixed-frequency fit for 30-, 60-, and 120-minute blocks. It estimates a 5% threshold separately for each photometry arm and block duration. The threshold uses a strict exceedance rule so ties in the discrete null do not count as alerts. A screening target of 80% mean recovery at all three block durations was set before fitting the WFI08 data. These residual-based trials estimate conditional sensitivity on one source and one detector, with few independent blocks at the longer durations.

## Results

The WFI09 fit locked a period of 10.067052 h and a fractional flux semi-amplitude of 3.167% on 491 usable visits. The partial-core fit doubled the usable WFI08 count. The useful time span increased by about 15 minutes.

| WFI08 fit | Usable visits | Span | 30-minute recovery | 60-minute recovery | 120-minute recovery |
| --- | ---: | ---: | ---: | ---: | ---: |
| Strict core | 62 / 216 | 6.37 h | 12.7% | 14.8% | 12.0% |
| Partial core | 124 / 216 | 6.63 h | 10.4% | 8.7% | 18.2% |

Recovery is averaged over the 24 insertion phases. At the WFI09-predicted phase, the 30-minute sensitivity was 11.2% for the strict fit and 9.6% for the partial-core fit. The alternate PSF's median flux response was 0.55 and 0.60, respectively. Thirteen direct pixel insertions reproduced those measured linear responses to a relative error below \(1.5\times 10^{-14}\) of the inserted flux. The 120-minute null has four occupied blocks and 16 sign patterns, which limits interpretation of the estimates at that duration.

The paired replay accepted 139 of 248 mask transfers across 40 of the 62 clean visits. Imposing the recovered mask patterns on the same clean exposures lowered the median fitted flux by **16.4 percentage points of the clean WFI08 reference flux**. The 10th and 90th percentiles of the per-visit medians were −35.0 and −10.5 pp. The median difference between the real clean and recovered samples was −17.0 pp on the same scale. The paired result demonstrates that a difference of this size can arise from masking and the scene fit while the underlying exposure stays fixed.

The strict WFI08 fit returned a 4.33% free-phase semi-amplitude and a 30-minute block-tail fraction of 0.046. Its fitted phase was 0.291 cycles from the WFI09 prediction. The partial-core fit returned 0.79%, with a tail fraction of 0.973. The large paired-exposure bias and low injection recovery leave cross-detector phase coherence unresolved. Keep the original WFI09 candidate status.

## Fixed PSF-wing comparison

The fixed-wing fit uses an annulus centered on the predicted target position on each of the same 216 native detector images. It excludes the inner 1.75 pixels and includes radii through 15 pixels, with all flagged pixels masked. It uses the same empirical PSFs, neighbor components, and planar background model as the two reference fits. It requires the complete geometric annulus to fall in the stamp, at least 300 usable pixels, at least 25% of the unmasked template's squared power in the annulus, and an alternate-PSF flux response between 0.5 and 1.5.

The wing-only comparison uses the same late WFI09 frequency, phase, and amplitude freeze, injection phases, residual block sign flips, and strict-core flux normalization. The mask replay uses the same clean exposures and donor masks. For the matched mask comparison, a clean exposure and its donor mask must pass both the partial-core and fixed-wing replay fits. Flux changes are paired against the unmodified exposure fitted with the same method. A separate recovery comparison uses only the visits accepted by both methods.

### Results

The fixed-wing fit accepted 49 of the 216 planned visits across 6.50 h. The prior strict-core and partial-core arms reproduced their frozen results. Of the 248 transferred masks, 42 passed both the partial-core and fixed-wing replays across 11 clean exposures. On that matched set, the median of the per-visit flux changes was **−17.5 pp** with the partial-core fit and **0.0 pp** with the fixed-wing fit. The result tests sensitivity to the transferred core masks on that subset. Six explicit wing-fit pixel injections reproduced the linear flux response to within \(3.6\times10^{-15}\) of the injected flux.

| Visits used | Fit | 30-minute recovery | 60-minute recovery | 120-minute recovery |
| --- | --- | ---: | ---: | ---: |
| 124 accepted | Partial core | 10.4% | 8.7% | 18.2% |
| 49 accepted | Fixed wings | 24.0% | 68.6% | 69.8% |
| 45 shared | Partial core | 10.9% | 25.3% | 28.1% |
| 45 shared | Fixed wings | 27.9% | 63.9% | 54.7% |

The table reports mean recovery over 24 injection phases at 10.067052 h and 3.167% semi-amplitude. The increase on the 45 shared visits persisted when both methods used the same epochs. The fixed-wing fit stayed below the 80% recovery gate at every block duration. The 120-minute estimate again uses only 16 possible sign patterns.

The 49-visit wing curve favored the WFI09 phase to within 0.016 cycles, with a 5.33 pp semi-amplitude relative to the strict-core reference. Its median fitted flux was just 17.4% of that reference. The phase alignment merits further testing with a calibrated wing flux scale and independent comparison stars. The flux-scale discrepancy and incomplete recovery leave the cross-detector phase result provisional.

## Comparison-star wing calibration

This replay starts with the archived wing measurements and repeats them on the same 216 stamps. The first comparison pairs the wing and strict-core fluxes exposure by exposure. The next fits recurring neighboring detections in the wing region while preserving the target center, PSF templates, annulus, masks, and background model. This isolates the effect of adding source components.

Comparison-star positions come from six evenly spaced WFI08 stamps. The candidate list uses recurring detections at least 32 pixels from 212287, so comparison fitting windows exclude the target core, and at least four pixels from the nearest detected neighbor. Each selected star needs at least 12 paired wing and strict-core measurements, strict-core S/N above 10 in the paired visits, and at most 15% robust scatter in its strict-core flux. Alternating by distance from the target assigns calibration and holdout stars before scoring the target. These stars are disjoint for throughput fitting and evaluation. Some can have contributed to the original pooled empirical PSFs, so the check evaluates transfer of the gain across stars with the PSF held fixed.

The constant gain is the median of the calibration stars' paired wing-to-core ratios. The first per-visit attempt used the comparison wings and fell short on shared held-out measurements. The replay estimates visit-to-visit changes from the median strict-core flux relative to each calibration star's own strict-core baseline. It requires at least three calibration stars in a visit and checks the correction on the holdout stars' wing fluxes. The gain divides the target flux, uncertainty, and native-pixel injection response together. The propagated target errors are conditional on the estimated gain. A constant factor changes the flux scale and leaves the injection signal-to-noise ratio invariant. The per-visit arm can change recovery through the time dependence of the gain and the available visits. The shared-visit comparison separates those effects.

### Flux-scale diagnosis

On the 11 visits with both measurements, the original wing-to-core median was **14.8%**, with a 10th–90th percentile range of 11.2–20.9%. The 17.4% ratio across the separate samples therefore cannot be explained by visit selection. The wing coefficient already estimates total flux because the model PSF is normalized before the annulus is applied. On accepted visits the fit template put a median 45.9% of its total pixel sum into the usable annulus. The low fitted coefficient means the data support less flux projected onto those wings than the core-based fit predicts.

Adding 15 recurring detections to the two-component scene left the same 49 wing visits and changed the median wing flux by only +0.002 percentage points of the strict reference. On the 11 paired visits the expanded strict-core fit changed by a median +0.83% and the expanded wing-to-core ratio was 13.4%. This rules out the added neighbors as the main explanation in this test.

Seven of the 32 comparison stars passed the calibration cuts. Median paired wing-to-core ratios were **34.2%** on the four calibration stars and **20.5%** on the three held-out stars. The shared deficit points to a mismatch between the pooled PSF wings and the observed profiles. Its size varies by star. Dividing the original target fit by 0.342 raised its median to **50.8% of the strict-core reference** over all 49 wing visits and **43.3% of the paired strict-core flux** over the 11 common visits. The ensemble gain only partially calibrates 212287. The visit gains were available for 149 exposures and overlapped 30 accepted target wing fits. On held-out stars the median robust relative scatter rose from 37.2% to 41.0% after the visit correction. The constant gain is the better-supported reference for this experiment. The held-out sample is small, and the remaining target-specific mismatch is unresolved.

### Frozen 10.067-hour injection replay

Recovery is the mean over the same 24 phases at 3.167% fractional semi-amplitude. Each column uses the corresponding duration for the residual sign-flip blocks.

| Visits used | Wing fit | 30 min | 60 min | 120 min |
| --- | --- | ---: | ---: | ---: |
| 49 | Original, before or after constant gain | 24.0% | 68.6% | 69.8% |
| 49 | Expanded scene and constant gain | 26.3% | 60.1% | 55.7% |
| 30 shared | Original and constant gain | 33.4% | 47.0% | 82.3% |
| 30 shared | Expanded scene and constant gain | 29.1% | 35.4% | 70.8% |
| 30 shared | Expanded scene and visit gain | 26.7% | 31.9% | 68.8% |

The 82.3% result uses four occupied blocks and only 16 sign patterns. No arm reached the 80% gate at all three block durations. Twelve explicit insertions into real WFI08 pixels agreed with the projected alternate-template response to within \(3.6\times10^{-15}\) of the inserted flux. This validates the injection arithmetic. Both templates come from the same pooled training method, so the recovery estimates are conditional on their input wing profiles. The accepted exposures span 6.50 h, shorter than a full cycle. The WFI08 result remains insufficient to confirm cross-detector phase coherence for 212287.

## Reproduce

Run from the repository root. The runner reuses the pinned image with Docker networking disabled, 1.5 CPU cores, 2 GiB RAM and memory-plus-swap, one numerical thread, and read-only science mounts. Live work and SQLite logging go under `tmp/roman-lmc-two-leads/`.

```sh
run=$(date -u +%Y%m%dT%H%M%SZ)
bash scripts/run_roman_lmc_two_leads.sh wfi08-transfer "$run"
test "$(docker wait "$(cat "tmp/roman-lmc-two-leads/$run/wfi08-transfer.container")")" = 0
```

Use `wfi08-wing` in both commands to run the three-arm comparison with the same limits and inputs.

Use `wfi08-calibrate` to replay the comparison-star calibration. It also verifies the archived wing baseline in run `20261211T125248Z`.

Run `20261211T124305Z` is archived under `outputs/roman-lmc-two-leads/`. It contains the freeze, per-visit photometry, paired-mask replay, injection summaries, resource measurements, and SQLite ledger. All six archived files passed SHA-256 verification. SQLite returned `ok` from `PRAGMA integrity_check` with zero failed checkpoints. The sampled peak working set was 147 MiB and CPU use peaked at 0.98 cores.

Run `20261211T125248Z` archives the fixed-wing and matched-visit comparisons in the same layout. Its peak working set was 153 MiB and CPU use peaked at 0.98 cores. All six files passed SHA-256 verification and the SQLite ledger passed its integrity check.

Run `20261211T130820Z` archives the comparison-star selection, held-out gain check, per-visit photometry, scene diagnostics, freeze, injection results, resource measurements, and SQLite ledger. All eight archived files passed SHA-256 verification. SQLite returned `ok` with no failed events in the completed run. The reused image exited with status zero using `--network none`, 1.5 CPU cores, and 2 GiB RAM and memory-plus-swap. Peak working set was 153 MiB and CPU use peaked at 1.07 cores.
