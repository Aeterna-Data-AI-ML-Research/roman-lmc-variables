# M13 1% transit recovery across eight visits

9 December 2026

The previous 24-frame sample added near-10-minute sampling within one WFI14/F146 visit. The expanded sample adds four exposures from each of the other seven undithered visits in the same November M13 epoch. These exposures fill gaps across the original observing window and use the same outer 512 × 512 patch at reference origin `(3104, 224)`. [Prior 24-exposure benchmark](M13_CADENCE_PROBE.md)

The archive stream writes into the project workspace's `tmp/m13-cadence-spread/`. A separate offline pass validates the file, filter, detector, visit, and complete reference-patch footprint before publication to `data/m13-cadence-spread/`. The original 12-frame manifest and the earlier probe inventory are inputs.

The paired benchmark uses the same 60 stars, 7,200 exposure-integrated 1% injections, frozen visit quality cuts, and search rules. The local PSF, registration, and throughput are shared by the 52-frame run and its 24-frame subset. The previously saved 24-frame result was trained separately and remains an external comparison. The noise comparison takes the median per-star relative scatter across controls searchable in both cadence selections. [Injection and detection criteria](M13_TRANSIT_INJECTION.md)

Use the [reproduction commands](PROJECT_GUIDE.md#add-coverage-across-the-other-seven-m13-visits) with the existing 1.5 CPU, 2 GiB memory, and one numerical thread limits. Analysis runs offline. Archive outputs and SQLite history are under `outputs/m13-cadence-spread/`. The injection and control tables and simulation SQLite history are under `data/simulation/m13-transits-spread/`.

## Verified archive coverage

All 28 exposures cover the full reference patch. The new products total 5.43 GiB and were staged underneath `/Volumes/pics/kaggle/roman/tmp`. Their verified metadata and checksums are in `outputs/m13-cadence-spread/archive_probe.json`. The archive SQLite database passed its integrity check.

| Time sampling | Previous 24 exposures | Expanded 52 exposures |
| --- | ---: | ---: |
| Time span | 16.63 h | 16.63 h |
| Longest gap | 92.53 min | 35.08 min |
| Median gap | 9.57 min | 19.15 min |

Most of the short gaps in the 24-exposure sample were concentrated in the one dense visit. Adding observations across the other seven visits reduced the longest gap across the observing window.

## Paired 1% recovery and noise

| Metric | 24 timestamps from the shared fit | All 52 timestamps |
| --- | ---: | ---: |
| Evaluable trials | 1,877 / 7,200 (26.1%) | 2,341 / 7,200 (32.5%) |
| Blind recoveries | 0 / 1,877 | 0 / 2,341 |
| Recoveries with exact transit timing | 0 / 1,877 | 2 / 2,341 |
| Blind alerts on unmodified controls | 0 / 20 | 0 / 20 |
| Median usable visits across the 20 matched controls | 24 | 51 |
| Median per-star relative RMS across those controls | 2.34% | 2.25% |
| Median per-star robust relative scatter (scaled MAD) | 2.32% | 2.39% |
| Median per-star relative uncertainty per usable exposure | 6.50% | 6.50% |
| Median gain in signal-to-noise at the injected timing | 0.269 | 0.395 |

The expanded cadence made a net 464 additional trials evaluable. The paired noise estimates give little evidence of an improvement in individual-exposure precision. The extra usable samples increased the signal-to-noise of a 1% dip by about 47% in the fixed-timing comparison. Both exact-timing recoveries were injections into source 265 under different phase and period settings. The only exact-timing alert in 2,341 unmodified windows also came from source 265. The sample did not recover any blind 1% transit. Trial phases reuse the same stars and visits.

The archived standalone 24-exposure benchmark yielded 1,908 evaluable trials and zero detections with exact timing or in the blind search. The matched 24-frame subset here uses the 52-frame PSF and calibration and supplies the controlled comparison.

The offline transit run peaked at 1.00 CPU core and 781 MiB working memory. A direct refit of changed native pixels agreed with the cached extraction to within 2.9e-13 flux units. Both the archive and analysis SQLite databases passed integrity checks.

## Depth sweep on 52 exposures

The same offline command also ran with `--depths 0.02 0.05 0.10 0.20`. It scored 7,200 trials per depth across the same 60 target stars. The original 12-exposure sweep used an independently trained PSF and had 1,619 evaluable trials per depth. The paired 24-frame subset uses the 52-frame photometry fit and had 1,877, while the full 52-frame set had 2,341.

| Depth | Blind recoveries, original 12 | Blind recoveries, paired 24 | Blind recoveries, all 52 | Fixed-timing recoveries, all 52 |
| --- | ---: | ---: | ---: | ---: |
| 2% | 0 | 0 | 0 | 7 |
| 5% | 0 | 0 | 1 | 771 |
| 10% | 6 | 83 | 795 | 2,010 |
| 20% | 1,017 | 1,417 | 2,058 | 2,274 |

At 20% depth the expanded blind search recovered 87.9% of evaluable trials, compared with 62.8% in the original sweep and 75.5% in the paired 24-frame subset. This is the first tested depth to reach the 80% target among evaluable trials. Recovery over all 7,200 trials at that depth was 28.6%. The 10% blind recovery improved to 34.0% of evaluable trials, and exact timing raised it to 85.9%.

The shared controls generated zero blind alerts in 20 searchable light curves. Results and SQLite progress are in `data/simulation/m13-transit-depths-spread/`. The run peaked at 1.00 CPU core and 806 MiB working memory, used the same Docker caps, and kept scratch files under `tmp/m13-spread-depths/`. SQLite integrity returned `ok`.
