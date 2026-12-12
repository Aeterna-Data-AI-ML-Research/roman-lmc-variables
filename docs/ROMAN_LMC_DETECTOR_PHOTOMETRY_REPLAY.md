# Dataset M detector photometry replay

The WFI01–03 replay used the existing 438 F146 search visits and all 90 scored development stars. The three detectors cover different LMC patches on the same visit clock. The run used the certified Docker image with 1.5 CPU cores, 2 GiB memory and memory-plus-swap, one numerical thread, and network disabled. The frozen archive was mounted read-only. No files were downloaded.

## Source of the excess scatter

The frozen aperture divided the neighbor-subtracted pixel flux by the pooled PSF's predicted aperture throughput. This normalization changed strongly with subpixel position. Direct native-pixel measurements using the same weighted 3-pixel WCS aperture and local planar sky, without the model throughput normalization, were much steadier on the same usable visits.

| Detector | Stars with retained pixels | Original matched scatter | Direct aperture scatter | Median centroid offset |
| --- | ---: | ---: | ---: | ---: |
| WFI01 | 5 | 14.00% | 0.59% | 0.180 px |
| WFI02 | 6 | 2.66% | 0.48% | 0.183 px |
| WFI03 | 5 | 8.79% | 0.41% | 0.182 px |

The median correlation of adjacent flux changes between different stars was −0.04 on WFI01, 0.20 on WFI02, and 0.05 on WFI03. Dividing by a common gain from unscored stars changed median scatter from 13.24% to 13.44% on WFI01, 2.61% to 3.08% on WFI02, and 9.00% to 8.61% on WFI03. Median absolute correlations with local sky changes were at most 0.19 on the retained stars. Recentring the aperture yielded 0.62%, 0.49%, and 0.52% scatter, respectively, on the same retained visits. These controls point to the phase-dependent photometric normalization as the dominant tested cause of the extra scatter. WFI01 flux changes correlated at 0.995 with the stored alternate-PSF response. WFI03 instead showed a strong phase-dependent ratio between the direct aperture and archived flux. The stored alternate response alone did not track its noise.

## Correction and paired 1% replay

The calibration fits the log of the direct-to-archived aperture flux ratio against the projected detector pixel phase. Each of five quiet reference stars was left out when evaluating its own correction. Calibration selection used the median residual of this flux ratio and had no access to injection scores. WFI01 and WFI02 selected a fourth-order two-dimensional Fourier model with the archived alternate response as an extra predictor. WFI03 selected the phase model alone. The extraction and correction are development results on these three fields.

All 90 original stars, clean-visit masks, trial periods, durations, epochs, search thresholds, and vetoes were preserved. The archive retains native stamps for 16 stars and extracted flux, formal errors, and native-pixel injection responses for all 90. The direct apertures on the 16 retained stars diagnose the correction. The full replay multiplies the archived linear flux operator and its errors by the fixed phase correction, transforms its archived native-pixel injection response by the same factor, and keeps the original pixel-subtraction amplitudes. The replay does not require re-extracting 90 sets of pixels. The original native subtraction parity tests establish the archived responses. The same injected dip changes the corrected curve by the original aperture response scaled by the fixed correction.

| Detector | Median scatter before → after | Covered blind recovery before → after | All scheduled recovery after | Exact-ephemeris recovery before → after | Raw alerts before → after | Vetted transit alerts before → after |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| WFI01 | 13.24% → 1.51% | 0 → 66,211 / 120,705 (54.85%) | 46.60% | 0.11% → 85.93% | 0 → 3 | 0 → 3 |
| WFI02 | 2.61% → 0.53% | 3 → 101,829 / 121,138 (84.06%) | 71.67% | 9.01% → 94.18% | 1 → 3 | 0 → 0 |
| WFI03 | 9.00% → 0.72% | 0 → 97,152 / 120,617 (80.55%) | 68.38% | 0.36% → 95.64% | 0 → 1 | 0 → 1 |

The paired replay recovered 265,192 of 362,460 covered trials (73.16%) and 265,192 of 426,240 scheduled trials (62.22%). The original three recoveries were all retained. Median depth uncertainty per visit sequence fell from 1.516 to 0.161 percentage points on WFI01, from 0.630 to 0.129 on WFI02, and from 1.734 to 0.136 on WFI03. Trial phases that share a star and observing times are correlated.

Four out of 90 unmodified stars passed the transit vetoes, compared with zero before correction. The three raw WFI02 alerts were routed to periodic review by the harmonic veto. Across the three detectors, periodic flags rose from one to seven. WFI01 source 102477 and WFI03 source 80941 repeated under all three tested alternative phase calibrations. WFI01 sources 89455 and 89323 repeated under one of three. The original archive retained no native stamps for these four alerts. Their classification and sky localization remain open. The 4/90 alert rate exceeds the 1% release gate. Recovery on WFI02 and WFI03 cleared 80% on development data.

## Reproduce

Run from the repository root with the APFS staging image mounted at `/Volumes/RomanSweep`.

```sh
run=20261211T134603Z
replay=20261211T230106Z
bash scripts/run_roman_lmc_detector_replay.sh diagnose "$run" "$replay"
bash scripts/run_roman_lmc_detector_replay.sh calibrate "$run" "$replay"
bash scripts/run_roman_lmc_detector_replay.sh replay "$run" "$replay"
bash scripts/run_roman_lmc_detector_replay.sh audit "$run" "$replay"
```

The outputs are in `/Volumes/RomanSweep/archives/photometry-replay/20261211T230106Z/`. The original sweep SQLite ledger at `/Volumes/RomanSweep/work/20261211T134603Z/progress.sqlite3` contains all four stages. The replay peaked at 263 MiB of working-set memory and approximately one CPU core. All 118 archived file hashes verified, and both the live ledger and the archived `replay.sqlite3` snapshot passed SQLite integrity checks.
