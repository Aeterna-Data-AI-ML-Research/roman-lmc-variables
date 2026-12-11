# Roman LMC jackknife and micro-stamp follow-up

10 December 2026

## Leave-one-visit-out checks

The offline replay reproduced the archived F statistic p-values for all 11 repeat flags. Each fold removed one usable visit, recomputed the differential calibration and comparison-star F statistic, and rebuilt the independent difference stamp without the deleted exposure. The original `0.0004237` threshold and localization rules were retained. All 11 passed both checks with visit `0101802001001001001` removed.

| Target | F and independent stamp passes | Decision before acquisition |
| --- | ---: | --- |
| WFI09 development 1041 | 20/20 | Retain |
| WFI09 development 4732 | 20/20 | Retain |
| WFI09 development 7751 | 19/19 | Retain |
| WFI09 development 9235 | 20/20 | Retain |
| WFI09 fresh 2986 | 23/23 | Retain as the predeclared period target |
| WFI09 fresh 5194 | 22/23 | Hold for more evidence |
| WFI09 holdout 1230 | 21/21 | Retain |
| Development correlation group 959, 3428, 3712, 6804 | 80/80 | Keep in correlated-signal review |

For 5194, removing visit `0101802001001001136` raised the F p-value to **0.790** even though the independent stamp still favored the target. It was excluded from the new acquisition. The four correlated sources survived all deletions, so one shared outlier does not explain their discovery trend.

For the four correlated stars, four contiguous-fold pixel-phase forecasts had held-out `R²` from −1.02 to 0.021. Displacement along and across the brightest fitted neighbor's axis gave negative held-out `R²` for all four. The sources stayed on four different physical 128-column readout channels. Their 3-pixel apertures remained within their respective channels. The smallest boundary separation was 4.25 pixels for 6804. These tests leave the source of the shared trend unresolved. [Roman WFI readout geometry](https://roman-docs.stsci.edu/roman-instruments/the-wide-field-instrument/description-of-the-wfi)

## Point-to-point noise and coherent scale

Use the robust scatter of adjacent fractional differences divided by √2 for point-to-point noise, with gaps capped at five minutes. Eight candidates have only two adjacent pairs, so the audit records those scatters as unmeasurable. The other three have only three pairs. Their provisional scatter estimates are 2.24% for 2986, 0.07% for 5194, and 7.13% for 1230. The small pair counts limit their precision.

Separately record the signed median flux shift between the two PSF models as a coherent scale diagnostic, and the robust scatter around that shift as time-variable disagreement. Among the six retained sources, coherent shifts range from −1.32% to +2.91%, and residual PSF disagreement ranges from 0.75% to 4.73%. A time-constant multiplicative scale cancels in normalized light curves. These model differences estimate the effect of PSF choice, so the F test retains its original per-visit uncertainties.

## Cached counterpart evidence

Propagate Gaia positions to 2026.91 where both proper-motion components are available. The closest associations are **7751** with Gaia DR3 `4658273219493264896` at **0.013 arcseconds** and **9235** with `4658273258139125760` at **0.030 arcseconds**, with G magnitudes 20.37 and 20.36. The payload lacks astrometric errors, parallaxes, and BP−RP, so optical colors and statistical LMC membership remain unclassified. No retained candidate has a VMC source within the 0.15-arcsecond association threshold. The report includes the wider VISTA `YJKs` matches with photometric flags and distances for blend review.

## Predeclared source 2986 test

The primary frequency band was frozen before acquiring any new science pixels. It is **0.95745–1.59575 cycles per hour**, derived from the 47.00-minute discovery period and 1.5667-hour discovery baseline. Compare a constant against one shared sinusoidal frequency with an independent intercept and phase per segment. The two longest official segments both must have at least 18 usable measurements, two cycles of time coverage, and at least six of eight sampled phase bins. The global lobe-corrected cutoff is `0.01`, with nominal `p < 0.05` at the joint frequency in each segment as a consistency check. The folded box-versus-sine comparison is exploratory.

The 438 candidates come from 12 late-block segments. The 5.97-hour and 4.14-hour segments contain 160 previously unused visits in total. The calibrated WCS checks each source against a 27-pixel center margin. The cutoff allows a 51 × 51 stamp and a two-pixel registration margin. The header and stamps preserve the WCS, integer origin, and native science, ERR, and DQ types. All locally archived visit IDs are excluded from the new test.

S3 range responses are bound to the verified object size and ETag. The decoder reads only the ASDF compressed blocks needed for the requested detector rows. A local full-file parity check matched all 12 test planes exactly across four detector positions. The pilot needed PSF-wing photometry for the reference stars because flagged reference cores could leave too few calibrators. The target apertures keep their original quality flags and neighbor subtraction. The revised pilot calibrated all three available 2986 measurements. The frozen period-gate smoke test recovered a signal with independent phases and rejected noise and a missing-segment case. [ASDF binary block layout](https://www.asdf-format.org/projects/asdf-standard/en/latest/file_layout.html)

## Initial fit and secondary holdout

All 438 WFI09 exposure headers passed the target-level footprint check after one metadata retry. The smallest distance from 2986's center to a detector edge was 744 pixels, exceeding the 27-pixel cut by a wide margin.

The initial priority fit used 154 of the 160 new visits in the two long runs. Source 2986 had 42 and 104 usable measurements across 1.81 and 4.05 hours. The best sinusoid in the frozen lobe was 46.45 minutes, with a lobe-corrected `p = 1.0`. The respective consistency p-values were 0.077 and 0.340. Periodic repetition at the discovery frequency did not pass the predeclared test.

Four other signals crossed the exploratory `p < 0.01` screen in the priority data. Freeze those frequencies before performing photometry on any later segment for the secondary test. Use an exact fixed frequency and a common phase across the held-out visits, with a separate constant flux level in each segment. Require at least three segments with eight usable observations each, 35 usable observations in total, a familywise cutoff of `0.0125`, and `p < 0.05` after dropping any one held-out segment. The locked periods are 120.93 minutes for 4732, 115.72 minutes for 9235, 122.95 minutes for 7751, and 70.26 minutes for 1230. Only a coherent repeat proceeds to a segment-held-out box-versus-sine comparison.

## Completed acquisition and period results

All **438 visits** were recovered after retrying eight failed reads. Each contains 26 native stamps covering the six retained targets and 20 reference stars, giving **11,388 stamps**. Verified compressed stamp files total 139.1 MiB. The staging directories use about 329 MiB on the external volume including WCS headers, file allocation overhead, and per-visit checkpoints. The successful range receipts account for 27.91 GiB transferred because a native row can require decoding an entire ASDF compression chunk. No full detector frames were retained.

The final primary fit gave 2986 **45 and 106** usable visits in the two segments. The best lobe period was **45.96 minutes**, with global lobe-corrected `p = 1.0`. The two consistency p-values were 0.0263 and 0.346. Source 2986 remains a phase-free variable candidate.

| Frozen secondary target | Period (minutes) | Usable visits in later segments | Fixed-frequency p | Largest p after removing one segment | Decision |
| --- | ---: | ---: | ---: | ---: | --- |
| Development 4732 | 120.93 | 248 | 0.0260 | 0.471 | No coherent repeat |
| Development 9235 | 115.72 | 252 | 0.966 | 1.000 | No coherent repeat |
| Development 7751 | 122.95 | 255 | 0.0000349 | 0.0375 | Coherent period candidate |
| Holdout 1230 | 70.26 | 223 | 0.000339 | 0.602 | Sensitive to one segment |

For **7751**, the coherent fit gives **1.38% fractional semi-amplitude**. It stays below the fixed-frequency p cutoff in every leave-one-reference-out calibration, and six of seven calibrations also pass every leave-one-segment cut. The calibration omitting reference 861 fails that last condition. None of the seven held-out references shows a coherent repeat at the locked period. The sine gives a smaller predictive residual than a box in seven of ten held-out segments, with a summed held-out box-minus-sine chi-square of 10.83. That supports a smoother profile in this data and leaves the physical classification open. The aligned Gaia counterpart lacks a secure optical/NIR color or LMC membership determination in the cached payload.

The dense cadence allows a more informative point-to-point comparison. Source 2986 has **2.69%** point-to-point scatter over 393 close pairs. The coherent candidate 7751 has **2.20%** over 374 pairs. Both include source variability and any residual instrumental noise. The other held-out target light curves, nominal p-values, exact segment omissions, reference tests, and morphology scores are retained in the archived JSON and CSV.

## Reproduction

```bash
bash scripts/run_roman_lmc_discovery.sh audit jackknife
bash scripts/run_roman_lmc_discovery.sh audit micro-plan
bash scripts/run_roman_lmc_discovery.sh audit micro-headers
bash scripts/run_roman_lmc_discovery.sh audit micro-acquire
bash scripts/run_roman_lmc_discovery.sh audit micro-fit
bash scripts/run_roman_lmc_discovery.sh audit micro-secondary-plan
bash scripts/run_roman_lmc_discovery.sh audit micro-acquire --all-segments
bash scripts/run_roman_lmc_discovery.sh audit micro-fit
bash scripts/run_roman_lmc_discovery.sh audit archive
```

The pinned image runs every stage with 1.5 CPU cores, 2 GiB of memory and memory-plus-swap, and one numerical thread. The header and acquisition stages use networking. The native arrays and associated WCS files remain in the project staging directory at `tmp/roman-lmc-discovery/repeat-audit/`. Replay checks their checksums. The results, manifests, and SQLite snapshot are archived under `outputs/roman-lmc-discovery/repeat-audit/` without duplicating the native arrays.

The recorded secondary freeze is reused on the full replay. To reproduce its original creation from scratch, fit the priority acquisition before analyzing any later light curves, run `audit micro-secondary-plan`, and then fit on the all-segment manifest.

All 438 native stamp and WCS checksums passed the final photometry replay. The archived SQLite database passed `PRAGMA integrity_check`, and 62 report and ledger artifacts passed SHA-256 read-back.
