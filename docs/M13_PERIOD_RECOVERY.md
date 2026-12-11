# Published short-period variables on WFI14

9 December 2026

The experiment used the same 12 WFI14/F146 Level 2 exposures from program 1055, spanning 16.63 hours. A 512 × 512 patch at reference pixels `(1728, 2272)` contains four published variables. The patch was selected from the catalog coordinates and unflagged pixel coverage before fitting the light curves. The reference is exposure `0105502001001012001_0035`. [Clement’s M13 catalog](https://www.astro.utoronto.ca/gccat/cat/C1639p365)

| Target | Type | Fixed period (days) | Source |
| --- | --- | ---: | --- |
| V36 | RR Lyrae, first overtone | 0.3044 | [Clement’s compilation](https://www.astro.utoronto.ca/gccat/cat/C1639p365) |
| V46 | SX Phoenicis | 0.052186 | [Deras et al., Table 2](https://doi.org/10.1093/mnras/stz642) |
| V48 | Contact binary | 0.223 | [Pietrukowicz and Kałużny, Table 3](https://acta.astrouw.edu.pl/Vol54/n1/pap_54_1_2.pdf) |
| V56 | SX Phoenicis | 0.024140 | [Deras et al., Table 2](https://doi.org/10.1093/mnras/stz642) |

## Measurement and recovery criteria

The script registers the native images locally and trains low- and high-focus PSFs from isolated stars in this patch, then interpolates between the two PSFs using the per-visit focus indicator. It excludes all catalog positions and nearby stars within 20 pixels from training, profile validation, and calibration. Targets with a unique detected centroid within 1.4 pixels use that component. The remaining targets use forced photometry at their catalog positions. The fit models the target, neighboring stars, and background together, with flagged detector pixels masked in every fit.

A visit requires at least 25 unflagged pixels within four pixels of the fitted position, a valid positive flux and uncertainty, and local reduced χ² below 15. The original strict test additionally requires zero flags across the entire 7 × 7 core. A diagnostic test retains the 25-pixel minimum and reports fits above the residual cut with residual-inflated uncertainties. Diagnostic fits cannot count as recoveries.

The weighted light-curve test compares constant flux with a sinusoid at the published period, with a second harmonic for the contact binary to allow two minima per orbit. It requires six usable visits, a maximum phase gap of half a cycle, and a well-conditioned design. The four-target Bonferroni-adjusted p-value must be at most 0.01. The periodic model must also lower the error on five sets of held-out native pixels. In this comparison, neighboring stars and sky can vary freely per visit and are fit only on training pixels. The held-out prediction tests whether the variation is localized to the target within these exposures. The fixed-period test fits a free phase and does not extrapolate decades-old optical ephemerides or independently determine a Roman period.

## Results

**No target met the recovery criteria.** All four targets required forced photometry. All 48 fits retained enough unflagged core pixels, and all 48 exceeded the reduced χ² cut. V48 had seven completely clean detector cores, so the residuals alone prevented its strict test. The local model fit 665 source components. Its focus pools used 48 distinct training stars overall. Too few small-aperture controls survived across all visits, so the run normalized the light curves with masked profile aperture sums from 27 held-out stars, with at least 17 controls per visit. Their repeatability set an 8.72% fractional uncertainty floor.

| Target | Strict usable | Masked-core usable | Median reduced χ² | Diagnostic fixed-period p | Held-out pixel error, constant → periodic |
| --- | ---: | ---: | ---: | ---: | ---: |
| V36 | 0 / 12 | 0 / 12 | 1,966 | 0.879 | 2,831.45 → 2,832.55 |
| V46 | 0 / 12 | 0 / 12 | 2,272 | 0.973 | 3,233.19 → 3,233.95 |
| V48 | 0 / 12 | 0 / 12 | 1,262 | 0.965 | 1,181.73 → 1,181.61 |
| V56 | 0 / 12 | 0 / 12 | 898 | 0.716 | 2,086.09 → 2,092.43 |

The diagnostic test used 12 visits per target and phase gaps of 0.137–0.170 cycles. The constant model predicted held-out pixels better for three targets. V48’s periodic model lowered the held-out error by about 0.01%, with no significant flux evidence. The high residuals leave these fits unsuitable for measuring amplitudes or placing a sensitivity limit on real variability.

## Reproduction

Use the [Docker commands](PROJECT_GUIDE.md#test-published-periods-in-an-m13-wfi14-patch) with 1.5 CPU cores, 2 GiB of memory, no additional swap, and `--network none`. The data mount is read-only. The output includes the target light curves, fixed-period statistics, focus indicators, and SQLite history. The first attempt encountered a SQLite disk I/O error on the external volume. Subsequent attempts used a local output mount. The second attempt identified insufficient small-aperture comparison stars. The third succeeded with the held-out masked aperture calibration. The SQLite integrity check returned `ok`, and the successful run peaked at 1.00 CPU core and 367 MiB working memory. A separate Docker check verified the fixed-period and held-out prediction calculations on deterministic constant and periodic signals.
