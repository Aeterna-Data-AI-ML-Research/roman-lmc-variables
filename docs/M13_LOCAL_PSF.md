# Local and transferred focus-aware PSFs on outer M13

9 December 2026

**Result.** Training the pooled PSF on the outer patch lowered the median held-out pixel error by 54.1%. The local model increased the number of usable blended light curves from 140 to 265 and correctly detected 282 injections, compared with 34 for the transferred model on the identical injection tests.

## Test design

The two fits use the same 12 WFI14/F146 exposures and the same outer M13 patch at reference detector origin `(3104, 224)`. The 20 benchmark blend pairs, reference catalog, masks, fitted sky model, aperture calibration, and registration are held fixed. The transferred model is rebuilt from the original M13 patch using its saved training and evaluation rules. The local model repeats that masked, 2× oversampled pooling procedure on outer-patch stars. It uses the outer stars' measured change in outer-light fraction to interpolate between two pooled focus profiles. The comparison keeps the earlier centroid correction for both models to isolate the effect of training the PSF locally.

The benchmark pair components are excluded from profile training. A separate set of isolated outer stars supplies the injected templates. Both variants use the same injected absolute changes, referenced to the transferred light curve's median flux for each star. The program verifies the two pixel template arrays and electron conversion factors agree before running the same seeded injections in both fits. The comparison uses the intersection of usable held-out pixel scores and reports injection results across all trials and where both variants have usable signal.

The fitted scene uses native detector pixels. A blended star is a source with a reference neighbor within nine pixels. A light curve passes with six or more usable visits, a clear core, positive finite fitted flux, and local reduced chi-squared below 15 in the usable visits. The injection screen uses the previous local residual bound of 40, a shared noise floor, and two excursions of at least 3σ.

The local fit pooled usable stamps from 150 outer-patch stars. The two conditioned pools had 144 and 145 contributing stars. The disjoint injection profiles used 89 and 91 contributing stars. All 40 benchmark stars were excluded from both training and injection template estimation.

## Comparison

| Metric | Transferred PSF | Locally trained PSF |
| --- | ---: | ---: |
| Median weighted error over 240 matched pair-visits | 67.51 | 30.95 |
| Blended star-visits passing the production cut | 1,675/6,948 (24.1%) | 3,094/6,948 (44.5%) |
| Blended stars with at least six usable visits | 140/579 (24.2%) | 265/579 (45.8%) |
| Correct detections across all injection trials | 34/2,880 (1.2%) | 282/2,880 (9.8%) |
| Injected amplitudes recovered within 20% | 527/2,880 (18.3%) | 1,340/2,880 (46.5%) |
| Correct detections with usable signal in both fits | 34/534 (6.4%) | 125/534 (23.4%) |
| Correct detections with quiet, eligible pairs in both fits | 9/144 (6.3%) | 27/144 (18.8%) |

Both models predicted the same 21,547 held-out native pixels. The local error was lower in 235 of the 240 pair-visits. Across the full field the median reduced chi-squared for finite clear-core measurements fell from 19.36 to 9.38. The new local and transferred models retain the same centroid correction, so the improvement comes from how the profiles and their focus interpolation are learned.

The transferred fit reproduces the previous outer-patch residuals and quality counts. Its injection recovery in this test differs from the earlier run because the synthetic stars now use PSFs from the outer patch's independent stars and inject identical absolute fluxes into both fits. The local model recovered 92 of the 20% pulsations, 147 of the 30% pulsations, and 43 of the 30% eclipses. Each of those groups had 320 trials. Neither model recovered flares or flagged only the uninjected component. Repeated trials on 20 pairs characterize this experiment and cadence.

## Reproduction

Use the [offline Docker command](PROJECT_GUIDE.md#train-the-focus-aware-psf-on-the-outer-m13-patch) with the existing 1.5-core and 2 GiB limits. The input mounts are read-only. The main SQLite history and paired held-out scores are in `outputs/m13-local-psf/`. The paired recovery tables and their two SQLite logs are in `data/simulation/m13-local-psf/`.

The real log records all 12 exposure reads and 24 fits. Both simulation logs record 2,880 trials. All three SQLite databases passed integrity checks. The run peaked at 1.00 CPU core and 447 MiB working memory.
