# Diagnosing the M13 pooled PSF

9 December 2026

**Result.** A wider, regularized pooled PSF roughly halved the held-out pixel error. Conditioning the profile on the measured shape of each exposure helped slightly more. The recovered amplitudes improved for a small subset of injections, but the refits still returned zero quality-passing blended light curves and zero detections.

The test reuses the same 12 WFI14/F146 files, the same 512 × 512 region, and the same 24 blend pairs as the [M13 comparison](M13_COMPARISON.md). All variants keep the reference star catalog, masks, fit apertures, calibration apertures, and quality cuts fixed. The thermal characterization epoch had degraded wavefront quality, and the earlier 4× ePSF training reported biased subpixel sampling. This test measures a focus proxy from the images themselves. [Roman M13 commissioning documentation](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/high-cadence-time-series-datasets) · [Roman commissioning caveats](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/commissioning-data-considerations)

## Models and validation

- **Baseline.** Rebuild the original 17-pixel stamp, 4× oversampling ePSF from the same four exposures, with the original registration.
- **Wide pooled.** Stack clean profiles of isolated stars in a 2× oversampled model with a 14-pixel fitting radius and tapered wings. Each star contributes one median profile. Robust aperture centroids supply a common registration correction for each exposure.
- **Focus-aware pooled.** Train two wider profiles from the lower and higher halves of the observed outer-light fraction. Interpolate between the templates per exposure using the repeated isolated stars' relative flux outside five pixels. Use the same registration correction as the fixed wide model.
- **Focus-aware with original registration.** Keep the focus-aware shape and return to the original registration to isolate the contribution of centroid correction.

The focus proxy is the median change from each repeated star's fraction of sky-subtracted flux between five and 12 detector pixels. The diagnostics also measure half-light radii and centroid offsets on disjoint isolated stars. The model grid is resampled during training. The photometry fits native pixels directly, and the held-out residual scores use the same five pixel folds and real pair-visits across variants.

The 24 benchmark pairs are excluded from the wider PSF training. A disjoint pool of isolated stars supplies the injection PSF. All four fits receive identical synthetic pulsation, eclipse, and flare schedules, the same injected PSF for each exposure, and the same detection thresholds. The light-curve coverage cut remains at six of 12 usable visits, with the production local reduced chi-squared cutoff of 15. The injections use the previous local residual bound of 40. The unconditional recovery rate includes trials lost to masks and poor local fits.

## Diagnosis

The original fit's shift residuals were about 0.02 pixels, while independent aperture centroids differed from the catalog-based centers by about 1.2 pixels RMS. The shared centroid correction was small, and the difference between the two focus-aware fits measures its limited contribution.

The original Photutils pooled ePSF was trained on 57 stamps from 23 identified stars. Photutils reported a strongly nonuniform distribution of fitted subpixel centroids. In the reconstructed ePSF, the absolute sum of negative pixels was 35.1% of the positive sum, and 18.9% of its positive model light lay beyond an eight-pixel radius. These are diagnostics of the fitted kernel. Their values can include ringing and sky or neighbor contamination. STScI's reported degraded focus provides context for the mismatch.

| Change to the original kernel, with original registration | Median held-out pixel error |
| --- | ---: |
| Original radius and signed kernel | 225.13 |
| Extend the fitting window only | 225.02 |
| Extend the window and clip negative lobes | 211.66 |

Expanding the fitting window alone had almost no effect. Removing negative lobes helped by about 6%, leaving most of the error in place. The much larger gain came from learning a new, clean pooled profile. This implicates the original fitted PSF shape as a whole. The tests support a stable, regularized template for this epoch and only a small additional benefit from changing its shape between exposures.

The first trial used a completely clean wide-stamp requirement and found zero repeatable training stars. The completed run instead masked flagged pixels and the cores of nearby sources while retaining clean stellar cores. It used 115 isolated stars for the fixed wide model, 113 and 114 for its two shape-conditioned pools. The disjoint injection pools used 72 and 73 stars. The median exposure-level half-light radii ranged from 3.82 to 4.65 pixels. The repeated-star outer-light proxy varied by less than one percentage point across the 12 exposures.

## Quality and recovery

| Model | Median weighted held-out pixel error | Blended light curves with at least six visits | Amplitudes within 20% | Correct detections |
| --- | ---: | ---: | ---: | ---: |
| Original pooled PSF | 225.13 | 0/826 | 0/3,456 | 0/3,456 |
| Wide fixed pooled PSF | 112.10 | 0/826 | 125/3,456 | 0/3,456 |
| Focus-aware pooled PSF | 110.45 | 0/826 | 124/3,456 | 0/3,456 |
| Focus-aware PSF with original registration | 115.31 | 0/826 | 97/3,456 | 0/3,456 |

The comparison uses 288 matched pair-visits. The focus-aware model reduced median error by 50.9% versus the original and by 1.5% versus the fixed wide model. The correction to the original registration reduced its error from 115.31 to 110.45. The focus-aware model's median reduced chi-squared for finite, clear-core star-visits was 128.22, well above 15. On the 54 trials with usable signal in all four variants, the fixed wide and focus-aware fits both recovered all 54 amplitudes, versus zero under the original fit. None met the cadence and variability detection screen.

## Reproduction

Use the [Docker command in the README](PROJECT_GUIDE.md#diagnose-and-refit-the-m13-psf) under the 1.5-core, 2 GiB limits. The run is offline and uses read-only science inputs. Real outputs and their SQLite history are in `outputs/m13-focus/`. Simulation outputs and separate logs are in `data/simulation/m13-focus/`.

Run 2 completed 48 field fits and four sets of 3,456 injections. Run 3 completed the 36 baseline-ablation fits. The real and all four simulation SQLite databases passed integrity checks. Peak measured usage was 1.00 CPU core and 487 MiB working memory.
