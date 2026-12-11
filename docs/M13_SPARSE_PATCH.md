# Less-crowded M13 patch comparison

9 December 2026

**Result.** Transferring the same focus-aware pooled PSF to the outer patch lowered the median held-out pixel error by 43.8%. The outer patch produced 140 quality-passing blended light curves and 13 correctly detected injections. The original patch produced zero of both in the paired run.

## Design

The test reuses the same 12 WFI14/F146 exposures from the November M13 epoch. It compares two 512 × 512 reference regions with common coverage. A grid spaced at 576 pixels is screened for a disjoint patch farther from the cluster center, with fewer detected stars and blends and a lower measured background. The qualifying patch with the fewest blends is selected. No light curves or held-out fit scores enter that selection.

An initial source-count selection picked a patch closer to the cluster core, where unresolved stars can reduce the number of detections. The outer-patch requirement avoids that ambiguity. The inward probe and its simulation are archived separately under the respective `inner-probe/` directories.

| Reference-image quantity | Original patch | Outer patch |
| --- | ---: | ---: |
| 512-pixel patch origin | (1785, 2994) | (3104, 224) |
| Distance from cluster center, in reference pixels | 1,199 | 2,051 |
| Detected sources | 1,148 | 945 |
| Sources with a neighbor within nine pixels | 826 | 579 |
| Median reference-image background rate | 5.94 | 3.08 |

The outer patch contains 30% fewer detected blends and has 48% lower measured reference background. Its center is RA 250.432574°, Dec +36.522516° (ICRS). The patch also lies in a different detector region. The comparison measures transfer of the fixed PSF across the two fields, so crowding and PSF variation across the detector can both contribute to any difference.

The original patch supplies the same focus-aware pooled PSFs, per-exposure shape indicator, and common centroid corrections used in the earlier diagnosis. The profiles are transferred directly to the comparison patch. Each patch has its own source and neighbor catalog, initial registration, and relative aperture calibration. The synthetic injections use the same independent PSF templates and the same conservative scatter floor across both patches.

Residuals are weighted squared errors on held-out pixels, computed for pairs matched across patches by reference flux and separation. They are compared over the same pair-visits wherever both fits have usable core pixels. The field blend pass rate is the fraction of sources with a neighbor within nine pixels and at least six fit-quality-passing visits. The per-visit cut retains an unflagged core and reduced chi-squared below 15. Injections use the previous, more permissive local residual bound of 40, the same timestamps, and the same variability screen in both patches.

## Results

| Metric | Original patch | Outer patch |
| --- | ---: | ---: |
| Median held-out weighted pixel error, 240 matched pair-visits | 120.09 | 67.51 |
| Median reduced chi-squared on finite fits with a clear core | 128.22 | 19.36 |
| Blended star-visits passing the quality cut | 0/9,912 | 1,675/6,948 (24.1%) |
| Blended light curves with at least six usable visits | 0/826 | 140/579 (24.2%) |
| Injected amplitudes recovered within 20% | 39/2,880 | 531/2,880 |
| Injections detected and attributed to the correct component | 0/2,880 | 13/2,880 |

Twenty matched blend pairs supplied 240 pair-visits for the residual comparison. They fill five separation and brightness-ratio bins. No unequal 2–4 pixel pair met the cross-patch matching rules. The original patch's residual of 120.09 is the remeasurement on these matched pairs. The earlier focus diagnostic used a different set of 24 pairs.

All 13 detections in the outer patch were 30% pulsations. Neither patch recovered an eclipse or a flare with the repeated-excursion screen. The original and outer patches had 39 and 534 trials, respectively, with at least one usable measurement during the injected signal. The two sets of usable trials had no overlap after matching by blend, signal type, amplitude, and phase. The rates therefore compare practical recovery including data-quality and coverage losses. They leave recovery conditional on a common usable trial set unmeasured. The median outer-patch reduced chi-squared still exceeds the cutoff of 15, although a substantial subset passes.

## Reproduction

The [Docker command](PROJECT_GUIDE.md#compare-a-less-crowded-m13-patch) runs offline with 1.5 CPU cores, 2 GiB memory, swap disabled, and one numerical thread. Science data and prior results are mounted read-only. Real results and the main SQLite database live under `outputs/m13-sparse-patch/`. Separate injection tables and SQLite databases are under `data/simulation/m13-sparse-patch/`.

The outer-patch run logged all 12 exposures and 24 field fits, and the simulations logged 20 sites and 2,880 trials per patch. All three SQLite databases passed integrity checks. The comparison peaked at 1.00 CPU core and 528 MiB working memory.
