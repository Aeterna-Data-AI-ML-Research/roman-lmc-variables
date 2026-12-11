# Real variable-star search in outer M13

9 December 2026

**Result.** No source passed the variability screen on this outer patch and cadence. The three strongest blended light curves also favored the model in which both stars are constant when tested on held-out pixels.

## Method

The search reuses the 12 WFI14/F146 exposures from CAR-912.2 and the same 512-pixel outer patch at reference coordinates `(3104, 224)`. It rebuilds the locally trained focus-aware PSF and preserves the registration and aperture calibration of the previous comparison. All stages run on native detector pixels. This search uses real measurements only.

Usable visits require a clean detector core, finite positive flux and uncertainty, and local reduced chi-squared below 15. The uncertainty is inflated by the local residual and a fractional scatter floor of at least 3.43%, matching the injection experiment. The test fits one constant flux per source. Sources with at least six usable visits enter Benjamini–Hochberg false-discovery control at the 1% level. A source must also have at least two absolute deviations at or above 3σ. The screen covers contemporaneous variation over 16.63 hours.

As a sensitivity check, the search estimates repeatability from high signal-to-noise, isolated PSF light curves and the aperture-calibration scatter. It reruns the same thresholds if their combined floor is below the 3.43% primary value. Results from that check are labeled separately.

For each flagged source and the three strongest ranks overall and among blended stars, the review checks cataloged neighbors within nine pixels for coincident excursions. A local scene model treats the target, cataloged neighbors, and nearby ancillary detections as separate contributors. Four hypotheses compare constant flux, target variability, neighbor variability, and variability in both. The test also considers each nearby component on its own when there is more than one. Five interleaved native folds score predictions around the target and neighbors on held-out detector pixels. These data were already used for discovery and the pixel comparison tests localization within these exposures.

## Results

The 12 exposures yielded 11,340 measurements across 945 sources. There were 5,435 measurements that met the per-visit quality cuts and 465 sources with at least six usable visits, including 265 blended stars. No eligible source had a 3σ deviation under the primary error model. The highest-ranked source, 21, had 12 usable visits, a nominal constancy p-value of 0.250, and a maximum standardized deviation of 1.95σ. It had no modeled neighbor within nine pixels. Allowing its flux to vary changed its held-out pixel error from 3.4589 to 3.4568.

The local sensitivity check measured 1.74% robust PSF photometric scatter across 181 isolated high-signal comparison stars. It used a conservative 2.43% aperture floor in place of the 3.43% benchmark floor. No source passed the 1% corrected probability threshold in that check either. The median relative uncertainty of individual quality-passing measurements was 5.83% under the primary error model. Smaller or poorly sampled signals can remain undetected at this cadence.

| Blended source | Nearest modeled neighbor | Separation | Both constant | Only target varies | Only neighbor varies |
| --- | --- | ---: | ---: | ---: | ---: |
| 585 | 581 | 7.72 px | **7.5877** | 7.6007 | 7.5998 |
| 101 | 93 | 7.84 px | **3.6489** | 3.6631 | 3.6592 |
| 753 | 762 | 7.61 px | **5.9149** | 5.9186 | 5.9180 |

Values are weighted mean squared prediction errors on held-out pixels. Each target had 12 usable visits. Their neighbors had 12, 11, and 11 usable visits respectively. Allowing both components to vary increased the held-out error in all three cases. There was no significant fluctuation to assign to either component.

## Reproduction

Use the [Docker command](PROJECT_GUIDE.md#search-for-variables-in-the-outer-m13-patch) with 1.5 CPU cores, 2 GiB memory, and swap and networking disabled. Science inputs and earlier analysis outputs are read-only. Outputs and SQLite history are under `outputs/m13-variables/`.

The first pass completed the field screen and then hit a SQLite argument collision when recording the first neighbor review. The final rerun records the disposition and the screen separately. The run history retains the original attempt.

Run 4 completed all 12 fits and six neighbor reviews. The SQLite database passed its integrity check. Peak measured usage was 1.00 CPU core and 409 MiB of working memory.
