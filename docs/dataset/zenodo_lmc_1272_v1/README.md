# LMC-1272 Roman commissioning dataset · v1.0.0

LMC-1272 lies at ICRS RA 80.08874886378563°, Dec −69.21384381868442°. Positions are on the Roman commissioning WCS for November 2026. Dataset M used WFI09/F146 from PID 1018. Dataset Q used the eight F062–F213 filters from PID 1006. The target is a localized variable candidate with an open period and variability class.

## Source-specific evidence

- The 45 Dataset M exposures include 33 discovery and 12 targeted held-out visits. `target.csv` and `neighbor_1252.csv` preserve both `components_3` and `components_free` scene fits. The latter refits the added scene components. The two tables together retain all 180 archived rows. The original scene rate is gain-aligned and `effective_error` is its paired fit uncertainty. `core_dq` gives the target's native bitfield. The `usable` flag records the operational cut. The original WCS checks place both sources inside each 64 × 64 crop.
- The centroid extrema table and report measure the high-minus-low relative shift against 1252, in reference pixels. The offline script recomputes both block shifts and their bootstrap intervals directly from the included visits. The catalog assessment contains the verified search radius, survey statuses, nearest matches and cached coverage.
- The Dataset Q aperture result and earlier scene-PSF report are separately labeled. The published aperture result has six detections. The early scene-PSF F213 detection and later aperture F213 upper limit represent different estimators. The full ZIP includes eight first-dither and seven retry native Q stamps. Product and visit identity, calibration and crop geometry are in the Q manifests.

## Release layout

- `data/timeseries/` contains the per-visit F146 photometry and uncertainties. Quality failures remain identifiable by the archived flags or missing values.
- `data/multiband/bands.csv` contains the eight published Dataset Q band assessments. `exposures.csv` gives the archived aperture results in use at the time of the analysis. `data/derived/` contains the source's timing, deblending, localization and catalog evidence as available.
- `cutouts/manifest.csv` maps each row to a verified archive filename and its packaged representation. The full ZIP contains native science, uncertainty and DQ arrays. The Git profile contains the manifest and both scientific previews. Native ASDF WCS inputs use zero-based detector coordinates. Add `origin_xy` or the exposure's physical `bounds` origin to cutout coordinates before using the accompanying full-detector WCS.
- `provenance/` contains the original archive identifiers, the matching SHA-256 manifests, a list of verified upstream records used in the release, and source-scoped SQLite runs and events. The original archive and row ID together identify an event or run. Shared event details are represented by the SHA-256 of the original payload. The full ZIP contains the filtered SQLite database. The Git profile includes its CSV and JSON exports.
- `data_dictionary.csv` defines the units and meaning of each scientific/provenance CSV column. Its own columns are table path, column name, unit, and description. `FILE_INVENTORY.csv` lists each payload's path, byte length, SHA-256 and origin. The root `SHA256SUMS` covers the inventory and every other release file. The ZIP has a separate SHA-256 sidecar.

## Time, flux and quality

Timing uses the archived UTC visit starts. ISO timestamps lacking a printed offset are UTC in these archives. Relative time coordinates are measured in hours. Barycentric time and corrections are unavailable in the input releases. Absolute Dataset Q flux densities are in μJy with AB magnitudes, formal errors and explicitly identified three-sigma limits where available. `nondetection` means below the adopted flux threshold. `fit_requires_review` means the extraction failed a fit, astrometry or pixel-quality requirement. A blank numeric cell means unavailable or inapplicable. Zero is a valid numeric value. Identifiers are strings. The DQ plane retains the Roman bitmask, and a masked or unusable rate remains distinguishable from a measured rate. Native summed rates and their formal errors use DN/s unless the data dictionary identifies a gain-aligned scene or median-normalized scale. Dataset Q bands have separate observation times and colors can include real variability between exposures. [STScI Level 2 product specification](https://roman-docs.stsci.edu/data-handbook/wfi-data-levels-and-products)

Nested JSON diagnostics use explicit periods in h, frequencies in h⁻¹, phase in cycles, sky coordinates in degrees, separations in arcsec, detector offsets in pixels, fractional flux amplitudes or explicitly labeled percentage points, dimensionless χ²/BIC and model response fractions, and survey-provided units for retained catalog rows. Gaia parallaxes are in mas, proper motions in mas yr⁻¹, Gaia magnitudes/colors in the Gaia system, and VISTA/VMC near-infrared magnitudes/colors in its native Vega system. Empty catalog cells retain the survey's absence of a value. Catalog searches are limited to the providers and footprints recorded in the archived evidence.

## Reproduce offline

```sh
sha256sum -c SHA256SUMS
python3 scripts/verify_release.py
python3 scripts/reproduce.py
```

The numerical replay uses NumPy 2.5.5, already installed in the pinned release image. Replay uses the packaged photometry and archived fit inputs, with no network access. The full ZIP also supports validation of the native product map. The companion Git builder reads the local sealed archives and can recreate both profiles. The provenance file records the production and release image IDs. The original analyses used `--network none` for science processing, 1.5 CPUs, 2 GiB memory and memory-plus-swap, and one numerical thread. The replay checks summary metrics. Full catalog queries, search bootstraps and PSF training are documented by the archived source analysis and may need the original workspace inputs.

## Citation and license

Cite Moran Zavdi (2026), *Roman LMC-1272 — LMC commissioning light curves, multiband photometry, and validation data*, v1.0.0. Use the version DOI when one has been assigned. `CITATION.cff` and `zenodo_metadata.json` provide the machine-readable citation and deposit metadata. [Author ORCID](https://orcid.org/0009-0006-0494-9741) · [Discovery article](https://aeterna-data-ai-ml-research.github.io/roman-lmc-variables/site/discoveries/lmc-1272/)

Original release data and documentation use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The release scripts use Apache-2.0. Roman observations came from MAST at STScI. Third-party data retain their applicable terms. Credit NASA's Nancy Grace Roman Space Telescope and STScI when using the observations. [Roman commissioning datasets](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets) · [MAST mission acknowledgments](https://archive.stsci.edu/publishing/mission-acknowledgements)
