# WFI09-184508 Roman commissioning dataset · v1.0.0

WFI09-184508 lies at ICRS RA 80.20728144652506°, Dec −69.21614159896345°. Positions are on the Roman commissioning WCS for November 2026. Dataset M used WFI09/F146 from PID 1018. Dataset Q used the eight F062–F213 filters from PID 1006. The data support a candidate multiperiodic pulsator. The physical subtype, LMC membership and mode identities remain open.

## Source-specific evidence

- Dataset M contains 438 original and 141 additional WFI09 visits, with separate flux zero points in the period analysis. `native_target.csv` provides WCS-position and locally recentered scene fits, and `native_neighbors.csv` holds the two distinct VISTA VMC neighbors. `wcs_aperture.csv` keeps the original and additional aperture fits on their archived rate scale. The publication series is the usable recentered photometry divided by its median, with uncertainties scaled the same way.
- The fitted 2.641 h and 2.310 h signals and completed alias, neighbor leakage, centroid and field-control tests are released in `data/derived/`. The separately locked phase-transfer result includes the same-detector additional visits and the chronological-half check. Its 133 usable additional visits use a period learned from the original data. The independent signal test should be interpreted with that acquisition and detector context. `catalog_luminosity.json` preserves the modeled luminosity and assumed LMC distance modulus, along with the catalog evidence.
- `wfi09_discovery.npz` in the ZIP contains one source slice per visit, with 33 × 33 arrays `data`, `err`, `dq`, the 0-based detector origin `origins`, and the visit key. `header_bytes[header_offsets[i]:header_offsets[i+1]]` recovers the original ASDF header prefix for row `i`, including the WCS. A header prefix supplies metadata and requires the accompanying arrays for photometry. Additional and Q data are target-centered cached ASDF cutouts. The Dataset Q band assessments give qualified F129 and F213 fluxes.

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

Cite Moran Zavdi (2026), *Roman WFI09-184508 — LMC commissioning light curves, multiband photometry, and validation data*, v1.0.0. Use the version DOI when one has been assigned. `CITATION.cff` and `zenodo_metadata.json` provide the machine-readable citation and deposit metadata. [Author ORCID](https://orcid.org/0009-0006-0494-9741) · [Discovery article](https://aeterna-data-ai-ml-research.github.io/roman-lmc-variables/site/discoveries/wfi09-184508/)

Original release data and documentation use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The release scripts use Apache-2.0. Roman observations came from MAST at STScI. Third-party data retain their applicable terms. Credit NASA's Nancy Grace Roman Space Telescope and STScI when using the observations. [Roman commissioning datasets](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets) · [MAST mission acknowledgments](https://archive.stsci.edu/publishing/mission-acknowledgements)
