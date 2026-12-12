# WFI01-820 Roman LMC commissioning dataset · v1.0.0

WFI01-820 is at ICRS RA 80.374084443°, Dec −69.532266847° (05h 21m 29.780s, −69° 31′ 56.16″). The coordinates come from the archived Roman commissioning WCS and refer to the November 2026 observations. ICRS defines the reference frame. The release does not assign a fitted proper motion or a separate astrometric epoch to the target.

Dataset M is MAST PID **1018**, WFI01, F146. Dataset Q is MAST PID **1006**, with coverage in F062, F087, F106, F129, F146, F158, F184, and F213. Both use calibrated Roman Level 2 products. The locked period is 1.5909585440661265 h. The final independent 3-pixel series uses 114 qualified exposures out of 118 and a pool of 34 local comparison stars. The nominal doubled-period hypothesis is 3.181917088132253 h. Source classification and LMC membership remain open.

## Contents and access

- The **full ZIP** includes the tables, documentation, 118 Dataset M cutouts, 14 Dataset Q cutouts, 118 Dataset M timing header prefixes, and a SQLite database containing just runs 78–94.
- The **repository profile** includes the same science tables, provenance exports, image preview, and offline scripts. `cutouts/manifest.csv` lists the full ZIP's pixel and header files and carries a profile-inclusion flag. SQLite provenance is represented by the tabular and JSON exports.
- `FILE_INVENTORY.csv` lists each payload file, byte length, SHA-256, and origin. It omits itself and `SHA256SUMS`. `SHA256SUMS` covers the inventory and all other files. The ZIP has a separate checksum sidecar.
- `zenodo_metadata.json` supplies deposit metadata. `CITATION.cff` supplies a machine-readable citation. A Zenodo DOI has yet to be assigned.
- Entire third-party catalog responses are outside the release. The scoped assessment keeps the target cross-match results, nearby context sources, request metadata, and response checksums. The synthetic-comparison files keep the calibrated results and calibration receipt identifiers. Full-detector Roman originals remain accessible through MAST using the manifest's product identifiers.

## Time, flux, and null conventions

Times are UTC. `utc` is the archived visit timestamp, while `mid_mjd` is the exposure midpoint from the calibrated ASDF start and end times in **MJD(UTC)**. `elapsed_hours` starts at the first independent calibrated midpoint. The discovery checkpoint uses the original relative midpoint clock anchored to the first archived visit start and lengths in hours. Its `start_unix_utc_s` is POSIX seconds since 1970‑01‑01 UTC. Prewhitened `time_hours` is relative to the first retained timestamp in each cohort. The package provides no BJD or barycentric correction. UTC timestamps ending in `Z` or `+00:00` both designate UTC.

The independent native aperture rate and rate error use summed native Level 2 detector rates in DN/s per the [STScI Level 2 product specification](https://roman-docs.stsci.edu/data-handbook/wfi-data-levels-and-products), as recorded in `provenance/discovery_checkpoint_receipt.json`. Rates sum the background-subtracted, fractionally weighted detector pixels. The discovery raw checkpoint flux uses the summed native rate scale. Its corrected flux and error are in the same rate scale after throughput correction. Relative flux is dimensionless. Independent fluxes center near 1, and discovery CSV and prewhitened flux coordinates center near 0. Reported percentages are relative to the normalization level. Amplitudes and errors in percentage points use 100 times the fractional value. Absolute Q photometry is in μJy, with AB magnitudes. Synthetic V and I and the Wesenheit comparison are on the reference's Vega/instrumental-OGLE scale as identified in the P–L report. The space-based photometric AB colors are separate measurements.

Blank CSV fields and JSON `null` denote unavailable or inapplicable values. Numeric zero is retained as a measurement or count. Boolean CSV fields use `True` and `False`. Visits and catalog IDs are strings, even when they contain only digits. Original source-specific JSON reports preserve their archived conventions, including survey-provided strings and null fields. Neither datum nor uncertainty is filled from a different estimator. The discovery checkpoint does not retain a standalone uncertainty for its raw flux. Its paired column is blank. The independent raw relative error is separately recovered by the native aperture replay.

## Data dictionary

In the descriptions below, IDs, labels, file paths, flags, and instrument/filter codes have no units.

### `data/timeseries/`

| Table | Columns and units |
| --- | --- |
| `discovery.csv` | `visit` is the Roman visit key. `time_hours` is the checkpoint relative midpoint in h. `relative_flux` and `error` are median-centered relative flux and its effective uncertainty, including the applied point-to-point floor, both dimensionless. |
| `discovery_checkpoint_target.csv` | `visit` is the visit key. `start_unix_utc_s` is POSIX seconds for the checkpoint UTC start. `exposure_hours` and `mid_elapsed_hours` are in h. `raw_aperture_rate` and `raw_aperture_rate_error` use the native summed detector-rate unit. `calibrated_flux` and `calibrated_flux_error` use the throughput-corrected rate scale. The table includes all checkpoint visits for the target, including rows without valid flux. |
| `independent_target.csv`, `independent_neighbors_and_controls.csv` | `visit`, `detector`, `source` and `role` identify the exposure and scene component. Roles are target, neighbor, or comparison. `utc` is the archived visit timestamp, `mid_mjd` is MJD(UTC) in days, `elapsed_hours` is h. `rate`, `error` are the raw 3-pixel aperture rate and propagated rate uncertainty in native summed rate units. `relative_flux`, `relative_error`, `raw_relative_flux`, and `gain` are dimensionless. `raw_relative_flux` is divided by the star's median rate without the local ensemble correction. `comparison_stars` and `registration_stars` are counts. `dx_px`, `dy_px`, `target_x_px`, and `target_y_px` are native pixels. `target_masked_fraction_3px`, `target_masked_fraction_2p5px`, `target_masked_fraction_3p5px` are fractional areas of the **target** aperture. Registration, ensemble counts/gain, and target geometry repeat for the components measured in the same visit. |
| `independent_aperture_replay.csv` | `visit` joins the target table. `aperture_radius_px` is native pixels. `aperture_rate` and `aperture_rate_error` are in the native summed rate unit. `raw_relative_flux`, `raw_relative_error`, `ensemble_relative_flux`, `ensemble_relative_error`, `ensemble_gain`, and `target_masked_fraction` are dimensionless. `reference_stars_used` is a count. `raw_usable` and `ensemble_usable` identify finite flux with positive propagated error in that variant. |

Each independent aperture masks every nonzero DQ bit, non-finite science or ERR values, and nonpositive ERR. The accepted target measurement requires positive rate and uncertainty, rate/error of at least 8, and at most 0.02 masked aperture area. At least five comparison stars are required for differential normalization. The 34-star reference pool is listed in the independent report. The per-visit number can be lower. The radius replay applies these same rules at each radius. The reference stars are evaluation/calibration context and are separated from target tables. Original and independent visit IDs are disjoint. The flagged 3-pixel samples are preserved in the independent table with their missing measurements.

### `data/multiband/`

| Table | Columns and units |
| --- | --- |
| `bands.csv` | `filter`, `status`; `attempted` and `detections` are counts. `flux_microjy`, `error_microjy`, and `upper_3sigma_microjy` are μJy. `ab_mag`, `ab_mag_error` are AB mag and mag. `dither_difference_sigma` is a dimensionless separation in combined standard errors. |
| `exposures.csv` | `product`, `filter`, `detector`, `utc` (archived UTC timestamp), `width_px` and `height_px` (native pixels), `estimator` (adopted, scene_psf, or growth_curve), `status`, `reason`, and `method`. `flux_microjy`, `error_microjy`, `upper_3sigma_microjy`, `four_pixel_flux_microjy`, and `four_pixel_flux_error_microjy` are μJy. `ab_mag` and `ab_mag_error` are AB mag and mag. `ab_mag_error_origin` identifies an archived error or a propagated error from the same estimator, using (2.5 / ln 10) × flux error / flux. `aperture_reference_radius_px` is native pixels. The four-pixel check has no archived standalone uncertainty. Its error column is blank. |
| `colors.csv` | `color` is the ordered filter pair. `ab_color`, `measurement_error`, and `error_with_phase_scale` are in mag. The last adds an illustrative 0.060 mag per band in quadrature for non-simultaneous phases. |

`measured` means a qualified detection. `fit_requires_review` denotes a failed quality/fit criterion, such as a flagged core or too few registration or calibration stars. `no_qualified_detection` is the combined-band state. An upper limit appears only where one was recorded. The Q report retains the exact per-dither measurements, scene/core checks and growth-curve diagnostics. Array-valued shifts and separations in pixel fields use native pixels. Growth factors, throughput, calibration fractional floors, and agreement scores are dimensionless. Nested fields named `rate`, `formal`, and `contamination` use the same aperture rate scale as their estimator.

### `data/derived/`

| Table | Columns and units |
| --- | --- |
| `catalog_neighbors.csv` | `catalog`, `identifier`, `nearest_roman_source` are IDs. `within_2_arcsec` and `variable_record` are booleans. `separation_arcsec` and `nearest_roman_offset_arcsec` are arcsec. `published_period_days` is in days. |
| `period_luminosity_comparison.csv` | `test`, `filter_family`, `mode`, `diagnostic` label the model and band/index. `expected`, `residual_median`, `residual_p16`, `residual_p84`, `predictive_sigma` are magnitudes. A residual is synthetic minus ridge prediction. `predictive_z` is dimensionless. |
| `periodograms.csv` | `frequency_per_hour` is h⁻¹, `period_hours` is h, `search_window` is a search label, and `original_delta_chi2` and `independent_delta_chi2` are dimensionless fit improvements. |
| `prewhitened_light_curves.csv` | `cohort`, `visit` are identifiers and `time_hours` is h. `relative_flux`, `primary_model_flux`, `residual_relative_flux`, and `noise` are dimensionless normalized quantities. `noise` is the effective uncertainty used for the fit. |
| `recovery.csv` | `window` is the injected frequency band, `semiamplitude_percent` is percent relative flux, and `trials`, `independent_ratio_scan_recovered`, `transferred_period_recovered` are counts. |

The independent timing JSON preserves the fit, six sensitivity variants, period and orbital symmetry diagnostics, comparison tests, and list of reference IDs. The P–L report holds synthetic magnitudes (median, p16, p84, standard deviation), reddening/extinction in mag, and the ridge slopes (mag per dex of period in days), intercepts and their uncertainties. A mode label represents a tested relation. The secondary JSON preserves null and injection settings, trials, p-values and candidate frequencies across the two visit cohorts. The control diagnostic handles local neighbors and engineering traces separately. The catalog assessment preserves a 2″ matching radius, context neighbors including Gaia DR3 4657986350039991936 at 2.5129469561979825″ and OGLE-LMC-LPV-45339 near 2.76″, source-row metadata and provider column conventions. The direction and epoch of Gaia propagation are recorded in the catalog assessment/queries.

### `cutouts/`, `provenance/`, and inventory

- `cutouts/manifest.csv` lists `product`, `program_id`, `detector`, `filter`, `utc` (archived UTC timestamp), `file_type`, `width_px` and `height_px` in native pixels, `parent_url`, `parent_etag`, `bytes`, `sha256`, `archive_id`, `archive_path`, `zip_path` and boolean `included_in_profile`. `native_cutout` files have `data`, `err`, `dq`, WCS and provenance. Headers are verified source prefixes for timing, with no usable image pixels in that file. Detector origins in ASDF `bounds` are zero-based native (x,y) indices, WCS input coordinates use the parent detector grid, Q conversion factors map native rates to MJy sr⁻¹, and pixel areas use steradians. DQ is an integer bitmask defined by the Roman datamodel.
- `provenance/sqlite_runs.csv` has integer `id`, `job`, `status`, and UTC `started_at`/`finished_at`. `sqlite_events.json` preserves integer event ID and foreign key `run_id`, stage/status, UTC `recorded_at`, and decoded event `details`. The full SQLite snapshot preserves the same records and the original JSON text. Run 89 is a recorded failed assessment; run 90 is the successful assessment. Run 85 is the initial timing measurement attempt; run 86 supplies the released timing results.
- `provenance/archives.json` links the five exact archive IDs to run ranges and original manifests. `manifests/*.sha256` are upstream records whose paths refer to the named upstream archive, including files outside this release. They are evidence, distinct from the root release checksum list.
- The cutout and coverage receipts document native coordinates (pixels), ICRS coordinates (degrees), times (UTC), geometry margins (pixels/arcsec as labeled), and transfer sizes (bytes). Catalog receipt metadata preserves retrieval request metadata, response HTTP status, upstream sizes and SHA-256. Catalog-query and calibration receipt documents preserve upstream identifiers and inputs without relicensing third-party assets.
- `discovery_input.json` ties the discovery CSV to the exact input hash in run 93. `discovery_checkpoint_receipt.json` identifies the target-only discovery extraction checkpoint, the Q dimensions inspected with ASDF and the M instrument rate unit. An absent header unit keyword is recorded as null. `radius_replay_checks.json` records tolerances and six fits that were checked against the sealed outputs.
- `FILE_INVENTORY.csv` contains `path`, `bytes` (byte length), `sha256` (hex digest), and `origin` (input or derivation label).

## Provenance and offline reproduction

| Archive | SQLite runs | Evidence |
| --- | --- | --- |
| `source-820-q/20261212T024718Z` | 78–82 | Q coverage, cutout acquisition and retry, band and exposure photometry |
| `source-820-independent/20261212T030500Z` | 83–86 | Verified disjoint M coverage, native pixels and timing, final aperture and period fits |
| `source-820-catalogs/20261212T034700Z` | 87–90 | 25 catalog checks and the final assessed neighbor list |
| `source-820-pl/20261212T041000Z` | 91–92 | Calibration receipts and synthetic P–L/Wesenheit assessment |
| `source-820-modes/20261212T050000Z` | 93–94 | Original and independent mode search, injection recovery and local controls |

The timing replay used archived WCS and cutouts with the sealed discovery geometry, production photometry code, and pinned Roman container image ID `sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c`. The Docker replay used `--network none`, 1.5 CPUs, 2 GiB memory and memory-plus-swap, one numerical thread, and read-only source mounts. Per-radius pixel rates, normalization, and fitted amplitudes were checked against the original records. The packaged scripts run with standard Python and require no network or additional packages.

```sh
sha256sum -c SHA256SUMS
python3 scripts/verify_release.py
python3 scripts/reproduce.py > ../reproduced_wfi01_820.json
```

The reproduction code fits the fixed-period amplitudes and BIC from the released light curves, recomputes the odd/even depth diagnostic, combines the adopted Q exposures and propagates AB color errors. It verifies the P–L ridge/residual summaries and derives recovery fractions from the retained trial counts. The published model posteriors, null draws and completeness outcomes represent the archived computations. The small replay does not rerun the full catalog queries, synthetic stellar models or injection simulations. The repository has `scripts/replay_wfi01_820_release_inputs.py` and `scripts/build_wfi01_820_release.py` for rebuilding from the original local checkpoints.

### Rebuild from the sealed local archives

From the project root, set `archives` to the original archive root and use a fresh work directory. This step requires the local production checkout used to produce the source-820 analyses. The archived timing report records the exact production module hash as `science_code_sha256`. The released summaries above can be reproduced with the bundle alone.

```sh
archives=/Volumes/RomanSweep/archives
release_work="$PWD/tmp/wfi01_820_release_inputs"
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
mkdir "$release_work"
docker run --rm --network none --cpus 1.5 --memory 2g --memory-swap 2g \
  -e PYTHONPATH=/pipeline -e OPENBLAS_NUM_THREADS=1 -e OMP_NUM_THREADS=1 \
  -v "$PWD/src:/pipeline:ro" -v "$PWD/scripts:/release-build:ro" \
  -v "$archives/source-820-independent/20261212T030500Z:/archive:ro" \
  -v "$archives/source-820-q/20261212T024718Z:/q:ro" \
  -v "$PWD/tmp/roman-lmc-discovery:/previous:ro" \
  -v "$PWD/outputs/roman-lmc-discovery:/evidence:ro" \
  -v "$release_work:/work" --entrypoint python "$image" \
  /release-build/replay_wfi01_820_release_inputs.py
python3 scripts/build_wfi01_820_release.py --archives "$archives" --replay "$release_work" \
  --output "$PWD/tmp/zenodo_wfi01_820_v1" --profile full --zip "$PWD/tmp/zenodo_wfi01_820_v1.zip"
```

## Citation and licensing

Zavdi, Moran (2026). *Roman WFI01-820: LMC commissioning time series, multiband photometry, and validation data*. Version 1.0.0. Add the version DOI when Zenodo assigns it. Author ORCID [0009-0006-0494-9741](https://orcid.org/0009-0006-0494-9741). [Discovery article and analysis](https://aeterna-data-ai-ml-research.github.io/roman-lmc-variables/site/discoveries/wfi01-820/)

Original release tables and documentation are offered under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Packaged scripts use Apache-2.0, with the license in `scripts/LICENSE`. Source data and other third-party material retain their applicable upstream terms. Roman observations were obtained through MAST at STScI under NASA contract NAS5-26555. Acknowledge NASA’s Nancy Grace Roman Space Telescope and STScI when using these data. [Roman commissioning datasets](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets) · [MAST mission acknowledgments](https://archive.stsci.edu/publishing/mission-acknowledgements)
