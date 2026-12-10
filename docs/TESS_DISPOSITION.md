# Catalog-aware TESS transit vetting

Use the three prior benchmark cohorts as development data (900 stars). Draw a fresh 300-star holdout and a separately reserved 20-star sample, covering the same four sectors. Exclude all 960 targets from the earlier manifests, including the earlier reserved targets. Retain the original 1% injections, period range of 0.8–5 days, durations of 1.5–3 hours, coverage criteria, and native two-minute extraction. [Previous alert audit](TESS_ALERT_VETTING.md)

## Identify known signals

Freeze the NASA Exoplanet Archive confirmed-planet ephemerides, ExoFOP TOI dispositions, and MAST TESS eclipsing-binary catalog before development and keep their SHA-256 hashes. A catalog match requires the TIC ID and agreement in period and transit timing. Propagate the published epoch to the observation midpoint. Require the period difference to be below the larger of 0.2% of the period or three published period errors, capped at 0.5%. Require the timing residual plus half-span phase drift to fit within 0.75 fitted transit durations plus three propagated timing errors, capped at 10% of the period. An unrelated signal on a cataloged host remains eligible for investigation. [NASA confirmed-planet columns](https://exoplanetarchive.ipac.caltech.edu/docs/API_TD_columns.html) · [TOI dispositions](https://exoplanetarchive.ipac.caltech.edu/docs/API_TOI_columns.html) · [MAST TESS eclipsing-binary catalog](https://stdatu.stsci.edu/hlsp/tess-ebs)

Classify each unmodified light curve as a matched known planet, cataloged false signal, vetoed signal, unresolved alert, or no alert. The upper bound uses unresolved alerts per surveyed target. Confirmed rediscoveries and catalog-matched binary or false signals receive their own counts. An unresolved alert stays in the gate numerator until it passes a predeclared classification or veto. This is a bound on unresolved workload. It assumes independent targets and does not estimate the physical false-positive rate of confirmed planets.

## Improve the physical vetoes

Keep the previous native fit, odd/even rule, secondary and telemetry vetoes. Add tests for coherent harmonic variability, the amount of the dip explained by the out-of-transit harmonic fit, and a shallow secondary corroborated by modulation or centroid motion. Test amplitude-to-depth limits of 0.25, 0.45, or 0.60 at seven sigma; explained-depth fractions of 0.20 or 0.40 at five sigma; and secondary-to-primary ratios of 0.06 or 0.10 at seven sigma with corroboration. Include the disabled option for every feature.

Evaluate that fixed grid on the three development cohorts. Reuse the archived native fits and diagnostic measurements after verifying the baseline code and manifests. Read original light curves for catalog timing matches and new harmonic-shape measurements where the harmonic reaches five sigma. First consider configurations that pass both gates. If none qualify, use configurations with at least 80% recovery. Choose the fewest unresolved alerts, break ties by higher recovery, and use the fixed grid order for any remaining ties. Freeze the rule and hashes before scoring the new holdout from its original FITS files.

The independent release gates require **at least 80% blind recovery over all 300 attempts** and a **one-sided 95% exact binomial upper bound below 1%** on unresolved alerts. Apply the same rules to both injected and unmodified light curves. Score reserved candidates only when both gates pass.

## Reproduce

Build as in the [earlier Docker benchmark](TESS_NATIVE_TRANSITS.md#reproduce), with tag `roman-tess-disposition` and script `/app/src/tess_disposition.py`. Use 1.5 CPU cores, 2 GiB memory and total memory-plus-swap, one numerical thread, and a separate writable `/output` under the workspace's `tmp/tess-disposition/` for each stage. Mount input data read-only for offline stages and use `--network none`.

| Stage | Inputs in addition to its writable `/output` |
| --- | --- |
| `acquire` | `data/` at `/archive` and `data/tess-disposition/` writable at `/data` |
| `develop` | `data/` at `/archive`, frozen catalogs at `/catalog`, `outputs/tess-vetting/development/` at `/prior`, and `outputs/tess-vetting/` at `/cached` |
| `holdout` | `data/` at `/archive`, fresh `data/tess-disposition/` at `/data`, frozen catalogs at `/catalog`, and development results at `/calibration` |
| `candidates` | Fresh `/data`, `/catalog`, `/calibration`, and fresh holdout results at `/gate` |

Retrieve the TAP `pscomppars` ephemeris rows for uncontroversial confirmed transiting planets with TIC IDs and non-null periods and epochs, the ExoFOP TOI CSV, and the MAST TESS-EB CSV. The catalog SQLite log records exact query URLs and snapshot checksums. The archived outputs go under `outputs/tess-disposition/`.

## Development verification

The earlier WASP-120 b and TOI 184.01 detections matched their respective known-planet and TESS-EB ephemerides within 2.31 and 1.83 minutes. The period and epoch conditions resolved two cataloged binaries and one known planet on development data. The harmonic-shape fit rejected both V374 Car and TIC 80337451, whose prior unmodified alerts survived the earlier rule.

The frozen rule required at least 20% of the measured primary dip to be explained by a coherent out-of-transit harmonic fit. It also rejected secondary dips at least 6% as deep as the primary when the secondary reached seven sigma and had modulation or centroid corroboration. The separate harmonic amplitude-only veto was disabled. This rule recovered **816/900 (90.7%)** and left **zero unresolved** development alerts. Twelve unmodified alerts were rejected by physical vetoes, two matched cataloged false signals, and one matched the known planet.

A full development refit was stopped after 324 targets once the archived diagnostics were available. The replay reproduced every gate-relevant diagnostic and outcome input for those 324 independently refitted targets. It verified all 900 manifest rows, checked the original FITS files for new measurements, and archived the interrupted refit database separately.

## Fresh holdout and reserved search

| Metric | Result | Release gate |
| --- | ---: | ---: |
| Blind recovery of 1% injections | 267 / 300 (89.0%) | At least 80% |
| Known planets rediscovered | 1 | Report separately |
| Cataloged false signals | 0 | Report separately |
| Unmodified signals physically vetoed | 4 | Report separately |
| Unresolved alerts | 0 / 300 | Assessed by the confidence bound |
| One-sided 95% upper bound on unresolved alerts | 0.9936% | Below 1% |

Every injection had adequate coverage. The known planet was WASP-6 b (TOI 231.01). The fitted period was 3.361279 days, compared with 3.361001 days for the matching catalog ephemeris. The propagated mid-transit times agreed within 0.53 minute. [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/overview/WASP-6%20b)

The four physical rejections all had secondary-eclipse signatures. The observable recovery and unresolved-alert counts were identical with the prior physical vetting plus catalog classification. The new vetoes helped the development sample, but this holdout showed no additional gain over that paired comparison. The 0.9936% bound passed by 0.0064 percentage points and is nominal under the independent-target assumption.

Both gates passed. The subsequent search scored all **20** reserved target light curves and reported **zero unresolved candidates** and **zero known-planet rediscoveries**. This is a search result for the selected stars, periods and depths.

The holdout peaked at 0.62 CPU core and 137 MiB working memory under the existing Docker limits. The archived SQLite histories, catalogs, calibration, holdout and candidate scores are under `outputs/tess-disposition/`.
