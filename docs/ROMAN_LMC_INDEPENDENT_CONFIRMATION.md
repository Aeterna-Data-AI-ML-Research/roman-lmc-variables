# Independent Roman LMC lead confirmation

10 December 2026

The confirmation cohort takes the union of the 15 entrants from the pointing-corrected queue, the 31 target-favored and one neighbor-favored difference-stamp cases, and the 12 original leads. The input artifacts are checksum-verified. Each source is keyed by patch and source ID. Independent photometry excludes every discovery visit for that patch. Some of the archived exposures had already been inspected in the earlier fixed-period follow-up. The exposure split is relative to the discovery photometry.

## Results

The [follow-up novelty audit](ROMAN_LMC_REPEAT_NOVELTY_AUDIT.md) found a strongly correlated four-source discovery group within the development repeats. It also completed the live catalog cones and found zero gate passes in 330 matched controls. Use the audit before interpreting the 11 repeat flags as separate astrophysical discoveries.

Eleven sources showed independently localized **flux variability**. Zero passed the **period-repeat** threshold. The 15 pointing-corrected entrants yielded zero repeats. The table counts a repeat only after the signal and localization checks pass.

| Cohort | Reviewed | Period and excess-scatter tests evaluable | Phase-free repeats | Period repeats |
| --- | ---: | ---: | ---: | ---: |
| Pointing-corrected entrants | 15 | 15 | 0 | 0 |
| Newly localized discovery alerts | 32 | 31 | 5 | 0 |
| Original pending leads | 12 | 12 | 6 | 0 |
| Total | 59 | 58 | 11 | 0 |

The phase-free repeats are **WFI09 development** 959, 1041, 3428, 3712, 4732, 6804, 7751, and 9235, **WFI09 fresh** 2986 and 5194, and **WFI09 holdout** 1230. Their discovery and independent stamps both favor the target. All 11 lack a match within 2 arcseconds in the checked variable catalogs. The strongest period lead, fresh source 2986, has a Rayleigh-lobe p-value of `0.000763`, above the familywise per-metric threshold of `0.000424`.

Independent stamps favor neighbor 7838 for development entrant 7837. The discovery stamp favors neighbor 9703 for holdout alert 9731. Entrants 1180 and 9057 did not reproduce their 64.71- and 94.58-minute periods. Source 1252 had 18 usable visits and insufficient localization to attribute an independent variation to it or its neighbors. The catalog search found variable-catalog entries within 2 arcseconds of entrants 7496 and 4259. Their counterparts are positional associations.

The 58 evaluable WFI09 leads had 16–23 calibrated late-block visits each. Fifteen early-block holdout visits registered, but the same reference stars did not remain usable frequently enough for differential calibration. The one WFI01 lead had no eligible independent archive visits. The initial pass also exposed a reference-star selection problem in the late block. Detector flags removed many of the brightest references. Selecting unsaturated references that passed the discovery quality cuts restored late-block calibration while preserving the target DQ cuts.

The median of the per-target median fractional aperture errors was **7.62%**. With the available cadence, the periodic statistic recovered 3/7,424 Gaussian trials at each of 1% and 2% semi-amplitude, and 0/1,920 at either amplitude for the 15 entrants. None of the 58 evaluable sources reached 80% projected power at either amplitude. These totals reuse each source at multiple simulated phases.

## Late-block acquisition preflight

The official 579 late visits span **21.21 hours** across 12 segments at a five-minute gap threshold. The longest segment has 173 visits over 5.97 hours, including 123 locally held visits. The next segment has 114 visits over 4.14 hours, including four locally held visits. The nominal WFI09 footprint screen gives 438 additional visits for either the development or holdout patch across the entire late clock. A retained full patch would use about **5.53 GiB**, based on the existing 1,024-pixel cutouts. The host volume had 11.47 GiB free. New footprints still require calibrated WCS checks. The full fresh patch fails the conservative five-arcsecond nominal margin, even though cached exposures verify partial coverage inside that margin.

An additional forecast gave all 438 nominal new visits usable measurements at each entrant's current median uncertainty. On the six unresolved development and four holdout entrants, zero reached 80% power at either 1% or 2% semi-amplitude. The holdout median projected power was 0.8% at 1% semi-amplitude and 27.7% at 2%. The simulation assumes Gaussian noise and omits the localization gate. The confirmation run used only cached exposures. The late-clock forecast indicates that cadence alone is insufficient for reliable 1–2% detections on these leads.

## Measurement and tests

- Measure native-pixel flux with the weighted 3-pixel aperture used for the Dataset Q color analysis. Fit and subtract up to five nearby sources, propagate covariance through the aperture weights, and inflate errors using the core residuals and the disagreement between two PSFs trained on disjoint discovery stars. Fix position from the frame's local registration stars. Keep the 1.75-pixel core free of flagged pixels and allow up to 10% flagged aperture weight in the wings.
- Differentially calibrate each block with preselected isolated, unsaturated stars that passed the discovery photometry quality cuts. Use a separate set of up to 14 local comparison stars per target, matched by brightness and crowding, to evaluate excess variance. The phase-free F test compares formal-error-scaled target scatter with pooled comparison scatter after removing each block mean. The quoted p-values assume independent errors after calibration. Controls share epochs and the ensemble reference, so the p-values are approximate.
- Scan frequencies within `1/(2 T_disc)` of the discovery frequency, with a separate intercept and sine/cosine coefficients for each usable observing block. `T_disc` is the longest discovery interval with no gap over 30 minutes among usable samples. Require enough points to fit the block coefficients and at least one block with two cycles of temporal span and six of eight sampled phase bins. Correct the p-value for the number of scanned frequencies. Apply a further familywise cutoff of `0.05 / (2 × 59)` to the two signal tests. Keep peaks in the known 22.8–25.2 minute pointing band in review.
- Localize selected flux contrasts with high-minus-low difference stamps on both the discovery sequence and the independent exposures. The independent high and low measurements come from the same observing block. Require the same sign in two interleaved time splits, a competing-neighbor check, and a registration dipole check. A phase-free repeat requires target localization in both discovery and independent stamps. A periodic repeat requires a matching Rayleigh-lobe peak and independent target localization. The aperture statistic and stamp contrast use shared pixels, so do not multiply their significances.
- Cross-match a two-arcsecond radius against local OGLE-IV and cached OGLE-III, Gaia DR3, MACHO, and EROS-2 tables. Reuse catalog cones only where the entire two-arcsecond search circle falls inside their cached footprint. Record incomplete coverage per source and distinguish Gaia general matches from variable-catalog matches.
- Estimate sensitivity with 128 Gaussian-noise trials at each of 1% and 2% sinusoidal semi-amplitude per period-evaluable lead, using actual visits and uncertainties and drawing a phase per block. Count a period-statistic pass across the fixed Rayleigh lobe. These trials estimate idealized detection power and exclude the stamp-localization gate, time-correlated residuals, and native-pixel attenuation.

## Reproduction

```bash
bash scripts/run_roman_lmc_discovery.sh offline independent
bash scripts/run_roman_lmc_discovery.sh offline confirmation-coverage
bash scripts/run_roman_lmc_discovery.sh offline confirmation-archive
sqlite3 -readonly outputs/roman-lmc-discovery/confirmation/progress.sqlite3 'PRAGMA integrity_check;'
```

Use the existing Docker image, 1.5 CPU cores, a 2 GiB memory and memory-plus-swap limit, one numerical thread, and `--network none`. The analysis reads the original discovery and offline-refinement archives with read-only science mounts. It writes its live ledger and products under `tmp/roman-lmc-discovery/confirmation/` and a verified copy under `outputs/roman-lmc-discovery/confirmation/`. `confirmation_summary.csv` retains the coverage, both statistics, and localization outcomes. `independent_report.json` includes the per-catalog and per-target results. `targets/` contains exposure-level light curves and the available stamps. The coverage stage also saves the official late clock projected onto the WFI09 patches in `late_block_nominal_visits.csv`. Nominal coverage is an initial screen for future archive work and has no new exposure WCS verification.

The corrected measurement run reused the checksum-verified discovery stamp decisions with `--reuse-discovery`. It logged 44 full-exposure read-backs, 59 lead results, and a peak working set of 643 MiB at 1.00 CPU core. The SQLite archive passed `PRAGMA integrity_check`, and 183 artifacts passed checksum read-back.
