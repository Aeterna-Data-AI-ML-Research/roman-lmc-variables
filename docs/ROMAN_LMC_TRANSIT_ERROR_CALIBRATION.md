# Roman aperture-error calibration

11 December 2026

This experiment repeats the [eight-star Roman test](ROMAN_LMC_BRIGHT_TRANSITS.md) on the same 438 WFI09/F146 visits. It holds the target photometry, DQ masks, paired search visits, 1% injection draws, blind search grid, and recovery criteria fixed. It re-extracts the aperture error components from the verified native stamps and checks the original target flux and total error on every search visit. The injections are in the measured light curves.

## Training and evaluation

The calibration draws on the archived dense controls and the geometric bright-star catalog. It excludes the eight evaluation stars, their stamp IDs, and sources within six arcseconds of an evaluation star. It learns the new error scale and alert thresholds from the remaining usable stars in the development and fresh patches. The WFI09 holdout patch serves as a separate diagnostic for how the thresholds transfer to other stars. The two target patches and the auxiliary patch share detector visits.

The comparison propagates three error estimates through the same search.

| Error estimate | Calibration |
| --- | --- |
| Level 2 only | Propagate the pixel `ERR` array through the fixed-background, throughput, and neighbor-subtraction aperture weights. |
| Transferred scale | Multiply those errors by a scale predicted from the development stars. A robust fit models the adjacent-visit scatter as the quadrature sum of a scaled Level 2 term and a fractional floor. The fit uses first differences within five minutes in the same observing segment. |
| Locally studentized score | Keep the Level 2 relative weights and estimate a scalar from the normalized first-difference MAD of each curve. Apply that same statistic to every shifted null and injected curve. The eight evaluation stars do not train any coefficient or threshold. The statistic estimates a scale from the curve under test. |

For each estimate, the blind threshold is the 99th percentile of the maximum template scores from 512 within-segment circular shifts per eligible development star. The transferred development scores leave out each star's footprint when predicting its scale. An independent threshold uses the same shifted curves with a fixed template for the known-ephemeris comparison.

Core fit inflation and the disagreement between the two aperture PSF models are recorded separately. The two PSF light curves can disagree in both their mean flux and visit-to-visit behavior. The empirical scale calibration absorbs scatter present in the development light curves.

## Results

The error model and alert thresholds used 26 separate stars in nine stamp footprints. The direct transfer fit estimated a Level 2 multiplier of 1.276 and a fractional scatter floor of 1.068%. The exact same 2,080 of 2,560 injections met the three-event coverage rule for every method.

| Error estimate | Blind recovery on covered trials | Blind recovery on all trials | Recovery at known ephemeris, covered | Alerts on eight bright curves | Alerts on 16 auxiliary curves |
| --- | ---: | ---: | ---: | ---: | ---: |
| Previous frozen errors | 1 / 2,080 (0.048%) | 1 / 2,560 (0.039%) | 1,394 / 2,080 (67.0%) | 0 | Not tested |
| Level 2 only | 1,574 / 2,080 (75.7%) | 1,574 / 2,560 (61.5%) | 2,043 / 2,080 (98.2%) | 0 | 5 |
| Transferred scale | 306 / 2,080 (14.7%) | 306 / 2,560 (12.0%) | 2,073 / 2,080 (99.7%) | 0 | 6 |
| Locally studentized score | 1,711 / 2,080 (82.3%) | 1,711 / 2,560 (66.8%) | 2,070 / 2,080 (99.5%) | 0 | 0 |

The transferred model assigned a median per-visit error of 1.16% to the bright stars and had a median formal depth uncertainty of 0.207 percentage points. The locally studentized score used a median per-visit error of 0.886% and a median depth uncertainty of 0.151 percentage points. Across the eight stars, its covered-trial recovery ranged from 43.6% for development source 5287 to 97.7% for fresh source 4451. The repeated trials share the same stars and visits.

On the bright stars, the median of the eight per-star Level 2 errors was 0.351%, the median adjacent-visit scatter was 0.885%, and the median previous formal error was 5.60%. The typical absolute PSF-model offset was 3.69%, with a typical within-star scaled MAD of 1.52%. Treating the full PSF-model difference as independent visit noise was overly conservative for these curves. The alternative model's flux difference also varied appreciably from visit to visit.

Studentization cleared 80% for the covered trials in this precision-selected cohort. The all-trial recovery was 66.8%. The eight bright controls were screened for low scatter using these same visits, and the auxiliary patch had different precision and crowding. The zero alert counts give one-sided 95% upper bounds of 31.2% and 17.1% for the bright and auxiliary cohorts respectively under independence. Keep these counts separate. This run provides an improved sensitivity benchmark while the below-1% false-alert gate remains open.

## Reproduction

```bash
bash scripts/run_roman_lmc_night.sh --continue-from 20261210T200512Z \
  --recalibrate-bright 20261211T042217Z
```

The command reuses the pinned Docker image, with networking disabled, 1.5 CPU cores, 2 GiB RAM and RAM-plus-swap, and one numerical thread. It writes stages and resource samples under `tmp/roman-lmc-night/` and checksums the archive and SQLite snapshot under `outputs/roman-lmc-night/`. The optional `--error-components-from` argument reuses an archived decomposition from the same bright and control inputs.

Run `20261211T043617Z` contains the verified results and the SQLite ledger. Peak measured CPU was 1.00 core and peak container memory was 447 MiB. An earlier pass failed to serialize a catalog metadata field after matching the archived fluxes and masks. The corrected retry passed all eight output checksums and SQLite integrity. The original frozen scorer replay in run `20261211T043715Z` matched the archived CSV and JSON byte for byte.

Run `20261211T043745Z` reused the verified error components and reproduced the calibrated per-star CSV and summary JSON byte for byte.
