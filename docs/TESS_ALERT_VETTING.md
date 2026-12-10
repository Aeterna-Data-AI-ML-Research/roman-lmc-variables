# TESS alert audit and independent vetting test

This experiment starts from the five unmodified alerts in the [native-cadence benchmark](TESS_NATIVE_TRANSITS.md#results). Both prior benchmark cohorts are now development data. The 300 new holdout stars and 20 separately reserved candidate stars have no TIC overlap with either prior 320-star manifest. Selection uses the same Sectors 2, 4, 7 and 8 and the same archive and coverage cuts. [MAST TESS light-curve products](https://archive.stsci.edu/missions-and-data/tess/data-products.html)

## Diagnose the five alerts

Verify the five SPOC target-pixel products against the TIC IDs. Reproduce the alert period and duration from the light curve. Fit each pixel's decrement against a local linear baseline at that ephemeris, average the decrements across events, and estimate the centroid of the compact positive difference. Compare it to the catalog target projected into the target-pixel WCS. Report leave-one-event-out centroid dispersion and the significance of the strongest pixel. Compare flux and pointing diagnostics at the transit ephemeris and look for an additional recurring dip between phases 0.20 and 0.80. Repeat the difference-image calculation at the strongest secondary and check the quarter phases for aliases. [SPOC data-validation diagnostics](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/active-missions/tess/_documents/EXP-TESS-ARC-ICD-TM-0014-Rev-F.pdf#page=79)

The pixel centroid is a diagnostic, with event-to-event uncertainty and an unmodeled systematic from the pixel response. A clear displacement can establish that the measured event is off target. Subpixel offsets do not identify a specific blended star. A second shallow recurring dimming can support an eclipsing-system or alias interpretation without determining the orbital period or host.

## Development and blinded holdout

Keep the previous native two-minute primary fit and five-sigma odd/even rule. For alerts that pass them, fit potential secondaries at 13 equally spaced phases from 0.20 to 0.80, excluding the primary samples. Fit the first two harmonics outside the primary and compare their amplitudes with its depth. Fit the same primary template to the aperture flux, background, pointing and pointing-corrected centroids. Synthetic signals are 1% deep in PDCSAP, with aperture-flux injections scaled by CROWDSAP. Telemetry is unchanged. These are light-curve vetting tests. Target-pixel measurements diagnose the historical alerts and do not enter the release gate.

Test the finite grid of secondary-to-primary depth ratios (0.10, 0.20, 0.35, or disabled), harmonic-to-primary amplitude ratios (0.20, 0.35, 0.60, or disabled), telemetry significance limits (4, 6, or disabled), and aperture corroboration (enabled or disabled). Secondary and harmonic vetoes also require five-sigma significance. The aperture veto requires a five-sigma shortfall from the crowding-adjusted depth and less than three-sigma support in SAP. Select the lowest alert count among development rules that pass both gates. With no such rule, choose the lowest alert count among rules with at least 80% recovery, or the lowest alert count overall if necessary. Break ties with higher recovery and the fixed grid order. Hash the code and development manifests at the freeze and check them before opening the new holdout. Use the same rule on the injected and unmodified curves.

The release requires at least 80% blind recovery over all 300 1% injection attempts and a one-sided 95% exact binomial upper bound below 1% on alerts in unmodified curves. The binomial bound assumes independent alerts and is nominal for stars sharing instrument and sector systematics. The candidate stage opens the reserved light curves for scoring only once both gates pass, with matching code, holdout manifest and calibration hashes.

## Run

Build the Docker image with the [native-cadence tar command](TESS_NATIVE_TRANSITS.md#reproduce), replacing its tag with `roman-tess-vetting`. Use `/app/src/tess_alert_vetting.py` as the entry script. Use the same 1.5 CPU cores, 2 GiB memory, 2 GiB total memory plus swap, and one numerical thread. Use the project-owned `tmp/tess-vetting/` directory for staging, with each stage mounted at `/output`. Enable networking only for archive downloads. Mount data read-only for all offline stages.

| Stage | Required mounts besides its writable `/output` |
| --- | --- |
| `acquire` | `data/tess-vetting/` writable at `/data`, `data/tess-native/` at `/previous`, `data/tess-blind/` at `/oldest` |
| `audit` | `data/tess-native/` at `/previous`, `data/tess-vetting-pixels/` at `/pixels`, `outputs/tess-native/development/` at `/native` |
| `develop` | `/previous`, `/oldest` and `/native` as above |
| `holdout` | Fresh `/data`, `/previous`, `/oldest` and the new development results at `/calibration` |
| `candidates` | Fresh `/data`, new development results at `/calibration`, and fresh holdout results at `/gate` |

Run offline steps with `--network none`. The archive logs capture each target, and every science stage writes a separate SQLite log.

For the targeted audit, use the five prior manifest products and replace `_lc.fits` with `_tp.fits` in each MAST product name. Save the verified target-pixel files under `data/tess-vetting-pixels/`. The supplemental secondary-localization script is archived with the audit and runs inside the same image with the `/previous`, `/pixels`, and `/output` mounts from the audit step and `PYTHONPATH=/app/src`.

## Five-alert findings

Each alert had another recurring dip with a depth of 45–107% of the apparent primary. The aperture flux also supported all five primary signals, with signal to noise of 10–55. No primary showed a four-sigma signature in the background or measured pointing. The evidence favors stellar dimmings and blending as explanations for the alerts. The data support the following source-level conclusions.

| TIC | Evidence | Interpretation |
| --- | --- | --- |
| 197866263 | A 9.2σ dip at phase 0.65 had 45% of the primary depth. The harmonic amplitude was 59% of primary depth. The two difference centroids were 0.54 pixels apart and CROWDSAP was 0.34. SIMBAD identifies a multiple system. | Blended stellar variability is favored. The individual component remains unresolved. |
| 207211020 | All four quarter phases at the reported 1.03105-day period show similarly deep dips, at 12–19σ. The primary and strongest additional dip are within 0.29 pixels of the target. | The reported period is an alias of a pattern that repeats about every 0.2578 days. A binary with similar alternating eclipses is plausible. The physical orbital period remains open. |
| 365299360 | The primary difference centroid is displaced by 2.47 pixels with a 0.075-pixel leave-one-event-out dispersion. The additional phase-0.30 dip has a different difference centroid, 2.59 pixels from the primary. | The primary alert is off-target contamination. The two signals have different locations. |
| 25153167 | The primary is near the target and the phase-0.30 dip is 1.31 pixels away, with a 0.11-pixel dispersion and 5.5σ peak pixel. | The light curve contains a nearby contaminating dimming. The cause of the primary remains unresolved. |
| 471012349 | The phase-0.50 dip is 96% as deep as the primary and 20.0σ. Their difference centroids agree within 0.045 pixels, and significant centroid motion accompanies the primary. | A shared unresolved stellar source with two nearly equal minima is favored. An eclipsing binary is plausible. |

The subpixel centroid offsets carry an additional pixel-response uncertainty. These measurements do not establish an orbital solution. The archived diagnostic files include the target and difference positions in sky coordinates and the event-level checks. [SIMBAD multiple-star entry for TIC 197866263](https://simbad.idia.ac.za/simbad/sim-id?Ident=%405128036&Name=PM+J03419-5542N&submit=submit)

The wider TIC search did not uniquely identify the displaced sources. For TIC 365299360, the nearest listed object was 26.2 arcseconds from the fitted primary difference centroid. For TIC 25153167, the nearest listed object was 18.8 arcseconds from the additional dip centroid. [TESS Input Catalog](https://mast.stsci.edu/portal/Mashup/Clients/Mast/Portal.html)

## Development result

The frozen rule rejected a secondary at least 20% as deep as the primary if its significance reached five sigma. It also rejected a phase-correlated centroid, pointing, or background signal at six sigma. The harmonic and aperture corroboration vetoes were disabled by the development selection. The rule recovered 543/600 (90.5%) injections compared with 544/600 before the additional vetoes, and reduced unmodified alerts from 10 to zero across the development sample.

The frozen rule retained WASP-18 b in the separate cached known-planet control. The measured secondary was significant but only 4.3% as deep as its 0.977% primary, below the 20% depth-ratio veto.

## Fresh holdout and candidate decision

| Metric | Native fit before additional vetoes | Frozen vetting | Release gate |
| --- | ---: | ---: | ---: |
| Blind recovery of injected 1% transits | 273 / 300 (91.0%) | 273 / 300 (91.0%) | At least 80% |
| Alerts on unmodified curves | 5 / 300 | 4 / 300 (1.33%) | Assessed by the confidence bound |
| One-sided 95% exact upper bound | 3.47% | 3.03% | Below 1% |

All 300 injections had adequate coverage. The additional vetoes removed one alert, TIC 52284854, whose light curve showed both a secondary and a phase-correlated centroid shift. The four surviving alerts cover several physical cases.

- TIC 152476657 matches the known planet WASP-120 b, at 3.61044 days in this run against the published 3.61121-day period. [Published TESS transit fit](https://ntrs.nasa.gov/api/citations/20220003072/downloads/Colon_A%20Uniform%20Search%20for%20Nearby%20Planetary.pdf#page=13)
- TIC 300871545 recovered TOI 184.01 at 4.81703 days. The ExoFOP snapshot lists it as an eclipsing-binary false positive. Its secondary measured only 4.8% of primary depth and therefore passed the 20% veto. [ExoFOP TOI catalog](https://exofop.ipac.caltech.edu/tess/view_toi.php) · [SPOC validation report](https://ntrs.nasa.gov/api/citations/20190032046/downloads/20190032046.pdf?attachment=true#page=78)
- TIC 364398342 is the published variable V374 Car. Its out-of-transit harmonic amplitude exceeded the fitted transit depth. Stellar variability is the favored explanation for this alert. [TESS study of Be-star variability](https://academic.oup.com/mnras/article/493/2/2528/5731872)
- TIC 80337451 had strong harmonic modulation and centroid signals just below the frozen cutoff. The origin of the apparent transit remains unresolved.

The original release gate counts all alerts on unmodified curves, including known planets. The post-run classifications explain the remaining alerts and leave the frozen result unchanged. The alert bound exceeded the threshold, so the candidate command logged zero of 20 targets searched.

Docker was interrupted after 203 holdout stars. The complete restart reused the frozen calibration and reproduced all 203 logged per-star measurements exactly. The final holdout peaked at 0.72 CPU cores and 287 MiB working memory. Code hashes, cohort separation, output counts, and all ten archived SQLite databases were verified. Full audit, development, holdout, and gate artifacts are under `outputs/tess-vetting/`.
