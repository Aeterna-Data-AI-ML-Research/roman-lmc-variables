# Roman LMC discovery run

10 December 2026

The [offline follow-up](ROMAN_LMC_OFFLINE_REFINEMENT.md) adds the independent lead tests, neighbor-subtracted Dataset Q colors, high-minus-low localization, and pointing-corrected ranking from the cached data.

The [execution plan](ROMAN_LMC_ACTIVE_DISCOVERY_PLAN.md) defines the commissioned-data search. The workflow reuses `sha256:e30b983ce15858ae8408e6eb3e730d16e1580c4f93fb8809b864e65acc5ec502` with 1.5 CPU cores, 2 GiB memory and memory-plus-swap, and one numerical thread. Science inputs are read-only. Photometry, scoring, and native-pixel vetting are offline. Live files and SQLite checkpoints are under `tmp/roman-lmc-discovery/`. Resume completed extractions using their matching input and output hashes. Run from `/Volumes/pics/kaggle/roman`.

```bash
bash scripts/run_roman_lmc_discovery.sh all
sqlite3 -readonly tmp/roman-lmc-discovery/progress.sqlite3 \
  'PRAGMA integrity_check; SELECT job,status FROM runs ORDER BY id;'
```

The `all` command screens and acquires source 1272’s Dataset Q cutouts, fits the scene, and qualifies WFI01 photometry. It then searches and vets the archived Dataset M patches and verifies the exported artifacts. Add `--include-fresh` to acquire, fit, and search the extra 48-visit patch. Stages also run independently. For a second dither in bands requiring review, run `q-retry` followed by `sed`. For an interrupted independent acquisition, resume with `fresh-acquire`, then run `fresh-pixels` and the `search`, `catalogs`, and `vet` stages with `--include-fresh`. The independent acquisition resumes from SQLite digests. [Existing archive recovery method](PROJECT_GUIDE.md#archive-troubleshooting)

By default, the launcher reuses the official visit CSVs in `tmp/roman-independent-transits/metadata/` and the pinned `data/kepler-ngc6811/roman_siaf.xml`. Set `ROMAN_VISIT_LIST_DIR` and `ROMAN_SIAF_XML` to their actual paths if replaying from another checkout. Use `visits_M.csv` and `visits_Q.csv` linked by the STScI dataset overview. No new Python packages are required. [STScI commissioning visit lists](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets) · [Pinned aperture geometry and download](ROMAN_REPEATED_TRANSIT_SEARCH.md#kepler-and-ngc-6811-native-pixel-follow-up)

### Source 1272 in Dataset Q

Detector WCS headers from official PID 1006 visits showed coverage in all eight bands. The run retained one checksum-verified 241 × 241 native cutout per band, then seven alternate cutouts for the high-residual filters. The larger area provides local PSF training and replay data within the cutout storage budget. The target and neighbor were fitted simultaneously with a planar background and any overlapping detections. The Level 2 flux uses the delivered conversion and pixel-area metadata. [STScI Level 2 calibration](https://roman-docs.stsci.edu/data-handbook/wfi-data-levels-and-products)

An initial discrete median ePSF required more clean stamps than the individual cutouts supplied. The iterative ePSF permitted seven fits, all above the scene χ² cutoff. A smooth empirical profile trained on native point-source samples improved F087, F129, and F146 scene residuals and provided a usable F213 fit. The PSF choice used a separate set of local reference stars. The target errors include the two-group PSF spread and delivered conversion uncertainty. The alternate dither improved five best-scene residuals and left the list of usable bands unchanged.

| Filter | Flux (μJy) | Reduced χ² | Disposition |
| --- | ---: | ---: | --- |
| F062 | — | 14.97 | Scene residual above cutoff |
| F087 | — | 18.54 | Scene residual above cutoff |
| F106 | — | 15.41 | Scene residual above cutoff |
| F129 | — | 16.47 | Scene residual above cutoff |
| F146 | — | 42.26 | Scene residual above cutoff |
| F158 | — | 11.98 | Scene residual above cutoff |
| F184 | — | 6.08 | Scene residual above cutoff |
| F213 | **1.60 ± 0.31** | **2.86** | Measured at AB **23.39 ± 0.21** |

The reports retain the exploratory flux estimates for all fitted bands. Only F213 cleared the scene residual cutoff of 5 and the 3σ flux criterion. No color pair passed. The [RNAAS draft](discoveries/variable-stars/lmc-1272/RNAAS_DRAFT.md#exploratory-multiband-follow-up) includes the F213 result and keeps the source unclassified. Publication and DOI deposit remain manual, with actual receipts recorded through the [SQLite register](discoveries/variable-stars/lmc-1272/RELEASE.md#manual-submission-register).

### Dataset M extraction and evaluation

The catalog SNR is locked on qualification visits, and signed forced fluxes are retained on usable subsequent visits. The batch aperture was compared to the existing scalar implementation on 190 signed measurements with random masks. The largest absolute discrepancy was 1.2 × 10⁻¹⁴ in the compared output values. The original archive visit list filters the WFI01 cache to commissioning Dataset M and excludes its Dataset Q timing points. Candidate ranks use maximum scores from variability, periodic, and excursion searches calibrated on separate development stars. Variability alerts can include real stellar variability in the unmodified controls. Interpret the resulting raw alert frequencies as the rate of review triggers. Report the search and vetting controls once per patch and keep injection files separate from real candidate files.

Across the archived patches, 18,015 of 18,019 eligible stars had searchable photometry. The masks retained signed low-flux measurements and the qualifying stars covered 458 unique exposures. The review queue retained 116 of 125 raw flags after the 50-source patch cap.

| Archived patch | Visits | Scored stars | Raw flags | Unmodified review triggers |
| --- | ---: | ---: | ---: | ---: |
| WFI09 development | 120 | 8,046 | 56 | 21/2,642 |
| WFI09 holdout | 120 | 8,189 | 53 | 21/2,700 |
| WFI01 cadence | 338 | 1,780 | 16 | 5/591 |

| Signal family | Recovered / scheduled | Recovered / usable |
| --- | ---: | ---: |
| Pulsation | 56/64 | 56/63 |
| Eclipse | 35/64 | 35/61 |
| Isolated dip | 15/64 | 15/47 |
| Flare | 2/64 | 2/48 |

These native injections used depth or amplitude values of 5%, 10%, 20%, and 30%, scaled to joint native-pixel estimates of the target’s flux from qualification visits. The measurements support prioritizing pulsations. The isolated-event detectors require more validation. The repeated-transit release gate remains in the [frozen search configuration](roman-short-period-freeze.json).

Vetting the original 116 queued sources found eight known-variable associations, rejected 38 artifact-linked flags, left 58 without adequate native-pixel localization, and retained 12 with other checks open. The open cases comprise nine awaiting independent signal support, two with incomplete catalog vetting, and one with a preceding bright detector footprint. Zero cleared novelty vetting. Among the 5,933 distinct unmodified sources, 47 triggered the raw screen and 35 still triggered review after artifact rejection. The latter count includes five alerts outside the 50-source patch queue and any genuine variability in the controls. The candidate review retains the per-visit light curves, native pixel stamps, catalog distances, and fit dispositions.

### New WFI09 late-block patch

The added 1,024 × 1,024 patch starts at `(2610, 1120)` in the common WFI09 reference frame. The header screen found coverage in 120 visits and locked 48 consecutive members of that clock for acquisition. Independent sky coverage shares the same observing visits as the archival WFI09 sequence. The acquired span was 1.631 hours with a maximum 4.11-minute gap. All 48 cutouts reopened and matched their recorded checksums. Photometry scored 7,983 of 8,017 eligible stars and queued 36 flags. The unmodified controls generated 6 raw flags among 2,614 stars.

The four-patch sweep scored 25,998 stars and generated 161 raw flags, with 152 retained for detailed review. The table distinguishes recovery on the new patch from recovery across all four patches. The short independent clock sharply limits which periods can contribute two supported cycles.

| Signal family | New patch recovered / scheduled | New patch recovered / usable | All patches recovered / scheduled | All patches recovered / usable |
| --- | ---: | ---: | ---: | ---: |
| Pulsation | 10/23 | 10/10 | 66/87 | 66/73 |
| Eclipse | 4/23 | 4/7 | 39/87 | 39/68 |
| Isolated dip | 13/23 | 13/19 | 28/87 | 28/66 |
| Flare | 2/23 | 2/19 | 4/87 | 4/67 |

Across all 152 queued sources, the native-pixel and catalog review recorded 48 artifact rejections, 11 known-variable associations, and 79 unresolved localizations. The remaining 14 comprised 12 pending independent signal review, one possible persistence case, and one prioritized color follow-up. No source cleared the full novelty criteria. Of 8,547 distinct unmodified control stars, 53 triggered the raw screen and 39 still triggered review after artifact rejection. The retained count includes known-variable associations and five alerts outside the review queue.

### Prioritized follow-up for WFI09 source 8649

The independent patch’s source 8649 lies at ICRS `(80.2495886790°, −69.1471930427°)`. No entry lay within 2 arcsec in the queried variable catalogs. The target’s high-minus-low native-pixel flux contrast was 4.34σ, with smaller fitted changes for the modeled neighbors. The two temporal halves had estimated fractional sinusoid amplitudes of 1.92% and 1.52% at the selected period. The 48.92-minute peak sits at the longest admissible period for the 1.631-hour discovery sequence, and the median native-scene reduced χ² was 13.58. The review queue records this as a candidate requiring follow-up.

The target and neighbor 8608 were covered in 23 previously verified WFI09 exposures outside the discovery sequence. All 23 reopened and matched their original hashes. They span 21.21 hours and sample seven of eight phase bins at 48.92 minutes. An independently trained scene model gave a target fractional amplitude of 23.9% ± 14.2% with conditional fixed-frequency p = 0.24. The target’s reduced χ² was 42.4. The candidate period remains unconfirmed in the independent exposures.

Dataset Q coverage was verified in all eight bands, including F158 on another detector. Only F213 met the scene residual and flux thresholds, at 3.79 ± 0.46 μJy with reduced χ² of 3.08. The other seven fits exceeded the residual cutoff. The source has no qualified color pair. The follow-up therefore leaves source 8649 provisional, with its period and class open.

The targeted workflow uses `target-plan`, `target-independent`, `target-missing`, `target-acquire`, and `target-photometry`, each followed by `wfi09-fresh 8649`. The independent native fit uses archived Level 2 images and needs no network access. The acquisition stage checks actual detector WCS from official Dataset Q products before starting a full-frame transfer.

### Verified handoff

The final `archive` stage stored raw scores, the candidate queue and vetting results, light curves, native stamps, catalog data and hashes, the pointing diagnostic, Q supplements, and the SQLite snapshot under `outputs/roman-lmc-discovery/`. Injection trial tables are archived under `data/simulation/roman-lmc-discovery/`. Candidate 8649’s eight-band and independent-period evidence is in `target_followups/wfi09-fresh-8649/` within the real-results archive. The original 1272 publication supplement stays separate and ready for author review.

The largest measured container working set was about 552 MiB, and peak sampled CPU usage was 1.17 cores. SQLite integrity and the archive SHA-256 manifests passed read-back. The run recovered from temporary external-volume file visibility errors by revalidating retained checkpoints and cutouts. The original attempt statuses remain in the ledger.


### Independent WFI01 photometry qualification

On the longest continuous WFI01 segment, 30 of 182 visits were reserved for qualification and 152 for evaluation. The paired 60-minute native-pixel test scheduled six placements on 90 stars and obtained 196 matched star–event measurements. The response calibration used separate stars. In the three populated blended flux bins, the weighted aperture passed the relative ≤1.2 gate twice. Joint ePSF failed in all three.

| Blended brightness | Scored stars | Aperture empirical/formal | Joint ePSF empirical/formal |
| --- | ---: | ---: | ---: |
| Lower | 8 | **1.138, pass** | 2.736, fail |
| Middle | 5 | **1.049, pass** | 5.424, fail |
| Bright | 5 | 1.818, fail | 14.500, fail |

The isolated strata produced no per-star summaries with both qualified response calibration and enough paired measurements. The absolute 0.20 pp gate is unevaluated on WFI01. The conventional freeze remains open, and the weighted aperture remains the development baseline. [Qualification protocol](ROMAN_PHOTOMETRY_QUALIFICATION.md)

### Published-period spot check

The first patch matched `OGLE-LMC-RRLYR-12241` at 0.114 arcsec and `OGLE-LMC-DSCT-08666` at 0.131 arcsec. Their published periods are 14.586 and 2.458 hours. The blind peaks at 2.017 and 2.049 hours fall outside the 10% period agreement threshold. The usable continuous data span only 0.28 and 1.67 cycles at the published periods. These are known-variable associations with inadequate coverage for recovery at the published period. Recreate the catalog lookup and offline comparison with `known-catalogs` and `known`. [OGLE RR Lyrae periods](https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/rrlyr/) · [OGLE δ Scuti periods](https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/dsct/)

### Pointing-linked period cluster

Twenty-seven of the 100 queued sources in the two original WFI09 patches had best-fit periods between 22.8 and 25.2 minutes. The median detector-position trace of 128 comparison stars in each patch has a dominant 23.42-minute peak in both axes. The holdout patch’s comparison throughput also peaks at 23.42 minutes. Seven of 36 flags in the new patch fall in the same range, and its detector Y positions peak at 23.72 minutes. These coincidences make pointing an important alternative explanation for the period cluster. Use the separate offline `systematics` stage to reproduce the diagnostic. The original detection thresholds and dispositions are preserved.
