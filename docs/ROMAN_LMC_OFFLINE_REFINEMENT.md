# Roman LMC offline follow-up

10 December 2026

This run used the archived discovery queue and photometry, the existing Level 2 files, and the cached Dataset Q cutouts. All stages ran in the same Docker image with `--network none`, 1.5 CPU cores, 2 GiB memory and memory-plus-swap, and one numerical thread. No pixels were downloaded. The original run remains the comparison baseline. The current workflow writes replacement color and localization evidence and a corrected ranking in a separate archive. [Original discovery run](ROMAN_LMC_ACTIVE_DISCOVERY_RUN.md)

Replay requires the local Docker image and four-patch archive produced by the original run, including the candidate queue, checksum manifest, and four `*_pixels.npz` checkpoints. Keep the first and alternate Dataset Q cutouts, the native Dataset M cutouts, the `lmc-sample` and `lmc-holdout` Level 2 archives, and the official Dataset M visit list at their documented paths. The launcher bind-mounts the source checkout, so it can reuse the existing image. The reports and scripts are versioned in Git. The science caches and results archive are stored locally.

```bash
bash scripts/run_roman_lmc_discovery.sh offline all
sqlite3 -readonly outputs/roman-lmc-discovery/offline-refinement/progress.sqlite3 'PRAGMA integrity_check;'
```

Run the color, localization, and ranking stages with `offline colors`, `offline differences`, `offline rerank`, and `offline archive`. Working data and the live ledger are under `tmp/roman-lmc-discovery/offline-refinement/`. The archived queue and original results are mounted read-only. The reports, tables, pixel stamps, and SQLite snapshot are under `outputs/roman-lmc-discovery/offline-refinement/`. The historical fixed-period commands `offline independent` and `offline independent-early` are documented at commit `5f6f458`. The current `offline independent` command runs both blocks with the [59-lead aperture verifier](ROMAN_LMC_INDEPENDENT_CONFIRMATION.md) and archives the new results separately.

The archived SQLite ledger passed `PRAGMA integrity_check`, and SHA-256 read-back verified 151 artifacts. Use `difference_localizations.csv` for the 79 localization decisions, `pointing_review_queue.csv` for the capped corrected queue, and `q1272_aperture_exposures.csv` for the per-exposure color inputs and quality flags.

## The 12 independent leads

All 12 sources with `PENDING_INDEPENDENT_SIGNAL_REVIEW` received a fixed-period target and neighbor scene fit on the verified late-block exposures absent from the discovery sequence. The same archived exposure was decoded once for all applicable scenes. The fit trained its PSF locally and used separate ensemble stars for differential calibration. Each lead had 21–23 covered visits and 16–23 usable target measurements. **Zero of 12 reproduced their proposed period.** The smallest conditional target p-value was 0.132 for `wfi09-fresh/2986`, against the familywise threshold of 0.0042. The early block provided 13 and 18 usable visits for `wfi09-holdout/4447` and `wfi09-holdout/4796`. Their target p-values were 0.334 and 0.586. The per-source coverage, fluxes, and fixed-period fits are in the two independent reports and their associated directories.

## Source 1272 colors

Fit and subtract the neighbors on the native pixels, then apply a fractional weighted 3-pixel aperture and a local planar sky fit. Propagate the uncertainty of neighbor subtraction through the same pixel weights. The systematic floor comes from the larger of the independent PSF disagreement or held-out comparisons between the 3-pixel core and a wing-only model. It scales with the target and subtracted light. The delivered calibration uncertainty and observed aperture-core residual scatter also enter the error. Admit at most 10% flagged aperture weight in the wings, require all pixels within 1.75 pixels of the center to be clean, and compute the throughput using the remaining weights. Use the first qualified dither in each band and flag disagreement above 3σ when a second usable measurement exists.

| Band | Neighbor-subtracted flux (μJy) |
| --- | ---: |
| F087 | 4.82 ± 1.51 |
| F106 | 5.13 ± 1.42 |
| F129 | 4.07 ± 0.69 |
| F146 | 3.11 ± 0.80 |
| F158 | 4.01 ± 1.30 |
| F184 | 3.88 ± 0.95 |

Six bands exceeded 3σ and yield 15 pairwise colors. For example, F106−F158 is **−0.27 ± 0.46 AB mag**. The two measurements were taken about 8.6 hours apart, and the reported photometric error excludes variability between epochs. F062 and F213 fall below 3σ in this extraction. The F213 aperture estimate is **1.27 ± 0.43 μJy**. Retain the previous F213 scene-fit result separately. The six aperture bands provide preliminary color measurements while the source classification remains open.

## High-minus-low localization

Reprocessed all 79 alerts previously unresolved in the native-scene fit. The stage subtracts a constant stellar scene and per-epoch sky in native pixels, forms phase-aligned high-minus-low residual stamps, and fits the target and neighbor templates on the same grid. It propagates the interpolation weights into the reported variance and inflates uncertainties for output-pixel correlations and excess residuals. Candidate support also requires consistent sign and significance across two time splits and no comparably large competing source. Synthetic checks with subpixel shifts distinguished a variable target, a variable neighbor, and a constant scene.

The difference stamps support **31 targets** and favor **one neighbor**. They leave 46 alerts unresolved and one with insufficient usable stamps. The neighbor case is `wfi09-holdout/9731`, whose difference signal favors source `9703`. These tests use the same discovery epochs and selected extrema. They improve attribution and leave independent variability confirmation open.

## Pointing correction before the review cap

Measure detector X/Y shifts from the ensemble, project onto the 23.42-minute fundamental, and fit per-source coupling using four interleaved time-block folds. Each held-out prediction uses other blocks from the same source. Fit local segment intercepts as nuisance terms, retain the original cadence and error masks, and recalibrate alert thresholds on the same development-star cohorts. Recompute all three variability scores before applying the 50-alert limit per patch.

| Metric | Original | Pointing-corrected |
| --- | ---: | ---: |
| Scored sources | 25,998 | 25,998 |
| Queued alerts | 152 | 148 |
| Queued periods in 22.8–25.2 minutes | 35 | 14 |
| Raw alerts in 8,547 unmodified controls | 53 | 53 |

Fifteen sources entered the queue, including 12 that crossed the detection threshold for the first time. Among the entrants, `wfi09-holdout/1180` and `/9057` were selected by the periodicity detector at 64.71 and 94.58 minutes. These are review leads. Signal-preservation trials on the archived light curves retained median amplitudes near unity at 33 and 66 minutes where evaluable. At 23.42 minutes, they retained only 32–40% of the injected amplitude across patches. Keep both rankings when reviewing plausible variables near the pointing period.
