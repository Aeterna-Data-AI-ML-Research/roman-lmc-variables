# Overnight Roman photometry pilot

## Scope

Use the three verified WFI09/F146 Level 2 exposures from program 1018. The visits end in `2194`, `2195`, and `2196` and span just under four minutes. Use them to build and test real-image photometry, estimate short-baseline repeatability, and produce a list of flux excursions for manual review.

The run starts immediately and has no clock deadline. Continue while processing or verification remains, unless the user stops the run. Keep code changes local and preserve the current working tree. Use the existing Docker installation and the three local exposures. Run with 1.5 CPU cores, 2 GiB RAM, no container swap, and one thread per numerical library. Record CPU and memory samples in `outputs/overnight/resources.csv`.

## Build and run

Track the real run in `outputs/overnight/progress.sqlite3`. Mount that directory as `/output` and pass `--progress-db /output/progress.sqlite3` to `--verify-only`. In the real-image pilot CLI, reuse `progress_run` from `src/progress.py` to record the selected patch, source detection, astrometric alignment, ePSF fit, each visit’s photometry, candidate review, and the report write. Mark failed steps and use the committed checkpoints to see where an interrupted run stopped. The simulation maintains its own database under `data/simulation/`. See the [SQLite commands in the README](PROJECT_GUIDE.md#sqlite-progress).

1. Rebuild `roman-lmc-pilot` with the pinned requirements and the clean tar context if needed. Run `--verify-only` on the three actual files with `--network none` and a read-only data mount. Rerun the separate 10-injection control and check that its report still passes.
2. Build a real-image pilot CLI in `src/`. Start with a 512 × 512 patch that has usable coverage in all three visits. Use world coordinates to map reference source positions onto each exposure and fit a small astrometric correction from bright stars when the data support it. Record the patch origin, reference exposure, offsets, and match counts.
3. Detect sources on the reference exposure and build a local empirical PSF from clean, isolated stars. Fit fluxes directly on the original detector pixels in each exposure. Record flux, uncertainty, reduced chi-squared, and data-quality flags per source and epoch. Use comparison stars to check frame-to-frame offsets and assess whether uncertainties capture the observed scatter.
4. Rank review candidates by their largest error-weighted flux change after any justified frame correction. Inspect the top candidates in the original detector cutouts for blends, bad pixels, fit residuals, and sensitivity to the common astrometric solution. Keep raw and corrected scores available for comparison.
5. Write a run summary, an epoch-photometry table, and a ranked review table under `outputs/overnight/`. Include input filenames and hashes, software versions, usable-source counts, per-epoch quality statistics, flagged objects and reasons, and the command to repeat the run. Keep simulation results under `data/simulation/`.

## Completion criteria

- All three real visits verify offline, and the separate simulated control recovers all ten injected variables.
- The report includes three-epoch flux measurements for the usable sources, an estimate of repeatability, and the number of review candidates remaining after the quality checks. A count of zero is a valid outcome.
- Any standout is labeled a preliminary excursion. Three nearby observations cannot establish a period, establish a sustained light-curve shape, or confirm a discovery. Record any evidence needed to investigate a candidate further.
- The summary identifies the last completed step and the concrete blocker if the run stops with incomplete work.
