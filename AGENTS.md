# Agent handoff

This repository develops native-pixel Roman crowded-field photometry and tests variable-star and transit recovery. Start with [README.md](README.md), the [pilot plan](docs/ROMAN_VARIABLE_STAR_PLAN.md), and the [M13 transit benchmark](docs/M13_TRANSIT_INJECTION.md).

## Reproduce the current M13 run

- Use program 1055, CAR-912.2, WFI14/F146 Level 2 and the 12 visits in `data/m13-f146/manifest.json`. Its SHA-256 is `d8d97899437a3e436a6ea5fc0eadb29b9e79d661541808bcdd351ce3f2616539`. The transit benchmark uses the outer reference patch at `(3104, 224)` in exposure `0105502001001012001_0035`.
- The offline workflow needs `outputs/m13-comparison/m13_lmc_comparison.json` and `outputs/m13-sparse-patch/m13_sparse_comparison.json` in addition to the exposure manifest and ASDF files. Recreate missing inputs with the prerequisite commands in the README. The previous 1% results are under `data/simulation/m13-transits/`. The depth sweep has its own directory at `data/simulation/m13-transit-depths/`.
- Run analysis in Docker with 1.5 CPU cores, 2 GiB memory, a 2 GiB memory-plus-swap ceiling, one numerical thread, and `--network none`. Use read-only mounts for science inputs. On the macOS external volume, stage live SQLite writes on a local volume and copy the verified outputs back.
- Keep downloaded ASDFs, simulation outputs, and SQLite files out of Git. Reports and commands go in `docs/` and the README. Preserve the GitHub Pages site and the existing LMC analyses when integrating with remote `main`.

## Continue from the benchmark

- `src/m13_transit_injection.py` rebuilds the held-out local focus-aware PSF, injects dips into unflagged native pixels, and runs both a blind box search and a fixed-ephemeris test. For a controlled comparison, keep the stars, trial grid, masks, noise floor, and search thresholds fixed. Check that a repeat at 1% reproduces the archived controls and trial coverage.
- Report recoveries both over all injected trials and over trials with adequate usable in-transit and out-of-transit visits. Count each unmodified control light curve once across depths. Repeated phases on the same stars share pixels and visits.
- The published-period M13 test is documented separately in [M13_PERIOD_RECOVERY.md](docs/M13_PERIOD_RECOVERY.md). All four targets in that denser patch failed the photometry quality cut. Keep those results distinct from the outer-patch injection benchmark.
- The depth sweep reached 62.8% blind recovery at 20% depth on evaluable trials, and 14.1% over all trials. With the exact ephemeris supplied, conditional recovery was 89.5%. The 2% and 5% tests had zero blind recoveries. The next useful comparison is a denser cadence or a longer time baseline with the same injection harness and an independent control sample. Do not pool shared controls across depths.
