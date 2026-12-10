# Native-cadence TESS transit validation

Use the previous 300-star benchmark as the development cohort because its outcomes informed the new fitter. The earlier 20 candidate stars remain excluded. The fresh sample has 75 benchmark stars and five reserved candidate stars from each of TESS Sectors 2, 4, 7 and 8. All 320 fresh TIC IDs are disjoint from all 320 previous IDs. Selection and FITS checks use the earlier archive, quality and coverage rules. [Previous benchmark](TESS_BLIND_BENCHMARK.md)

## Fit and calibrate

The initial blind search still uses ten-minute bins to locate a peak. Refine the period, central time and duration around that peak using quality-zero original samples. Fit each event on the original two-minute fluxes with a linear local baseline and an exposure-integrated box template. Keep events with at least half of the nominal in-transit coverage and eight usable samples on each side. Combine the formal depth error with an excess variance term estimated from adjacent out-of-transit block means. Inflate the odd/even difference uncertainty if events scatter more than those errors predict within either parity. Save individual depths, uncertainties and sampled coverage for every fit. [SPOC odd/even diagnostic](https://ntrs.nasa.gov/api/citations/20205008729/downloads/EXP-TESS-ARC-ICD-TM-0014-Rev-F_v2.pdf#page=78)

Test an odd/even veto at 2, 3, 4, 5 or 6 standard deviations, with a fractional depth tolerance of 0%, 5%, 10% or 20%. Reject a signal only when the depth difference exceeds both limits. Use the development stars to choose the highest recovery among rules that pass both gates. If none pass, choose the highest recovery among rules that yield at most the legacy unmodified-alert count. If no rule satisfies that condition, choose the lowest alert count and then the highest recovery. Break remaining ties with the smaller fractional tolerance and significance threshold. Freeze the rule with hashes of both source files and the manifest before reading holdout light curves.

The fresh holdout compares the earlier and native pipelines on identical 1% injected signals, periods, durations, time stamps and unmodified curves. A recovery still requires the period within 1% and sampled-window overlap of at least 50%. The release gates remain at least 80% recovery over all 300 attempts and a one-sided 95% exact binomial upper bound below 1% on unmodified alerts. Such alerts count against the gate regardless of whether they originate in the instrument, a binary or a planet. The nominal bound treats alerts as independent. The candidate command checks the holdout, calibration and code hashes and requires both gates before it reads any of the 20 reserved light curves for scoring.

## Reproduce

From the repository root, keep downloaded FITS files in `data/tess-native/` and working data and SQLite checkpoints under the workspace's `tmp/tess-native/`. The analysis uses the same CPU, memory, swap, and numerical-thread limits as the earlier benchmark. Mount science files read-only for analysis and disable its network access.

```bash
set -e
set -o pipefail
export TMPDIR="$PWD/tmp"
work="$PWD/tmp/tess-native"
mkdir -p "$work"/{acquire,development,holdout,candidates} data/tess-native
COPYFILE_DISABLE=1 tar --format ustar --no-xattrs -cf - \
  Dockerfile requirements.txt src/*.py config/pilot-products.json |
  docker build --platform linux/arm64 -t roman-tess-native -

limits=(--cpus=1.5 --memory=2g --memory-swap=2g -e OMP_NUM_THREADS=1
  -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e TMPDIR=/output)
previous="type=bind,source=$PWD/data/tess-blind,target=/previous,readonly"
development="type=bind,source=$PWD/data/tess-blind,target=/data,readonly"
fresh="type=bind,source=$PWD/data/tess-native,target=/data,readonly"
calibration="type=bind,source=$work/development,target=/calibration,readonly"
script=/app/src/tess_native_transits.py

docker run --rm "${limits[@]}" --mount "$previous" \
  --mount "type=bind,source=$PWD/data/tess-native,target=/data" \
  --mount "type=bind,source=$work/acquire,target=/output" \
  --entrypoint python roman-tess-native "$script" acquire
docker run --rm "${limits[@]}" --network none --mount "$development" \
  --mount "type=bind,source=$work/development,target=/output" \
  --entrypoint python roman-tess-native "$script" develop
docker run --rm "${limits[@]}" --network none --mount "$fresh" --mount "$previous" \
  --mount "$calibration" --mount "type=bind,source=$work/holdout,target=/output" \
  --entrypoint python roman-tess-native "$script" holdout
docker run --rm "${limits[@]}" --network none --mount "$fresh" --mount "$calibration" \
  --mount "type=bind,source=$work/holdout,target=/gate,readonly" \
  --mount "type=bind,source=$work/candidates,target=/output" \
  --entrypoint python roman-tess-native "$script" candidates
```

## Results

The known-planet control recovered WASP-18 b at 0.941394 days and 0.977% depth, with 27 consistent native-cadence events. The separately seeded 1% smoke test recovered a depth of 0.996%. The first development attempt failed when a NumPy boolean reached the SQLite JSON writer. An explicit conversion fixed the logging error before the successful calibration and holdout runs.

No development rule passed the alert gate. The documented fallback selected a five-sigma odd/even limit with no additional fractional tolerance. On development stars this configuration recovered 270/300 injections and flagged 5/300 unmodified curves, compared with 194 recoveries and 10 alerts from the earlier method. The frozen holdout comparison used new stars for both methods.

| Fresh holdout metric | Earlier method | Native fit | Gate |
| --- | ---: | ---: | ---: |
| Recovered blind 1% injections | 192 / 300 (64.0%) | **274 / 300 (91.3%)** | At least 80% |
| Unmodified light curves flagged | 8 / 300 (2.67%) | **5 / 300 (1.67%)** | Evaluated by the confidence bound |
| One-sided 95% upper bound on alert rate | 4.76% | **3.47%** | Below 1% |

All 300 holdout injections had enough coverage. The native pipeline retained all 192 earlier recoveries and added 82. Of the 26 remaining misses, 17 had the wrong ephemeris or sampled window and nine failed the event checks upstream of odd/even vetting. None failed the odd/even check alone. None of the five unmodified alerts matched the previous ExoFOP TOI or MAST TESS-EB catalog snapshots by TIC ID. Their physical causes remain unvetted. [ExoFOP TOI catalog](https://exofop.ipac.caltech.edu/tess/view_toi.php) · [MAST TESS eclipsing-binary catalog](https://stdatu.stsci.edu/hlsp/tess-ebs)

The recovery gate passed and the alert gate failed. The candidate stage logged zero of 20 targets searched. The holdout stage stored 6,640 individual event fits, including both injected and unmodified curves. Peak holdout usage was 0.53 CPU core and 128 MiB working memory. All four SQLite integrity checks passed. Archived reports, event fits, trials and logs are in `outputs/tess-native/`.
