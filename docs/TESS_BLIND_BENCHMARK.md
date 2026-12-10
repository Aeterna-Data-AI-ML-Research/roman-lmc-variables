# Held-out TESS transit benchmark

9 December 2026

The Roman commissioning data fell short of the 1% blind recovery goal. This benchmark tests the replacement search workflow on calibrated TESS light curves. [Roman decision](LMC_TRANSIT_READINESS.md#independent-patch-and-dataset-decision)

## Cohorts and release gate

Select 75 eligible stars from each of Sectors 2, 4, 7 and 8 in a seeded order from the official SPOC light-curve product lists. Deduplicate TIC IDs across sectors and exclude the WASP-18 b development target. Acquire five additional eligible stars per sector in the same order and reserve them for the candidate search. Sample selection uses successful FITS verification, finite TESS magnitude, at least 9,000 clean samples and at least 22 days of coverage. Sector 7 replaced Sector 6 during acquisition because Sector 6's 21.77-day span fell below the coverage cutoff. The sector change occurred before any benchmark scoring. [MAST TESS product lists](https://archive.stsci.edu/tess/bulk_downloads/bulk_downloads_ffi-tp-lc-dv.html) · [TESS Sector 6 summary](https://heasarc.gsfc.nasa.gov/docs/tess/sector6_summary.html)

Use quality-zero PDCSAP fluxes and inject one 1% box transit at the original time stamps per test star. Assign periods evenly across 0.8–1.5, 1.5–3 and 3–5 days with random periods and phases within the assigned interval. Use durations of 1.5, 2, 2.5 or 3 hours. Apply the same ten-minute weighted binning, rolling-median normalization, noise floor, box least squares search and vetting rules before and after injection. The search sees only the time, flux and uncertainty. Each input FITS checksum is verified again offline.

An alert requires a box score of at least 12 in depth signal to noise, a fitted depth of 0.3–2.2%, and at least three positive events supported by nearby baseline measurements. Veto large odd/even depth differences. Recovery additionally requires the fitted period within 1% and at least 50% overlap by the intersection-over-union of sampled in-transit time stamps. Report both all-trial and coverage-conditional rates. The gate uses all 300 attempted injections, so insufficient coverage counts against recovery. The unmodified curves are controls for the provisional alert workload. They can contain real astrophysical signals and are not certified planet-free.

Run the candidate search only if recovery reaches 80% and the one-sided 95% exact binomial upper bound on the unmodified alert rate is below 1%. The bound is nominal and assumes independent target alerts. Targets observed in the same sector can share systematic signals. Any passing shortlist contains unvetted alerts and requires independent follow-up.

## Reproduce

Run from the project root. Stage live databases under the project-owned `tmp` directory. All three stages use the existing 1.5 CPU, 2 GiB memory, 2 GiB memory-plus-swap, and single numerical-thread caps. Only archive retrieval uses the network.

```sh
set -e
set -o pipefail
export TMPDIR="$PWD/tmp"
work="$PWD/tmp/tess-blind"
mkdir -p "$work"/{acquire,benchmark,candidates} data/tess-blind
COPYFILE_DISABLE=1 tar --format ustar --no-xattrs -cf - Dockerfile requirements.txt src/*.py config/pilot-products.json |
  docker build --platform linux/arm64 -t roman-tess-blind -

limits=(--cpus=1.5 --memory=2g --memory-swap=2g -e OMP_NUM_THREADS=1
  -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e TMPDIR=/output)
docker run --rm "${limits[@]}" \
  --mount "type=bind,source=$PWD/data/tess-blind,target=/data" \
  --mount "type=bind,source=$work/acquire,target=/output" \
  --entrypoint python roman-tess-blind /app/src/tess_blind_benchmark.py acquire
docker run --rm "${limits[@]}" --network none \
  --mount "type=bind,source=$PWD/data/tess-blind,target=/data,readonly" \
  --mount "type=bind,source=$work/benchmark,target=/output" \
  --entrypoint python roman-tess-blind /app/src/tess_blind_benchmark.py benchmark
docker run --rm "${limits[@]}" --network none \
  --mount "type=bind,source=$PWD/data/tess-blind,target=/data,readonly" \
  --mount "type=bind,source=$work/benchmark,target=/gate,readonly" \
  --mount "type=bind,source=$work/candidates,target=/output" \
  --entrypoint python roman-tess-blind /app/src/tess_blind_benchmark.py candidates
```

## Verified result

| Metric | Result | Gate |
| --- | ---: | ---: |
| Blind 1% recovery | 194 / 300 (64.7%) | At least 80% |
| Injections with sufficient event coverage | 300 / 300 | Included in recovery denominator |
| Unmodified alerts | 10 / 300 (3.33%) | Counted conservatively for the alert gate |
| One-sided 95% upper bound on alert rate | 5.59% | Below 1% |
| Candidate stars searched | 0 / 20 | Both gates must pass |

Recovery was 10/30 for TESS magnitudes below 8, 59/110 for magnitudes 8–10, 92/107 for magnitudes 10–12, and 33/53 at 12 or fainter. The three prespecified period bands recovered 68, 65, and 61 of 100 trials. The aggregate gate is the release decision. The magnitude results are diagnostic and use the same scored cohort.

Assigning each miss to its first diagnostic failure, 76 matched the sampled injection window and period and were rejected by the odd/even check. Another 23 missed the injected ephemeris or sampled window, four had too few significant consistent events, and three fell below the search signal-to-noise cut. The odd/even veto accounted for most misses among the brighter targets. Test event-depth estimates on native 2-minute samples and include a local noise term calibrated from adjacent out-of-transit windows. Tune the revised veto on development stars and validate it on a fresh cohort. Preserve the unmodified-alert gate and include eclipsing binaries and matched noise controls in development.

None of the ten unmodified alerts joined to an ExoFOP TOI by TIC ID. TIC 50380257 matched the TESS eclipsing-binary catalog at 1.348285 days, close to the fitted 1.348216 days. The other nine alerts had no TIC match in either catalog and remain unvetted. The frozen gate counts all ten alerts. [ExoFOP TOI catalog](https://exofop.ipac.caltech.edu/tess/view_toi.php) · [MAST TESS eclipsing-binary catalog](https://stdatu.stsci.edu/hlsp/tess-ebs)

The final image was rebuilt after a SQLite logging field collided with the gate event status argument. A second offline scoring pass reproduced the complete trial and stratum CSVs byte for byte, and the corrected gate stage logged that it searched zero targets. The verified scoring pass peaked at 0.55 CPU core and 122 MiB working memory. Acquisition, scoring and gate artifacts are under `outputs/tess-blind/`. Each archived SQLite database passed integrity checks. The input manifest and FITS files are under `data/tess-blind/`.
