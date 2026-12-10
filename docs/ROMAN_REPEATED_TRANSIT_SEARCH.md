# Repeated-transit search for Roman F146

This benchmark asks whether weak transits add coherently across a simulated high-cadence observing season. It builds on the [120-visit LMC noise benchmark](ROMAN_DENSE_OVERNIGHT.md#verified-120-visit-results). STScI describes approximately 70.5 days of high-cadence F146 observations per season, nominally every 12.1 minutes with 66-second exposures. These simulations use independent realizations of a single season. [STScI survey implementation](https://roman-docs.stsci.edu/roman-community-defined-surveys/galactic-bulge-time-domain-survey)

## Frozen benchmark

- Each season receives a 1% intrinsic box-shaped injection with randomly drawn phase, log-uniform period from 0.8 to 5 days, and log-uniform duration from 0.5 to 2 hours. Exposure integration and the measured median extraction throughput for isolated or blended stars attenuate the observed depth. Paired unmodified light curves use identical masks and noise.
- The noise profiles come from the real joint-local decimated photometry. Each star's one-hour diagnostic supplies its white floor and depth error. One-hour scatter above that floor sets the amplitude of a stationary red-noise model with a 30-minute timescale. Random cadence losses of 8% for isolated and 35% for blended stars and a half-day gap are stress-test assumptions. The profiles represent stars with evaluable one-hour diagnostics in the commissioning sample.
- A blind box least-squares search proposes five distinct peaks. For each peak, individual exposures are integrated across the transit shape. Separate linear baselines for each event are profiled out, and the event depths are combined with inverse-variance weights to fit one shared depth. An event need not trigger on its own. The statistic uses a robust across-event scatter adjustment. Require at least three usable events. A recovered ephemeris must agree in period within 1% and predict at least 80% of the input event centers within half a transit duration.
- Freeze each arm's threshold at the greater of 6 and the strongest unmodified development statistic plus 0.15. Significant secondary or odd/even depth differences must also exceed 25% of the fitted primary depth to veto a signal. The default run uses 150 development simulations and 400 separate holdout simulations per arm, with disjoint measured profile patches and random streams. Holdout arms share simulation seeds for comparisons. Their control counts cannot be combined. Exact one-sided 95% false-alert limits are conditional on the simulated noise population.
- Compare all usable measured profiles, isolated profiles with per-visit white noise at or below 2.5%, and the same selected profiles with a hypothetical 3.3-fold improvement in both white and red noise. The third arm measures a sensitivity target. It does not model an achieved photometry improvement.
- Two alternate cohorts use injected primary and secondary eclipses at independent seeds. These adversarial signals are tallied separately from no-injection false alerts. The known-planet and archived negative controls use real TESS fluxes sampled near the Roman cadence. They validate behavior of the algorithm on reference signals with published dispositions.

## Reproduce

Build the image from the repository root using the macOS clean tar context documented for the [dense benchmark](ROMAN_DENSE_OVERNIGHT.md#reproduce-and-monitor) and tag it `roman-repeated-transits`. Run both stages from `/Volumes/pics/kaggle/roman`.

```bash
work="$PWD/tmp/roman-repeated-transits"
mkdir -p "$work/benchmark" "$work/reference"
limits=(--network none --cpus 1.5 --memory 2g --memory-swap 2g
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e TMPDIR=/output)
docker run --rm "${limits[@]}" \
  --mount "type=bind,source=$PWD/outputs/roman-dense-overnight,target=/input,readonly" \
  --mount "type=bind,source=$PWD/data/tess-transit-control,target=/control,readonly" \
  --mount "type=bind,source=$work/benchmark,target=/output" \
  --entrypoint python roman-repeated-transits /app/src/roman_repeated_transits.py
docker run --rm "${limits[@]}" \
  --mount "type=bind,source=$PWD/data/tess-candidate-search-1000,target=/control,readonly" \
  --mount "type=bind,source=$work/benchmark,target=/calibration,readonly" \
  --mount "type=bind,source=$work/reference,target=/output" \
  --entrypoint python roman-repeated-transits /app/src/roman_repeated_transits.py \
  --frozen-calibration /calibration/frozen_calibration.json
```

Archive the JSON reports, per-star simulation CSVs, SQLite ledgers, and resource logs after both databases pass integrity and status checks. The frozen Roman release gate still requires blind 1% recovery of at least 80%, a one-sided false-alert bound below 1%, and real repeated events on an independent Roman observing field. The first high-cadence survey season is planned for 2027. [Published observing schedule](https://roman-docs.stsci.edu/roman-community-defined-surveys/roman-observations-in-the-first-two-years-of-science-operations)

## Results

| Holdout arm | Recovered at 1% | Coverage | Noise-only alerts | One-sided 95% alert bound |
| --- | ---: | ---: | ---: | ---: |
| All measured profiles | 34/400 (8.50%) | 399/400 | 0/400 | 0.746% |
| Isolated and white noise ≤2.5% | 3/400 (0.75%) | 400/400 | 0/400 | 0.746% |
| Same selected profiles with 3.3× lower noise | 239/400 (59.75%) | 400/400 | 0/400 | 0.746% |

The baseline recovered 33 of 206 blend trials and 1 of 194 isolated trials. The recovered blend trials were concentrated in five source profiles, all with estimated per-visit white scatter at or below 1.27%. The isolated precision cut selected one development profile and three holdout profiles. Zero alerts among simulated noise controls establish a conditional limit for the simulated population. The data do not establish an alert rate for 400 independent observed stars.

The fixed-ephemeris diagnostic found 36, 3, and 290 of 400 injections above the corresponding blind threshold when given the exact period, epoch, and duration. The first two arms therefore remain limited by weak signal when timing is available. The hypothetical improved-precision arm still falls short of 80% with that timing, and blind search and vetting reduce its recovery further. Run the diagnostic with the same limits by mounting the LMC archive at `/input`, the completed repeated-search benchmark at `/benchmark`, and separate scratch space at `/output`. Pass `--diagnose-holdout /benchmark`.

The binary injections produced 7 of 120 surviving signals at measured noise and 55 of 120 at the improved precision. These are adversarial eclipse trials, distinct from the 400 noise-only controls in each arm. The cadence-matched TESS tests recovered WASP-18 b at 0.941718 days with 27 usable events and WASP-77 A b at 1.359852 days with 15. Physical vetting rejected the known pulsator via a secondary-like dip but passed both cataloged eclipsing binaries. TIC 404804908 appeared near half its cataloged period, 4.41408941 days. Catalog identification removed both binaries from the archived reference candidate list. [Reference target dispositions](TESS_CANDIDATE_SEARCH_1000.md#results)

The benchmark completed with peak working memory of 121 MiB and peak sampled CPU usage of 1.01 cores. The benchmark, archived references, and fixed-ephemeris diagnostic passed SQLite integrity checks. They are archived under `outputs/roman-repeated-transits/`.

### Fresh short-period simulation

The broad holdout recovered 121 of 135 improved-precision trials at 0.8–1.5 days. A new random seed then generated 400 independent seasons per arm in that narrower search range. The existing threshold and vetoes stayed frozen. Measured selected profiles recovered 6 of 400, and the 3.3× lower-noise scenario recovered 369 of 400 (92.25%). Both arms had zero alerts among 400 noise-only controls, with a one-sided 95% upper bound of 0.746% each. The hypothetical scenario's three underlying profiles had white scatter of 0.59–0.68% per visit and assumed red amplitudes of 0–0.53%. This narrows the photometric performance target for a new independent field. The simulation used fresh noise, masks, phases, periods, and durations on the same three measured source profiles. It does not supersede the failed broad-range gate or establish the false-positive rate in a real search.

Repeat with the same Docker limits and input mounts as the full benchmark, mounting its completed output read-only at `/benchmark` and separate scratch space at `/output`. Pass `--short-period-holdout /benchmark/frozen_calibration.json`. The verified SQLite log and simulation results are archived under `outputs/roman-repeated-transits/short/`.

## Empirical noise from the 72-visit patch

Use the frozen 4.25-pixel aperture photometry on WFI09. Select isolated stars that have adequate coverage and formal per-visit uncertainty at or below 0.7% in the first 36 visits. Estimate each star's noise and missing-visit fraction from the next 36 visits. Use the larger of the propagated error and measured adjacent-visit scatter for the white component. Assign any variance in excess of that floor to a red component with an assumed 30-minute correlation timescale. [72-visit photometry results](ROMAN_VISIT_PRECISION.md#verified-72-visit-results)

Run four comparisons with the frozen isolated-star threshold. Start with all adequately measured isolated stars and a 0.8–5 day period range. Repeat with the preselected stars, narrow that sample to 0.8–1.5 days, then impose a minimum red-noise amplitude of 0.3% as a stress test. Each comparison simulates 400 paired 1% injections and noise-only controls across a 70.5-day season at 12.1-minute cadence. The assumed aperture dilution reduces 1% intrinsic depth to 0.9% before exposure integration. Simulated missing visits use each star's held-out fraction and one half-day gap. The controls share a base random seed of 80731 across comparisons.

From the repository root, reuse `roman-visit-precision-followup` with the two search modules mounted read-only. Use a fresh output directory for each run.

```bash
work="$PWD/tmp/roman-empirical-transits"
mkdir -p "$work"
docker run --rm --network none --cpus 1.5 --memory 2g --memory-swap 2g \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e TMPDIR=/output \
  --mount "type=bind,source=$PWD/outputs/roman-visit-precision/longer,target=/input,readonly" \
  --mount "type=bind,source=$PWD/outputs/roman-repeated-transits/benchmark,target=/calibration,readonly" \
  --mount "type=bind,source=$work,target=/output" \
  --mount "type=bind,source=$PWD/src/roman_empirical_transit_recovery.py,target=/app/src/roman_empirical_transit_recovery.py,readonly" \
  --mount "type=bind,source=$PWD/src/roman_repeated_transits.py,target=/app/src/roman_repeated_transits.py,readonly" \
  --entrypoint python roman-visit-precision-followup /app/src/roman_empirical_transit_recovery.py
sqlite3 -readonly "$work/progress.sqlite3" 'PRAGMA integrity_check; SELECT job,status FROM runs;'
```

### Verified empirical simulation results

| Search | Recovered at 1% | Evaluable | Noise-only alerts |
| --- | ---: | ---: | ---: |
| Ten measured stars, 0.8–5 days | 132/400 (33.00%) | 400/400 | 0/400 |
| Three preselected stars, 0.8–5 days | 267/400 (66.75%) | 400/400 | 0/400 |
| Three preselected stars, 0.8–1.5 days | 337/400 (84.25%) | 400/400 | 0/400 |
| Same short-period trials with a 0.3% red-noise floor | 340/400 (85.00%) | 400/400 | 0/400 |

The three selected stars were 7792, 2795, and 5901. Their modeled white noise was 0.438%, 0.586%, and 0.658%, respectively. Their modeled red amplitudes were 0.069%, 0.292%, and 0.635%. The red-noise floor primarily changed 7792. Across the paired stress trials, 12 switched to recovery and 9 switched to a miss. Each comparison had a one-sided 95% simulated false-alert upper bound of 0.746%.

In the nominal short-period test, 192 of 197 dips of at least one hour were recovered (97.5%), compared with 145 of 203 shorter dips (71.4%). That duration split is exploratory. It points to testing the frozen short-period search on an independent Roman field with repeated real events and measuring correlated noise and coverage over the actual baseline. Then run real-pixel 1% injections and search unmodified stars, reporting recovery by duration, brightness, and crowding. The simulated threshold crossing applies to three measured noise profiles extrapolated from hours to a season. The Roman release gate remains open.

The Docker run reused `roman-visit-precision-followup` and completed offline with a peak sampled CPU use of 1.003 cores and peak container memory of 125 MiB. Artifacts under `outputs/roman-empirical-transits/` include the report, four trial tables, resource samples, and the SQLite ledger. The ledger passed its integrity check and recorded 64 scoring checkpoints and all four completed comparisons.

## Independent-field coverage check

The independent-field test locks the 0.8–1.5 day search, 1% intrinsic depth, 0.5–2 hour duration range, score threshold of 7.864883824453409, and requirement for at least three usable events. Sample periods and durations log-uniformly and phases uniformly. Report recovery over all scheduled injections and over the evaluable subset, with separate 30–60 and 60–120 minute bins. For false alerts, count each unmodified control star once and report catalog dispositions separately. [Frozen settings and code hashes](roman-short-period-freeze.json)

The offline coverage screen sampled 65,536 periods, phases, and durations across all 18 visit lists in the public commissioning index. It assumed continuous coverage between the first and last listed F146 visit in each execution, padded the end of each window, and assumed all pointings within each field group covered the same star. It also allowed event shoulders to bridge short gaps. Those assumptions give an optimistic estimate of how often three event centers could be observed. Actual detector footprints, discrete sampling, pixel flags, and the need for in-event and bracketing measurements reduce usable coverage. [STScI commissioning index](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets)

| Field or optimistic combination | 30–60 min dips with three possible centers | 60–120 min dips with three possible centers |
| --- | ---: | ---: |
| Galactic Bulge commissioning | 0.00% | 0.00% |
| M13 | 0.04% | 0.04% |
| Euclid Deep Field North calibration | 3.17% | 3.15% |
| NGC 6811 calibration | 17.40% | 18.23% |
| Kepler tiling plus NGC 6811 calibration | 57.14% | 57.42% |
| LMC plus LMC calibration | 12.00% | 12.08% |

The most generous independent combination reaches 57.28% across all durations, below the 80% gate even with perfect detection at every covered phase. The coverage screen did not score any native-pixel injections or search control stars, so real recovery and false-alert rates remain unmeasured. STScI lists February 12 through April 24, 2027 as the planned first high-cadence Galactic Bulge season, subject to scheduling changes. [STScI observing schedule](https://roman-docs.stsci.edu/roman-community-defined-surveys/roman-observations-in-the-first-two-years-of-science-operations)

The live MAST WFI01/F146 science-category query returned no rows. The bulk commissioning query and the commissioning query filtered to dates after December 1 timed out. The quantitative coverage result therefore applies to the published A–R commissioning index, with the live query response archived alongside those inputs.

Reproduce from the repository root using the saved official visit lists under `outputs/roman-independent-transits/metadata/`. Live output stays under `tmp/`.

```bash
work="$PWD/tmp/roman-independent-transits/coverage-recheck"
mkdir -p "$work"
docker run --rm --network none --cpus 1.5 --memory 2g --memory-swap 2g \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e TMPDIR=/output \
  --mount "type=bind,source=$PWD/outputs/roman-independent-transits/metadata,target=/metadata,readonly" \
  --mount "type=bind,source=$work,target=/output" \
  --mount "type=bind,source=$PWD/docs/roman-short-period-freeze.json,target=/freeze.json,readonly" \
  --mount "type=bind,source=$PWD/outputs/roman-repeated-transits/benchmark/frozen_calibration.json,target=/calibration.json,readonly" \
  --mount "type=bind,source=$PWD/src/roman_repeated_transits.py,target=/app/src/roman_repeated_transits.py,readonly" \
  --mount "type=bind,source=$PWD/src/roman_repeat_coverage.py,target=/app/src/roman_repeat_coverage.py,readonly" \
  --entrypoint python roman-visit-precision-followup /app/src/roman_repeat_coverage.py
sqlite3 -readonly "$work/progress.sqlite3" 'PRAGMA integrity_check; SELECT job,status FROM runs;'
```

## Kepler and NGC 6811 native-pixel follow-up

The follow-up runs the frozen search on overlapping pointings from Kepler tiling program 1087 and ice-characterization program 1043. It ranks sampled sky positions by the number of NGC 6811 exposures, then by the number of Kepler exposures, and uses detector-edge clearance as the tie-breaker. Nominal geometry comes from the Roman aperture file. Actual Level 2 WCS metadata must verify the 600 × 600 patch. The chosen center was RA 294.630589°, Dec +46.327289° (ICRS). The archive selection contains four tiling exposures from two visits and 80 calibration exposures from 20 visits. [Kepler commissioning observations](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/image-mosaics-datasets) · [NGC 6811 calibration observations](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/deep-imaging-and-spectroscopy-datasets)

Reserve a late NGC 6811 visit for target qualification. Select isolated stars using the existing 0.7% formal precision requirement and use disjoint ePSF training, reference ensemble, and evaluation stars. Fit fixed 4.25-pixel apertures in the native detector coordinates. For each affected science exposure, subtract an exposure-integrated 1% source model from unflagged pixels and extract a new aperture measurement. Use up to 24 targets for 400 scheduled periods, phases, and durations. Keep coverage failures in the all-trial denominator. Search each qualified unmodified control once. The earlier simulated benchmark used 66 s search templates, which stay frozen. Native injections and the coverage diagnostic use each exposure's measured integration time.

Reuse the existing image. Save the versioned Roman aperture file in the work directory and run acquisition before offline analysis.

```bash
work="$PWD/tmp/kepler-transits"
mkdir -p "$work/metadata" "$work/cutouts" "$work/run"
curl -fsSL https://raw.githubusercontent.com/spacetelescope/pysiaf/4c8706694248f2f1a480d6ea0f292b221300806e/pysiaf/prd_data/Roman/PRDOPSRSOC-016/roman_siaf.xml \
  -o "$work/metadata/roman_siaf.xml"
limits=(--init --cpus 1.5 --memory 2g --memory-swap 2g
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1)
docker run --rm "${limits[@]}" -e TMPDIR=/data \
  --mount "type=bind,source=$PWD/outputs/roman-independent-transits/metadata,target=/metadata,readonly" \
  --mount "type=bind,source=$work/metadata/roman_siaf.xml,target=/siaf.xml,readonly" \
  --mount "type=bind,source=$work/cutouts,target=/data" \
  --mount "type=bind,source=$work/run,target=/logs" \
  --mount "type=bind,source=$PWD/src/kepler_overlap_cutouts.py,target=/app/src/kepler_overlap_cutouts.py,readonly" \
  --entrypoint python roman-visit-precision-followup /app/src/kepler_overlap_cutouts.py
docker run --rm "${limits[@]}" --network none -e TMPDIR=/output \
  --mount "type=bind,source=$work/cutouts,target=/data,readonly" \
  --mount "type=bind,source=$work/run,target=/output" \
  --mount "type=bind,source=$PWD/docs/roman-short-period-freeze.json,target=/freeze.json,readonly" \
  --mount "type=bind,source=$PWD/outputs/roman-repeated-transits/benchmark/frozen_calibration.json,target=/calibration.json,readonly" \
  --mount "type=bind,source=$PWD/src/roman_repeated_transits.py,target=/app/src/roman_repeated_transits.py,readonly" \
  --mount "type=bind,source=$PWD/src/kepler_native_transits.py,target=/app/src/kepler_native_transits.py,readonly" \
  --entrypoint python roman-visit-precision-followup /app/src/kepler_native_transits.py
sqlite3 -readonly "$work/run/progress.sqlite3" 'PRAGMA integrity_check; SELECT job,status FROM runs;'
```

### Verified Kepler overlap results

The final manifest verified 83 cutouts, comprising 80 NGC 6811 calibration exposures and three Kepler tiling exposures. One tiling exposure shifted away from the patch. Its WCS and a check of alternate detector locations ruled out a usable replacement. Four NGC 6811 exposures were reserved for qualification. The remaining 79 span 59.41 days, but only two observing windows have the five exposures needed to bracket even one transit. The frozen search requires three usable events per trial.

| Injected duration | Recovered / all scheduled | Recovered / usable | Trials with modified native pixels |
| --- | ---: | ---: | ---: |
| 30–60 minutes | 0/201 | — (0 usable) | 41 |
| 60–120 minutes | 0/199 | — (0 usable) | 67 |
| All durations | 0/400 | — (0 usable) | 108 |

Two stars met the qualification criterion. The injection loop modified native pixels for 290 exposure–trial pairs. The median aperture change matched the requested flux change. None of the drawn ephemerides produced a complete event with both shoulders and the minimum in-transit overlap. Neither unmodified control triggered an alert or had a viable fitted candidate. With only two controls, the one-sided 95% false-alert upper bound is 77.6%. This field tests implementation and the effect of sparse coverage. The 80% recovery gate remains open for a densely sampled Roman field.

The run used the existing `roman-visit-precision-followup` image. Acquisition and offline analysis stayed within 1.5 CPUs and 2 GiB of memory, and the archived SQLite ledger includes the excluded product and the resumed acquisition. The manifest and inputs are in `data/kepler-ngc6811/`. The verified report, per-trial and control tables, resource samples, and stage logs are in `outputs/roman-kepler-transits/`.

## Fresh LMC overlap with three-event coverage

The overlap uses F146 commissioning observations from program 1006 (the LMC photometric and astrometric calibration) and program 1018 (the crowded-field time series). The WFI01 patch at RA 80.385893°, Dec −69.526111° (ICRS) lies outside the WFI09 development fields. The program 1006 pointings move the patch between detectors. The coverage planner evaluates each calibration pointing individually and reads the actual Level 2 WCS header for every selected calibration exposure and representative program 1018 exposures. [LMC calibration dataset](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/photometric-and-astrometric-performance-datasets) · [LMC high-cadence dataset](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/high-cadence-time-series-datasets)

Choose the visit subset using metadata only. The scheduler uses one random stream to rank small cadence grids and another stream to estimate their coverage. The header-verified plan contains 94 science exposures and four qualification exposures. In the independent timestamp check, 42 of 65,536 draws have three events with both shoulders and sufficient in-transit exposure overlap. The comparable unthinned field clock covers 356 of 65,536 draws. The estimates assume that every selected timestamp yields usable photometry. A separate native event counter reproduced the 42 covered draws. Keep the frozen search threshold, period range, and vetting. Use 20,000 fresh trial draws to measure the sparse observable slice.

Use the 4.25-pixel apertures and preserve pixel masks. Isolated targets must have summed detected neighbor flux at most 5% of their own within nine pixels and formal noise at most 0.7% on the separate qualification exposures. A disjoint comparison ensemble uses the median flux of each comparison star over the verified WFI01 sequence, with at least five calibrated comparison stars required per visit. This compensates for the differing availability of clean comparison stars in the multi-detector calibration frames. The comparison ensemble receives no injected transits.

Run metadata screening first, then acquire pixels only after the clock and WCS checks succeed. Reuse the Docker image and aperture file from the Kepler follow-up.

```bash
work="$PWD/tmp/roman-lmc-repeat"
mkdir -p "$work/cutouts" "$work/run"
limits=(--init --cpus 1.5 --memory 2g --memory-swap 2g
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1)
planner=(
  --mount "type=bind,source=$PWD/outputs/roman-independent-transits/metadata,target=/metadata,readonly"
  --mount "type=bind,source=$PWD/data/kepler-ngc6811/roman_siaf.xml,target=/siaf.xml,readonly"
  --mount "type=bind,source=$work/cutouts,target=/data"
  --mount "type=bind,source=$work/run,target=/logs"
  --mount "type=bind,source=$PWD/src/roman_lmc_repeat_field.py,target=/app/src/roman_lmc_repeat_field.py,readonly"
  --mount "type=bind,source=$PWD/src/kepler_overlap_cutouts.py,target=/app/src/kepler_overlap_cutouts.py,readonly"
  --mount "type=bind,source=$PWD/src/roman_repeated_transits.py,target=/app/src/roman_repeated_transits.py,readonly")
docker run --rm "${limits[@]}" "${planner[@]}" -e TMPDIR=/logs \
  --entrypoint python roman-visit-precision-followup /app/src/roman_lmc_repeat_field.py
docker run --rm "${limits[@]}" "${planner[@]}" -e TMPDIR=/logs \
  --entrypoint python roman-visit-precision-followup /app/src/roman_lmc_repeat_field.py --acquire
offline=(--network none -e TMPDIR=/output
  --mount "type=bind,source=$work/cutouts,target=/data,readonly"
  --mount "type=bind,source=$work/run,target=/output"
  --mount "type=bind,source=$PWD/docs/roman-short-period-freeze.json,target=/freeze.json,readonly"
  --mount "type=bind,source=$PWD/outputs/roman-repeated-transits/benchmark/frozen_calibration.json,target=/calibration.json,readonly"
  --mount "type=bind,source=$PWD/src/roman_repeated_transits.py,target=/app/src/roman_repeated_transits.py,readonly"
  --mount "type=bind,source=$PWD/src/kepler_native_transits.py,target=/app/src/kepler_native_transits.py,readonly")
docker run --rm "${limits[@]}" "${offline[@]}" \
  --entrypoint python roman-visit-precision-followup /app/src/kepler_native_transits.py --prefix lmc_repeat
docker run --rm "${limits[@]}" "${offline[@]}" \
  --mount "type=bind,source=$PWD/src/roman_lmc_repeat_field.py,target=/app/src/roman_lmc_repeat_field.py,readonly" \
  --mount "type=bind,source=$PWD/src/kepler_overlap_cutouts.py,target=/app/src/kepler_overlap_cutouts.py,readonly" \
  --mount "type=bind,source=$PWD/src/roman_repeat_mask_audit.py,target=/app/src/roman_repeat_mask_audit.py,readonly" \
  --entrypoint python roman-visit-precision-followup /app/src/roman_repeat_mask_audit.py
docker run --rm "${limits[@]}" "${offline[@]}" \
  --entrypoint python roman-visit-precision-followup /app/src/kepler_native_transits.py \
  --prefix lmc_repeat_covered --covered-ephemerides /output/lmc_repeat_mask_audit.json
sqlite3 -readonly "$work/run/progress.sqlite3" 'PRAGMA integrity_check; SELECT job,status FROM runs;'
```

### Verified fresh LMC results

All 98 selected Level 2 cutouts verified on the common patch, comprising 77 program 1018 exposures and 21 program 1006 exposures. Four program 1018 visits were reserved for target qualification. The 94 science visits span 20.96 days, and six stars met the 0.7% cut. For the 20,000 general-population injections, 7,714 trials modified at least one image and none retained three usable events after photometric masks.

The separate mask audit drew 524,288 ephemerides from the frozen duration and period distribution. It confirmed three events in 365 unmasked telescope clocks and found 67 star–ephemeris pairs with three usable events across three qualified stars. The audit chose those pairs solely on timestamps, exposure lengths, and unmodified photometry masks. It supplied no periods or epochs to the blind search. Because several trials share source pixels and cadences, the 67 pairs do not count as independent stars.

| Duration | General-population recovery | Recovery given three usable events |
| --- | ---: | ---: |
| 30–60 minutes | 0/9,963 | 0/62 |
| 60–120 minutes | 0/10,037 | 0/5 |
| **Total** | **0/20,000** | **0/67** |

The 67 conditioned trials modified 775 native exposure stamps. The median aperture response matched the injected change. The blind search matched none of their ephemerides. When supplied the exact injected ephemeris, only two trials crossed the frozen detection-score threshold. The test therefore found weak single-event information even where the three-event coverage rule was met. Six unique unmodified controls gave zero alerts and zero viable fitted candidates. Their one-sided 95% upper alert bound is 39.3%. Both controls tables describe the same stars and contribute a single denominator.

Use `data/roman-lmc-repeat/` to reproduce both offline runs. Both reports and trial tables reproduced byte for byte under the original Docker limits. The clock checks, manifest, reports, trial tables, unmodified controls, qualified-star fluxes, and checked SQLite ledger are archived under `outputs/roman-lmc-repeat/`.

### Fill the three LMC event windows

Use the same sky position, six qualification-selected stars, original four qualification visits, PSF training exposures, comparison stars, throughput reference visits, search code, threshold, and trial phases as the 98-exposure benchmark. The added visits span November 17 at 16:55–22:43 UTC, November 29 at 23:26 through November 30 at 01:58 UTC, and November 30 at 17:37–20:25 UTC. The frozen 0.8–1.5 day periods allow two events in the last observing block. The windows belong to simulated transit ephemerides.

For each of the 67 original usable star–ephemeris pairs, reconstruct the three event centers from that star's measured pixel-quality mask. Include unused F146 visits within 1.5 durations of any center. Require a product-specific WCS that contains the full 600 × 600 patch before requesting any full Level 2 pixels. This selected 261 WFI01 visits. The number of scheduled science visits within the three windows rose from 35, 17, and 20 to 182, 74, and 77 respectively. On a separate sample of 65,536 random clocks with every visit assumed usable, three-event coverage increased from 48 to 86. The remaining gaps between observing blocks constrain sensitivity to planets with randomly phased transits.

Run from the repository root. The launcher reuses the existing Docker image by digest, applies the 1.5 CPU, 2 GiB memory and 2 GiB memory-plus-swap ceilings, and limits numerical libraries to one thread. Only the metadata and acquisition stages use networking. Stage SQLite and scratch files on the project volume.

```bash
work="$PWD/tmp/roman-lmc-cadence"
mkdir -p "$work/cutouts/headers" "$work/run"
cp -n data/roman-lmc-repeat/*.asdf "$work/cutouts/"
cp -n outputs/roman-lmc-repeat/progress.sqlite3 "$work/run/"
(set -e
 for stage in screen acquire random prepare pair verify; do
     bash scripts/run_lmc_cadence.sh "$stage"
 done)
sqlite3 -readonly "$work/run/progress.sqlite3" 'PRAGMA integrity_check; SELECT id,job,status FROM runs;'
```

The random arm repeats the original 20,000 uniformly phased trials. The paired arm repeats the identical 67 previously covered injections, whose windows guided acquisition. Each arm searches the unmodified light curves blind. Both arms share six controls, one per star. The verification stage checks the original flux and mask rows, input cutout hashes, trial identities, control coordinates and search freeze. It measures the exposure-weighted usable in-transit samples per event after the photometry cuts. Fixed-ephemeris fits of the original and injected light curves provide a separate diagnostic of the depth response.

#### Verified cadence comparison

All 261 new exposures passed native-pixel verification. The expanded archive has 359 cutouts, with 355 science exposures and the original four qualification exposures. Reading the actual exposure start times and integration lengths reproduced the pre-download clock counts of 48 and 86. All 588 archived star–visit photometry rows (six stars across the original 98 exposures) reproduced exactly, including their missing values.

| Duration | Blind recovery across random trials | Blind recovery in usable random trials | Blind recovery in the original covered pairs |
| --- | ---: | ---: | ---: |
| 30–60 minutes | 0/9,963 | 0/8 | 1/62 |
| 60–120 minutes | 0/10,037 | 0/1 | 0/5 |
| All durations | 0/20,000 | 0/9 | 1/67 |

Originally, none of the 20,000 random trials had three usable events, and the blind search recovered 0/67 covered pairs. The denser sampling raised the median usable in-transit exposure equivalents across the original pairs from 2.0, 3.0 and 3.7 to 14, 14 and 13 in chronological order. The six distinct unmodified control stars produced zero alerts at both cadences. The exact one-sided 95% upper bound is 39.3%.

The blind search matched the period and event-center timing for 45/67 pairs, compared with 0/67 previously. Of those 45 matches, 44 fell below the 7.865 score threshold. The passing injection on star 21 had a 0.81319-day period, 37.8-minute duration, and a blind score of 8.25. This detection came from a deliberately injected signal. The 67 trials share measurements on three stars and were used to select the added visits.

At the exact injection timing, the median score rose from 1.75 to 3.86. One of 67 exact-timing fits reached the score threshold, compared with two previously. The median fitted depth change between paired injected and original data was 1.026% for a 1% input. Median fitted depth uncertainty was 0.226 percentage points. At the frozen score threshold, a measured depth of exactly 1% requires uncertainty of about 0.127 percentage points. A longer observing sequence would cover more randomly phased transits. Use development stars to test whether photometry can reach the required event-depth uncertainty. The present field falls short of the 80% recovery and 1% false-alert upper-bound requirements.

The stage history includes one Docker bind-mount failure reopening the atomically replaced final manifest after all files had verified. The retry checked every saved cutout digest, then completed the offline pipeline. Read the per-trial scores, unchanged control identities, comparison report and SQLite ledger under `outputs/roman-lmc-cadence/`. To replay the offline stages from the archived pixels, set `ROMAN_CADENCE_DATA="$PWD/data/roman-lmc-cadence"` in the environment when calling the launcher.

The [Roman depth-precision experiment](ROMAN_DEPTH_PRECISION.md) compares four extraction and calibration methods on the same 67 covered native injections and checks newer independent-field metadata.
