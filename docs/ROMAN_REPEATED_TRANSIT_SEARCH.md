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
