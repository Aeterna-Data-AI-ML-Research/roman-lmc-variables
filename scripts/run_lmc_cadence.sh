#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
work="$PWD/tmp/roman-lmc-cadence"
pixels="${ROMAN_CADENCE_DATA:-$work/cutouts}"
image=sha256:e30b983ce15858ae8408e6eb3e730d16e1580c4f93fb8809b864e65acc5ec502
stage="${1:?specify screen, acquire, random, prepare, pair, or verify}"
mkdir -p "$work/cutouts/headers" "$work/run"
limits=(--rm --init --cpus 1.5 --memory 2g --memory-swap 2g
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1
  -e TMPDIR=/output -e PYTHONDONTWRITEBYTECODE=1)
mounts=(-v "$PWD/src:/app/src:ro" -v "$work/run:/output"
  -v "$PWD/data/roman-lmc-repeat:/base:ro" -v "$PWD/outputs/roman-lmc-repeat:/previous:ro")
case "$stage" in
  screen|acquire)
    mounts+=(-v "$work/cutouts:/data" -v "$PWD/outputs/roman-independent-transits/metadata:/metadata:ro"
      -v "$PWD/data/kepler-ngc6811/roman_siaf.xml:/siaf.xml:ro")
    cmd=(roman_lmc_cadence.py "$stage");;
  random|prepare|pair|verify)
    limits+=(--network none)
    mounts+=(-v "$pixels:/data:ro" -v "$PWD/docs/roman-short-period-freeze.json:/freeze.json:ro"
      -v "$PWD/outputs/roman-repeated-transits/benchmark/frozen_calibration.json:/calibration.json:ro")
    case "$stage" in
      random) cmd=(kepler_native_transits.py --prefix lmc_repeat);;
      pair) cmd=(kepler_native_transits.py --prefix lmc_repeat_covered --covered-ephemerides /output/paired_schedule.json);;
      prepare|verify) cmd=(roman_lmc_cadence_compare.py "$stage");;
    esac;;
  *) exit 2;;
esac
exec docker run "${limits[@]}" "${mounts[@]}" --entrypoint python "$image" "/app/src/${cmd[0]}" "${cmd[@]:1}"
