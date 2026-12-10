#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
work="$PWD/tmp/roman-depth-precision"
mkdir -p "$work"
args=(--rm --init --cpus 1.5 --memory 2g --memory-swap 2g
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1
  -e TMPDIR=/output -e PYTHONDONTWRITEBYTECODE=1
  -v "$PWD/src:/app/src:ro" -v "$work:/output"
  -v "$PWD/data/roman-lmc-cadence:/data:ro"
  -v "$PWD/data/kepler-ngc6811/roman_siaf.xml:/siaf.xml:ro"
  -v "$PWD/outputs/roman-lmc-cadence:/cadence:ro"
  -v "$PWD/outputs/roman-independent-transits/metadata:/metadata:ro"
  -v "$PWD/docs/roman-short-period-freeze.json:/freeze.json:ro"
  -v "$PWD/outputs/roman-repeated-transits/benchmark/frozen_calibration.json:/calibration.json:ro")
case "${1:-development}" in
  development) args+=(--network none); script=roman_depth_precision.py;;
  coverage) args+=(--network none); script=roman_depth_field_screen.py;;
  archive) args+=(-v "$PWD/data/kepler-ngc6811:/kepler:ro"); script=roman_depth_archive.py;;
  *) exit 2;;
esac
exec docker run "${args[@]}" --entrypoint python \
  sha256:e30b983ce15858ae8408e6eb3e730d16e1580c4f93fb8809b864e65acc5ec502 "/app/src/$script"
