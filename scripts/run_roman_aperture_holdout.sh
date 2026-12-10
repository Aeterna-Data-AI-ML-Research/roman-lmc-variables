#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
work="$PWD/tmp/roman-aperture-holdout"
mkdir -p "$work"
args=(--rm --init --cpus 1.5 --memory 2g --memory-swap 2g
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1
  -e TMPDIR=/output -e PYTHONDONTWRITEBYTECODE=1
  -v "$PWD/src:/app/src:ro" -v "$work:/output"
  -v "$PWD/docs/roman-short-period-freeze.json:/freeze.json:ro"
  -v "$PWD/outputs/roman-repeated-transits/benchmark/frozen_calibration.json:/calibration.json:ro")
case "${1:-holdout}" in
  holdout)
    args+=(--network none -v "$PWD/data:/archive:ro"
      -v "$PWD/tmp/roman-visit-precision/fresh-cutouts:/dense:ro"
      -v "$PWD/outputs/roman-visit-precision/longer/acquisition/fresh_cutout_manifest.json:/manifest.json:ro")
    command=(roman_aperture_holdout.py);;
  archive) command=(roman_bulge_preflight.py archive);;
  validation) args+=(--network none); command=(roman_bulge_preflight.py validation);;
  *) exit 2;;
esac
exec docker run "${args[@]}" --entrypoint python \
  sha256:e30b983ce15858ae8408e6eb3e730d16e1580c4f93fb8809b864e65acc5ec502 "/app/src/${command[0]}" "${command[@]:1}"
