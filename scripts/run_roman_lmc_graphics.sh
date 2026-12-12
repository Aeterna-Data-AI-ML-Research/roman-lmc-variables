#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
stage="${1:?Choose prepare, render, or verify}"
run="${2:?Supply a UTC run ID}"
[[ "$run" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
case "$stage" in prepare|render|verify) ;; *) exit 2 ;; esac
base="$PWD/tmp/roman-lmc-graphics"
work="$base/$run"
result="$PWD/outputs/roman-lmc-graphics/$run"
mkdir -p "$work" "$result"
image=sha256:e30b983ce15858ae8408e6eb3e730d16e1580c4f93fb8809b864e65acc5ec502
docker run --rm --init --platform linux/arm64 --name "roman-graphics-$run-$stage" \
  --network none --cpus 1.5 --memory 2g --memory-swap 2g \
  -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
  -e TMPDIR=/night -e MPLCONFIGDIR=/night/matplotlib -e PYTHONDONTWRITEBYTECODE=1 \
  -e PYTHONPATH=/opt/roman-graphics \
  -v "$PWD/src:/app/src:ro" -v "$PWD/config/roman-graphics-requirements.txt:/graphics-requirements:ro" \
  -v "$PWD/docs/discoveries/variable-stars/wfi01-820/files/measurements.json:/wfi01-820-measurements.json:ro" \
  -v "$base/wheels:/wheels:ro" -v "$work:/night" -v "$result:/reported" \
  -v "$PWD/outputs:/archive:ro" -v "$PWD/data:/science:ro" \
  -v "$PWD/tmp/roman-lmc-discovery:/discovery-work:ro" \
  -v "$PWD/tmp/roman-lmc-phase/20261211T054459Z/micro-stamps:/lead-pixels:ro" \
  -v "$PWD/tmp/roman-lmc-holdout/20261211T044638Z/micro-stamps:/native:ro" \
  -v "$PWD/tmp/roman-1272-release/dataset:/release-pixels:ro" \
  --entrypoint /bin/sh "$image" -ec '
    if [ "$1" != prepare ]; then
      mkdir -p /opt/roman-wheel-build
      TMPDIR=/opt/roman-wheel-build python -m pip install --disable-pip-version-check --no-index \
        --find-links=/wheels --require-hashes --no-deps --target=/opt/roman-graphics -r /graphics-requirements
    fi
    if [ "$1" = verify ]; then
      exec python /app/src/roman_lmc_graphics_verify.py
    fi
    exec python /app/src/roman_lmc_graphics.py "$1"
  ' roman-graphics "$stage"
