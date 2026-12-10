#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
work="$PWD/tmp/roman-bright-photometry"
mkdir -p "$work"
exec docker run --rm --init --network none --cpus 1.5 --memory 2g --memory-swap 2g \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  -e TMPDIR=/output -e PYTHONDONTWRITEBYTECODE=1 \
  -v "$PWD/src:/app/src:ro" -v "$work:/output" \
  -v "$PWD/data/roman-dense-lmc:/data:ro" \
  -v "$PWD/config/roman-photometry-qualification.json:/criteria.json:ro" \
  --entrypoint python sha256:e30b983ce15858ae8408e6eb3e730d16e1580c4f93fb8809b864e65acc5ec502 \
  /app/src/roman_bright_photometry.py "$@"
