#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
case "${1:?specify noise, variance, controls, centroid, or catalogs}" in
  noise) folder=noise; command=(roman_noise_audit.py);;
  variance) folder=noise; command=(roman_noise_variance_slice.py);;
  controls) folder=controls; command=(roman_control_inventory.py);;
  centroid) folder=source1272; command=(roman_1272_followup.py centroid);;
  catalogs) folder=source1272; command=(roman_1272_followup.py catalogs);;
  *) exit 2;;
esac
work="${ROMAN_AUDIT_WORK:-$PWD/tmp/roman-audit-followup}"
mkdir -p "$work/$folder"
opts=(--rm --init --cpus 1.5 --memory 2g --memory-swap 2g
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1
  -e PYTHONDONTWRITEBYTECODE=1 -e TMPDIR=/output
  -v "$PWD/src:/app/src:ro" -v "$PWD/data:/archive:ro"
  -v "$PWD/outputs:/evidence:ro" -v "$PWD/docs/roman-short-period-freeze.json:/freeze.json:ro"
  -v "$PWD/tmp/roman-visit-precision/fresh-cutouts:/dense:ro" -v "$work/$folder:/output")
if [[ "$1" != catalogs || "${2:-}" == --cached ]]; then opts+=(--network none); fi
exec docker run "${opts[@]}" --entrypoint python \
  sha256:e30b983ce15858ae8408e6eb3e730d16e1580c4f93fb8809b864e65acc5ec502 "/app/src/${command[0]}" "${command[@]:1}" "${@:2}"
