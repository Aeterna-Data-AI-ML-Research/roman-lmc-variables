#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."

stage="${1:?Choose diagnose, calibrate, replay, audit, acquire-alerts, or develop-vetting}"
run="${2:?Supply the UTC ID of the archived detector run}"
replay="${3:?Supply a UTC replay ID}"
network=none
module=roman_lmc_detector_replay.py
case "$stage" in
  diagnose|calibrate|replay|audit) ;;
  acquire-alerts) network=bridge; module=roman_lmc_detector_alert_vetting.py ;;
  develop-vetting|freeze-vetting|verify-heldout) module=roman_lmc_detector_alert_vetting.py ;;
  *) exit 2 ;;
esac
[[ "$run" =~ ^[0-9]{8}T[0-9]{6}Z$ && "$replay" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
storage="${ROMAN_17DET_STORAGE_ROOT:-/Volumes/RomanSweep}"
work="$storage/work/$run"
archive="$storage/archives/$run"
output="$storage/archives/photometry-replay/$replay"
development_mount=()
if [[ "$module" == roman_lmc_detector_alert_vetting.py ]]; then
  development="$storage/archives/photometry-replay/${ROMAN_DEVELOPMENT_REPLAY:-20261211T230106Z}"
  [[ -f "$development/SHA256SUMS" ]]
  development_mount=(--mount "type=bind,src=$development,dst=/development-replay,readonly")
  output="$storage/archives/detector-vetting/$replay"
fi
[[ -f "$storage/.roman-17det-storage" && -f "$archive/RUN_SHA256SUMS" && -f "$work/progress.sqlite3" ]]
mkdir "$work/.stage-lock"
trap 'rmdir "$work/.stage-lock"' EXIT
mkdir -p "$output"

launcher=(docker)
if command -v caffeinate >/dev/null; then
  launcher=(caffeinate -i "$(command -v docker)")
fi
"${launcher[@]}" run --rm --init --read-only --network "$network" --cpus 1.5 --memory 2g --memory-swap 2g \
  --name "roman-photometry-replay-$replay-$stage" \
  -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
  -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONUNBUFFERED=1 -e TMPDIR=/output \
  --mount "type=bind,src=$PWD/src,dst=/app/src,readonly" \
  --mount "type=bind,src=$archive,dst=/archive,readonly" \
  --mount "type=bind,src=$work,dst=/night" \
  --mount "type=bind,src=$output,dst=/output" \
  ${development_mount[@]+"${development_mount[@]}"} \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-followup/20261211T052729Z,dst=/followup,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-night/20261211T043617Z,dst=/calibration,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-holdout/20261211T044638Z,dst=/original,readonly" \
  --entrypoint python sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c \
  "/app/src/$module" "$stage"
