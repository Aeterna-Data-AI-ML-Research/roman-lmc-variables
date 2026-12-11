#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
stage="${1:?Use develop, freeze, holdout, or evidence}"
run_id="${2:?Provide a run ID in YYYYMMDDTHHMMSSZ format}"
[[ "$run_id" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
case "$stage" in
    develop|freeze|holdout) network=none; program=roman_lmc_followup.py ;;
    evidence) network=bridge; program=roman_lmc_followup_evidence.py ;;
    *) exit 2 ;;
esac
original=20261211T044638Z
work="$PWD/tmp/roman-lmc-followup/$run_id"
results="$PWD/outputs/roman-lmc-followup/$run_id"
mkdir -p "$work" "$results"
if [[ -f "$work/$stage.container" ]]; then
    previous="$(cat "$work/$stage.container")"
    if [[ "$(docker container inspect --format '{{.State.Running}}' "$previous")" == true ]]; then
        exit 1
    fi
fi
container="roman-followup-$run_id-$stage-$(date -u +%H%M%S)"
image=sha256:e30b983ce15858ae8408e6eb3e730d16e1580c4f93fb8809b864e65acc5ec502
docker run -d --init --name "$container" --network "$network" --cpus 1.5 --memory 2g --memory-swap 2g \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  -e TMPDIR=/night -e PYTHONDONTWRITEBYTECODE=1 \
  -v "$PWD/src:/app/src:ro" -v "$PWD/outputs/roman-lmc-discovery:/evidence:ro" \
  -v "$PWD/data/ogle-lmc:/data/ogle-lmc:ro" \
  -v "$PWD/tmp/roman-lmc-discovery:/previous:ro" \
  -v "$PWD/outputs/roman-lmc-holdout/$original:/original:ro" \
  -v "$PWD/tmp/roman-lmc-holdout/$original/micro-stamps:/native:ro" \
  -v "$work:/night" -v "$results:/reported" \
  --entrypoint python "$image" "/app/src/$program" "$stage"
printf '%s\n' "$container" > "$work/$stage.container"
if command -v caffeinate >/dev/null; then
    nohup /usr/bin/caffeinate -i "$(command -v docker)" wait "$container" > "$work/$stage.caffeinate.log" 2>&1 </dev/null &
fi
printf '%s\n' "$container" "$work" "$results"
