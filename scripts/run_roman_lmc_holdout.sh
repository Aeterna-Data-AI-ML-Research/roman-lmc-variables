#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
stage="${1:?Use plan, acquire, or analyze}"
run_id="${2:?Provide a run ID in YYYYMMDDTHHMMSSZ format}"
[[ "$run_id" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
case "$stage" in
    plan|analyze) network=none ;;
    acquire) network=bridge ;;
    *) exit 2 ;;
esac
container="roman-holdout-$run_id-$stage"
work="$PWD/tmp/roman-lmc-holdout/$run_id"
results="$PWD/outputs/roman-lmc-holdout/$run_id"
mkdir -p "$work" "$results"
image=sha256:e30b983ce15858ae8408e6eb3e730d16e1580c4f93fb8809b864e65acc5ec502
if [[ "$stage" == plan && -f "$results/holdout_freeze.json" ]]; then
    printf '%s\n' 'This run already has a frozen plan. Use a new run ID to plan another cohort.' >&2
    exit 1
fi
if docker container inspect "$container" >/dev/null 2>&1; then
    if [[ "$(docker container inspect --format '{{.State.Running}}' "$container")" == true ]]; then
        printf '%s\n' 'This stage already has a running container.' >&2
        exit 1
    fi
    container="$container-$(date -u +%Y%m%dT%H%M%SZ)"
fi
if [[ "$stage" == acquire ]]; then
    free_kib="$(df -Pk "$work" | awk 'NR == 2 {print $4}')"
    if [[ ! "$free_kib" =~ ^[0-9]+$ ]] || (( free_kib < 6*1024*1024 )); then
        printf '%s\n' 'This holdout requires 6 GiB free on the host staging volume before acquisition.' >&2
        exit 1
    fi
fi
docker run -d --init --name "$container" --network "$network" --cpus 1.5 --memory 2g --memory-swap 2g \
  --stop-timeout 30 -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  -e TMPDIR=/night -e PYTHONDONTWRITEBYTECODE=1 \
  -v "$PWD/src:/app/src:ro" -v "$PWD/data/lmc-sample:/discovery-data:ro" \
  -v "$PWD/outputs/roman-lmc-discovery:/evidence:ro" \
  -v "$PWD/outputs/roman-lmc-night:/night-archive:ro" \
  -v "$PWD/tmp/roman-lmc-discovery:/previous:ro" -v "$work:/night" -v "$results:/reported" \
  --entrypoint python "$image" /app/src/roman_lmc_studentized_holdout.py "$stage"
printf '%s\n' "$container" > "$work/$stage.container"
if command -v caffeinate >/dev/null; then
    nohup /usr/bin/caffeinate -i "$(command -v docker)" wait "$container" > "$work/$stage.caffeinate.log" 2>&1 </dev/null &
fi
printf '%s\n' "$container" "$work" "$results"
