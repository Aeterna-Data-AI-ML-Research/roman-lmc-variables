#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
run_id="$(date -u +%Y%m%dT%H%M%SZ)"
container="roman-lmc-night-$run_id"
work="$PWD/tmp/roman-lmc-night/$run_id"
results="$PWD/outputs/roman-lmc-night/$run_id"
mkdir -p "$work" "$results"
image=sha256:e30b983ce15858ae8408e6eb3e730d16e1580c4f93fb8809b864e65acc5ec502
if docker ps --format '{{.Names}}' | awk '/^roman-lmc-night-/ {found=1} END {exit !found}'; then
  printf '%s\n' 'A Roman LMC overnight container is already running.' >&2
  exit 1
fi
docker run -d --init --name "$container" --network none --cpus 1.5 --memory 2g --memory-swap 2g \
  --stop-timeout 30 -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  -e TMPDIR=/night -e PYTHONDONTWRITEBYTECODE=1 \
  -v "$PWD/src:/app/src:ro" -v "$PWD/outputs/roman-lmc-discovery:/evidence:ro" \
  -v "$PWD/outputs/roman-lmc-night:/night-archive:ro" \
  -v "$PWD/tmp/roman-lmc-discovery:/previous:ro" -v "$work:/night" -v "$results:/reported" \
  --entrypoint python "$image" /app/src/roman_lmc_night.py "$@"
printf '%s\n' "$container" > "$work/container"
if command -v caffeinate >/dev/null; then
  docker_cli="$(command -v docker)"
  nohup /usr/bin/caffeinate -i "$docker_cli" wait "$container" > "$work/caffeinate.log" 2>&1 </dev/null &
  printf '%s\n' "$!" > "$work/caffeinate.pid"
fi
printf '%s\n' "$container" "$work" "$results"
