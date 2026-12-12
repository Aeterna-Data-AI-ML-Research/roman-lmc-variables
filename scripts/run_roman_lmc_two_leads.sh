#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
stage="${1:?Choose extract, analyze, diagnostics, audit-freeze, audit-evaluate, wfi08-transfer, wfi08-wing, or wfi08-calibrate}"
run="${2:?Supply a UTC run ID}"
[[ "$run" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
case "$stage" in extract|analyze|diagnostics|audit-freeze|audit-evaluate|wfi08-transfer|wfi08-wing|wfi08-calibrate) ;; *) exit 2 ;; esac
work="$PWD/tmp/roman-lmc-two-leads/$run"
result="$PWD/outputs/roman-lmc-two-leads/$run"
container="roman-two-leads-$run-$stage-$(date -u +%H%M%S)"
mkdir -p "$work" "$result"
image=sha256:e30b983ce15858ae8408e6eb3e730d16e1580c4f93fb8809b864e65acc5ec502
previous_wing=()
if [[ "$stage" == wfi08-calibrate ]]; then
  previous_wing=(-v "$PWD/outputs/roman-lmc-two-leads/20261211T125248Z:/previous-wing:ro")
fi
docker run -d --init --name "$container" --network none --cpus 1.5 --memory 2g --memory-swap 2g \
  -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
  -e TMPDIR=/night -e PYTHONDONTWRITEBYTECODE=1 \
  -v "$PWD/src:/app/src:ro" -v "$PWD/outputs/roman-lmc-discovery:/evidence:ro" \
  -v "$PWD/tmp/roman-lmc-discovery:/previous:ro" \
  -v "$PWD/outputs/roman-lmc-holdout/20261211T044638Z:/original:ro" \
  -v "$PWD/outputs/roman-lmc-followup/20261211T052729Z:/followup:ro" \
  -v "$PWD/outputs/roman-lmc-phase/20261211T054459Z:/lead-archive:ro" \
  -v "$PWD/outputs/roman-lmc-two-leads/20261211T065959Z:/two-lead-baseline:ro" \
  -v "$PWD/tmp/roman-lmc-phase/20261211T054459Z/micro-stamps:/lead-pixels:ro" \
  -v "$PWD/tmp/roman-lmc-holdout/20261211T044638Z/micro-stamps:/native:ro" \
  ${previous_wing[@]+"${previous_wing[@]}"} \
  -v "$work:/night" -v "$result:/reported" \
  --entrypoint python "$image" /app/src/roman_lmc_two_leads.py "$stage"
printf '%s\n' "$container" > "$work/$stage.container"
if command -v caffeinate >/dev/null; then
  nohup /usr/bin/caffeinate -i "$(command -v docker)" wait "$container" > "$work/$stage.caffeinate.log" 2>&1 </dev/null &
fi
printf '%s\n' "$container" "$work" "$result"
