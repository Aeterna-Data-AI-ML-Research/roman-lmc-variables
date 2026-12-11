#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
stage="${1:?Choose lead-plan, phase, native, lead-data, q-dither, lead-fit, fresh-plan, fresh-data, or fresh-test}"
run="${2:?Supply a UTC run ID}"
[[ "$run" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
case "$stage" in
  lead-plan|lead-data|q-dither) network=bridge; program=roman_lmc_phase_leads.py ;;
  lead-fit) network=none; program=roman_lmc_phase_leads.py ;;
  phase|native) network=none; program=roman_lmc_phase_test.py ;;
  fresh-plan|fresh-test) network=none; program=roman_lmc_phase_fresh.py ;;
  fresh-data) network=bridge; program=roman_lmc_phase_fresh.py ;;
  *) exit 2 ;;
esac
work="$PWD/tmp/roman-lmc-phase/$run"
results="$PWD/outputs/roman-lmc-phase/$run"
container="roman-phase-$run-$stage-$(date -u +%H%M%S)"
mkdir -p "$work" "$results"
if [[ "$stage" == lead-fit && ! -f "$results/lead_q_retries.json" ]]; then
  bash "$0" q-dither "$run"
  status="$(docker wait "$(cat "$work/q-dither.container")")"
  if [[ "$status" != 0 ]]; then
    docker logs --tail 30 "$(cat "$work/q-dither.container")" >&2
    exit 1
  fi
fi
image=sha256:e30b983ce15858ae8408e6eb3e730d16e1580c4f93fb8809b864e65acc5ec502
docker run -d --init --name "$container" --network "$network" --cpus 1.5 --memory 2g --memory-swap 2g \
  -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
  -e TMPDIR=/night -e PYTHONDONTWRITEBYTECODE=1 \
  -v "$PWD/src:/app/src:ro" -v "$PWD/data/lmc-sample:/discovery-data:ro" \
  -v "$PWD/data/roman-dense-lmc:/dense:ro" \
  -v "$PWD/outputs/roman-independent-transits/metadata:/metadata:ro" \
  -v "$PWD/data/kepler-ngc6811/roman_siaf.xml:/siaf.xml:ro" \
  -v "$PWD/outputs/roman-lmc-discovery:/evidence:ro" -v "$PWD/tmp/roman-lmc-discovery:/previous:ro" \
  -v "$PWD/outputs/roman-lmc-holdout/20261211T044638Z:/original:ro" \
  -v "$PWD/outputs/roman-lmc-followup/20261211T052729Z:/followup:ro" \
  -v "$PWD/tmp/roman-lmc-holdout/20261211T044638Z/micro-stamps:/native:ro" \
  -v "$work:/night" -v "$results:/reported" \
  --entrypoint python "$image" "/app/src/$program" "$stage"
printf '%s\n' "$container" > "$work/$stage.container"
if command -v caffeinate >/dev/null; then
  nohup /usr/bin/caffeinate -i "$(command -v docker)" wait "$container" > "$work/$stage.caffeinate.log" 2>&1 </dev/null &
fi
printf '%s\n' "$container" "$work" "$results"
