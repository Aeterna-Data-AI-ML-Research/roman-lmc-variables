#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
stage="${1:?Choose preflight, verify-preflight, pilot, sweep-remaining, confirm-acquire, confirm-analyze, catalogs-and-q, or verify}"
run="${2:?Supply a UTC run ID}"
detector="${3:-}"
[[ "$run" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
work="$PWD/tmp/roman-lmc-17det/$run"
result="$PWD/outputs/roman-lmc-17det/$run"
if [[ -n "${ROMAN_17DET_STORAGE_ROOT:-}" ]]; then
  storage_root="$ROMAN_17DET_STORAGE_ROOT"
  if [[ "$storage_root" != /* || ! -f "$storage_root/.roman-17det-storage" ]]; then
    printf '%s\n' 'The configured Roman staging volume is unavailable.' >&2
    exit 1
  fi
  work="$storage_root/work/$run"
  result="$storage_root/archives/$run"
elif [[ -f "$work/.relocated-to" ]]; then
  printf '%s\n' 'This run moved to the APFS staging volume. Set ROMAN_17DET_STORAGE_ROOT before continuing.' >&2
  exit 1
fi
holdout_mount=()
if [[ -n "${ROMAN_VETTING_ROOT:-}" ]]; then
  [[ "$detector" =~ ^WFI0[45]$ && -f "$ROMAN_VETTING_ROOT/holdout_freeze.json" ]]
  holdout_mount=(--mount "type=bind,src=$ROMAN_VETTING_ROOT/holdout_freeze.json,dst=/vetting-freeze.json,readonly"
                 --mount "type=bind,src=$ROMAN_VETTING_ROOT,dst=/heldout")
elif [[ "$stage" =~ ^(qual-acquire|qual-plan|det-acquire|det-analyze)$ &&
      -f "$work/.stop-after-detector" ]]; then
  stop_after="$(<"$work/.stop-after-detector")"
  [[ "$stop_after" =~ ^WFI(0[1-8]|1[0-8])$ ]]
  if [[ "$detector" > "$stop_after" ]]; then
    printf 'Detector cap reached at %s. %s remains unopened.\n' "$stop_after" "$detector"
    exit 3
  fi
fi
case "$stage" in
  preflight|verify-preflight|verify|report|confirm-analyze) network=none; [[ -z "$detector" ]] ;;
  pilot)
    [[ "$detector" == WFI10 ]]
    bash "$0" verify-preflight "$run"
    bash "$0" qual-acquire "$run" WFI10
    bash "$0" qual-plan "$run" WFI10
    bash "$0" det-acquire "$run" WFI10
    bash "$0" det-analyze "$run" WFI10
    bash "$0" report "$run"
    exit 0
    ;;
  sweep-remaining)
    [[ -z "$detector" ]]
    [[ -f "$result/detectors/WFI10/results/detector_summary.json" ]]
    [[ ! -e "$work/staging/WFI10" ]]
    bash "$0" verify "$run"
    for item in WFI{01,02,03,04,05,06,07,08,11,12,13,14,15,16,17,18}; do
      bash "$0" qual-acquire "$run" "$item"
      bash "$0" qual-plan "$run" "$item"
      bash "$0" det-acquire "$run" "$item"
      bash "$0" det-analyze "$run" "$item"
    done
    bash "$0" report "$run"
    exit 0
    ;;
  confirm-acquire) network=bridge; [[ -z "$detector" ]] ;;
  catalogs-and-q)
    case "$detector" in
      '') bash "$0" catalogs-and-q "$run" fetch; bash "$0" catalogs-and-q "$run" fit; exit 0 ;;
      fetch) network=bridge ;;
      fit) network=none ;;
      *) exit 2 ;;
    esac
    ;;
  qual-plan|det-analyze) network=none; [[ "$detector" =~ ^WFI(0[1-8]|1[0-8])$ ]] ;;
  qual-acquire|det-acquire) network=bridge; [[ "$detector" =~ ^WFI(0[1-8]|1[0-8])$ ]] ;;
  *) printf '%s\n' 'Run and verify the offline preflight before opening an acquisition stage.' >&2; exit 2 ;;
esac
if [[ "$stage" == preflight ]]; then
  [[ ! -e "$work" && ! -e "$result" ]]
  mkdir -p "$work" "$result"
  stamps="$PWD/tmp/roman-lmc-phase/20261211T054459Z/micro-stamps/m/r0101802001001001001_0001_wfi09_f146_cal"
  printf '%s\n' "$run" > "$work/host_run_id"
  python3 src/roman_storage_preflight.py --stage "$work" --sample "$stamps" --sample-pattern '*.asdf' \
    --visits 438 --patches 52 --parallel-products 1 --minimum-free-gib 5 > "$work/.host_storage.json"
  mv "$work/.host_storage.json" "$work/host_storage.json"
  mount_mode=''
  result_mode=''
else
  [[ -f "$result/SHA256SUMS" ]]
  mount_mode=',readonly'
  result_mode=',readonly'
fi
if [[ -n "$detector" ]]; then
  mount_mode=''
fi
if [[ "$stage" == det-analyze || "$stage" == report || "$stage" == confirm-analyze ||
      "$stage" == confirm-acquire || "$stage" == catalogs-and-q ]]; then
  mount_mode=''
  result_mode=''
fi
if [[ "$mount_mode" == '' ]]; then
  lock="$work/.stage-lock"
  if ! mkdir "$lock"; then
    printf '%s\n' "Another stage owns the run workspace: $lock" >&2
    exit 1
  fi
  trap 'rmdir "$lock"' EXIT
fi
if [[ "$network" == bridge ]]; then
  [[ -f "$result/preflight_pass.json" ]]
  stamps="$PWD/tmp/roman-lmc-phase/20261211T054459Z/micro-stamps/m/r0101802001001001001_0001_wfi09_f146_cal"
  if [[ "$stage" == confirm-acquire ]]; then
    storage='host_storage_confirm-acquire.json'
  elif [[ "$stage" == catalogs-and-q ]]; then
    storage="host_storage_catalogs-and-q-${detector}.json"
  else
    storage="host_storage_${stage}_${detector}.json"
  fi
  python3 src/roman_storage_preflight.py --stage "$work" --sample "$stamps" --sample-pattern '*.asdf' \
    --visits 438 --patches 52 --parallel-products 1 --minimum-free-gib 5 > "$work/.$storage"
  mv "$work/.$storage" "$work/$storage"
fi
original_image=sha256:e30b983ce15858ae8408e6eb3e730d16e1580c4f93fb8809b864e65acc5ec502
image="${ROMAN_17DET_IMAGE:-$original_image}"
revalidation="${ROMAN_17DET_REVALIDATION:-}"
[[ "$image" =~ ^sha256:[a-f0-9]{64}$ ]]
runtime_mount=()
if [[ "$image" != "$original_image" && "$stage" != preflight ]]; then
  [[ "$revalidation" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
  runtime_archive="$PWD/outputs/roman-lmc-17det/$revalidation"
  [[ -f "$runtime_archive/preflight_pass.json" ]]
  runtime_mount=(--mount "type=bind,src=$runtime_archive,dst=/runtime-preflight,readonly")
fi
launcher=(docker)
if command -v caffeinate >/dev/null; then
  launcher=(caffeinate -i "$(command -v docker)")
fi
"${launcher[@]}" run --init --read-only --name "roman-lmc-17det-$run-$stage${detector:+-$detector}-$(date -u +%H%M%S)" --network "$network" --cpus 1.5 --memory 2g --memory-swap 2g \
  -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
  -e TMPDIR=/night -e XDG_CACHE_HOME=/night/.cache -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONUNBUFFERED=1 \
  -e "ROMAN_17DET_RUNTIME_IMAGE=$image" -e "ROMAN_17DET_REVALIDATION=$revalidation" \
  ${runtime_mount[@]+"${runtime_mount[@]}"} \
  ${holdout_mount[@]+"${holdout_mount[@]}"} \
  --mount "type=bind,src=$PWD/src,dst=/app/src,readonly" \
  --mount "type=bind,src=$PWD/data/lmc-sample,dst=/discovery-data,readonly" \
  --mount "type=bind,src=$PWD/data/kepler-ngc6811/roman_siaf.xml,dst=/siaf.xml,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-independent-transits/metadata,dst=/metadata,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-holdout/20261211T044638Z,dst=/original,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-night/20261211T043617Z,dst=/calibration,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-followup/20261211T052729Z,dst=/followup,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-phase/20261211T054459Z,dst=/lead-archive,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-discovery,dst=/evidence,readonly" \
  --mount "type=bind,src=$PWD/tmp/roman-lmc-discovery,dst=/previous,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-two-leads/20261211T130820Z,dst=/wfi08-cal,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-two-leads/20261211T065959Z,dst=/two-lead-baseline,readonly" \
  --mount "type=bind,src=$work,dst=/night$mount_mode" --mount "type=bind,src=$result,dst=/reported$result_mode" \
  --entrypoint python "$image" /app/src/roman_lmc_17det.py "$stage" ${detector:+"$detector"}
