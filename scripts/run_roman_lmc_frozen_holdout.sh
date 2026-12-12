#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."

run="${1:?Supply the sweep UTC run ID}"
vetting="${2:?Supply the vetting UTC run ID}"
[[ "$run" =~ ^[0-9]{8}T[0-9]{6}Z$ && "$vetting" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
export ROMAN_17DET_STORAGE_ROOT="${ROMAN_17DET_STORAGE_ROOT:-/Volumes/RomanSweep}"
export ROMAN_VETTING_ROOT="$ROMAN_17DET_STORAGE_ROOT/archives/detector-vetting/$vetting"
export ROMAN_17DET_IMAGE=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
export ROMAN_17DET_REVALIDATION=20261211T162504Z
ledger="$ROMAN_17DET_STORAGE_ROOT/work/$run/progress.sqlite3"
[[ -f "$ledger" && -f "$ROMAN_VETTING_ROOT/holdout_freeze.json" ]]
[[ "$(sqlite3 -readonly "$ledger" 'PRAGMA integrity_check')" == ok ]]
digest="$(shasum -a 256 "$ROMAN_VETTING_ROOT/holdout_freeze.json")"
digest="${digest%% *}"
[[ "$(sqlite3 -readonly "$ledger" "select count(*) from events where stage='holdout_vetting_frozen' and status='succeeded' and json_extract(details,'$.sha256')='$digest'")" == 1 ]]

for detector in WFI04 WFI05; do
  for stage in qual-acquire qual-plan det-acquire det-analyze; do
    completed="$(sqlite3 -readonly "$ledger" "select count(*) from runs r join events e on r.id=e.run_id where r.job='roman_lmc_17det_${stage}_${detector}' and r.status='succeeded' and e.stage='verified_holdout_freeze' and json_extract(e.details,'$.sha256')='$digest'")"
    if [[ "$completed" == 0 ]]; then
      bash scripts/run_roman_lmc_17det.sh "$stage" "$run" "$detector"
    fi
  done
done
unset ROMAN_VETTING_ROOT
bash scripts/run_roman_lmc_detector_replay.sh verify-heldout "$run" "$vetting"
