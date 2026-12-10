#!/usr/bin/env bash
# Run from the repository root after starting the archive acquisition.
set -euo pipefail

acquisition="${1:-roman-dense-acquisition-v2}"
preview="${2:-}"
work="$PWD/tmp/roman-dense-overnight"
frames="$PWD/data/roman-dense-lmc"
results="$PWD/outputs/roman-dense-overnight"
export TMPDIR="$PWD/tmp"
export COPYFILE_DISABLE=1
mkdir -p "$work/analysis" "$results"

while :; do
  if ! status="$(docker container inspect --format '{{.State.Status}}' "$acquisition")"; then
    printf 'Docker status temporarily unavailable at %s UTC\n' "$(date -u '+%Y-%m-%d %H:%M:%S')"
    sleep 30
    continue
  fi
  if [[ "$status" == exited || "$status" == dead ]]; then
    if code="$(docker container inspect --format '{{.State.ExitCode}}' "$acquisition")"; then
      if [[ "$code" != 0 ]]; then
        printf 'Roman acquisition exited with code %s\n' "$code" >&2
        exit "$code"
      fi
      [[ -s "$frames/manifest.json" ]] && break
    fi
  fi
  sleep 15
done

if [[ -n "$preview" ]]; then
  while :; do
    if state="$(docker container inspect --format '{{.State.Status}}' "$preview")"; then
      [[ "$state" == exited || "$state" == dead ]] && break
    fi
    sleep 15
  done
fi

printf 'Starting offline dense Roman analysis at %s UTC\n' "$(date -u '+%Y-%m-%d %H:%M:%S')"
limits=(--cpus=1.5 --memory=2g --memory-swap=2g -e OMP_NUM_THREADS=1
  -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e TMPDIR=/output)
analysis=roman-dense-analysis
while ! docker container inspect "$analysis" >/dev/null 2>&1; do
  if docker run -d --restart on-failure:2 --name "$analysis" "${limits[@]}" --network none \
      --mount "type=bind,source=$PWD/data,target=/archive,readonly" \
      --mount "type=bind,source=$frames,target=/data,readonly" \
      --mount "type=bind,source=$work/analysis,target=/output" \
      --entrypoint python roman-dense-analysis /app/src/roman_dense_photometry.py; then
    break
  fi
  sleep 30
done

while :; do
  if state="$(docker container inspect --format '{{.State.Status}} {{.State.ExitCode}}' "$analysis")"; then
    read -r status code <<< "$state"
    if [[ "$status" == exited || "$status" == dead ]]; then
      docker logs --tail 30 "$analysis" || true
      test "$code" = 0
      break
    fi
  fi
  sleep 15
done

for database in "$work/acquisition/acquisition.sqlite3" "$work/analysis/progress.sqlite3"; do
  test "$(sqlite3 -readonly "$database" 'pragma integrity_check;')" = ok
  test "$(sqlite3 -readonly "$database" 'select status from runs order by id desc limit 1;')" = succeeded
done
cp "$work/acquisition"/{acquisition.sqlite3,acquisition_resources.csv,selection.json,visits_M.csv} "$results/"
cp "$work/analysis"/* "$results/"
printf 'Dense Roman benchmark archived at %s UTC\n' "$(date -u '+%Y-%m-%d %H:%M:%S')"
