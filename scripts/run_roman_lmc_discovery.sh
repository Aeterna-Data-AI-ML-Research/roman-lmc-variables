#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
work="$PWD/tmp/roman-lmc-discovery"
metadata="${ROMAN_VISIT_LIST_DIR:-$PWD/tmp/roman-independent-transits/metadata}"
siaf="${ROMAN_SIAF_XML:-$PWD/data/kepler-ngc6811/roman_siaf.xml}"
image=sha256:e30b983ce15858ae8408e6eb3e730d16e1580c4f93fb8809b864e65acc5ec502
mkdir -p "$work/fresh-patch"
stage="${1:?Usage: run_roman_lmc_discovery.sh all|offline|audit|coverage|acquire|q-retry|sed|pixels|qualification|search|catalogs|vet|fresh-plan|fresh-acquire|fresh-pixels|systematics|known-catalogs|known|archive}"
shift
archive_mounts=()
network=(--network none)
case "$stage" in
  all)
    for step in coverage acquire sed pixels qualification fresh-plan; do
      bash "$0" "$step"
    done
    if [[ "${1:-}" == --include-fresh ]]; then
      bash "$0" fresh-acquire
      bash "$0" fresh-pixels
    fi
    for step in search catalogs vet; do
      bash "$0" "$step" "$@"
    done
    bash "$0" archive
    exit ;;
  coverage|acquire|q-retry|fresh-acquire)
    network=(--network bridge)
    module=roman_lmc_discovery_archive
    if [[ "$stage" != coverage ]]; then
      visits=8
      workers=1
      floor=1
      if [[ "$stage" == fresh-acquire ]]; then
        visits=48
        workers=2
        floor=6
      fi
      python3 src/roman_storage_preflight.py --stage "$work" --sample "$PWD/data/roman-lmc-cadence" \
        --visits "$visits" --parallel-products "$workers" --minimum-free-gib "$floor" \
        > "$work/${stage}_storage_preflight.json"
    fi
    set -- "$stage" "$@" ;;
  fresh-plan) module=roman_lmc_discovery_archive; set -- "$stage" "$@" ;;
  sed) module=roman_lmc_discovery_sed ;;
  pixels) module=roman_lmc_discovery_pixels ;;
  fresh-pixels) module=roman_lmc_discovery_pixels; set -- --patch wfi09-fresh "$@" ;;
  offline)
    if [[ "${1:-}" == all ]]; then
      for step in independent-early colors differences rerank archive independent confirmation-coverage confirmation-archive; do
        bash "$0" offline "$step"
      done
      exit
    fi
    module=roman_lmc_offline_refinement
    if [[ "${1:-}" == archive || "${1:-}" == confirmation-archive ]]; then
      folder=offline-refinement
      if [[ "$1" == confirmation-archive ]]; then folder=confirmation; fi
      refinement="$PWD/outputs/roman-lmc-discovery/$folder"
      mkdir -p "$refinement"
      archive_mounts=(-v "$refinement:/refinement")
    fi
    if [[ "${1:-}" == confirmation-coverage ]]; then
      set -- "$@" --stage-free-bytes "$(df -Pk "$work" | awk 'NR==2 {printf "%.0f", $4 * 1024}')"
    fi
    stage="offline-${1:-}" ;;
  audit)
    module=roman_lmc_offline_refinement
    stage="repeat-${1:?Usage: audit controls|geometry|catalogs|jackknife|micro-plan|micro-headers|micro-acquire|micro-fit|archive}"
    shift
    set -- "$stage" "$@"
    if [[ "$stage" == repeat-catalogs || "$stage" == repeat-micro-headers || "$stage" == repeat-micro-acquire ]]; then
      network=(--network bridge)
    fi
    if [[ "$stage" == repeat-archive ]]; then
      audit="$PWD/outputs/roman-lmc-discovery/repeat-audit"
      mkdir -p "$audit"
      archive_mounts=(-v "$audit:/refinement")
    fi ;;
  qualification) module=roman_lmc_discovery_qualification ;;
  systematics) module=roman_lmc_discovery_systematics ;;
  search|catalogs|vet) module=roman_lmc_discovery_search; set -- "$stage" "$@"
    if [[ "$stage" == catalogs ]]; then network=(--network bridge); fi ;;
  target-plan|target-acquire|target-photometry|target-independent|target-missing)
    module=roman_lmc_discovery_followup
    set -- "$stage" "$@"
    if [[ "$stage" == target-acquire || "$stage" == target-missing ]]; then network=(--network bridge); fi
    if [[ "$stage" == target-acquire ]]; then
      python3 src/roman_storage_preflight.py --stage "$work" --sample "$PWD/data/roman-lmc-cadence" \
        --visits 8 --parallel-products 1 --minimum-free-gib 1 > "$work/target_acquire_storage_preflight.json"
    fi ;;
  known|known-catalogs)
    module=roman_lmc_discovery_known
    set -- "$stage" "$@"
    if [[ "$stage" == known-catalogs ]]; then network=(--network bridge); fi ;;
  archive)
    module=roman_lmc_discovery_publish
    real="$PWD/outputs/roman-lmc-discovery"
    simulation="$PWD/data/simulation/roman-lmc-discovery"
    mkdir -p "$real" "$simulation"
    archive_mounts=(-v "$real:/reported" -v "$simulation:/simulation") ;;
  *) exit 2 ;;
esac
exec docker run --rm --init ${archive_mounts[@]+"${archive_mounts[@]}"} "${network[@]}" --name "roman-lmc-discovery-$stage" \
  --cpus 1.5 --memory 2g --memory-swap 2g \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  -e TMPDIR=/output -e PYTHONDONTWRITEBYTECODE=1 \
  -v "$PWD/src:/app/src:ro" -v "$PWD/data:/data:ro" -v "$PWD/outputs:/evidence:ro" \
  -v "$work/fresh-patch:/fresh:ro" \
  -v "$PWD/config/roman-photometry-qualification.json:/qualification.json:ro" \
  -v "$metadata:/metadata:ro" -v "$siaf:/siaf.xml:ro" -v "$work:/output" \
  --entrypoint python "$image" "/app/src/$module.py" "$@"
