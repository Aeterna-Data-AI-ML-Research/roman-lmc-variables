#!/bin/sh
set -eu

output=${1:?Specify a new directory for the dashboard artifact}
case "$output" in
  /*) ;;
  *) output="$PWD/$output" ;;
esac
cd "$(dirname "$0")/.."

set -- docs/discoveries/variable-stars/*/files/card_*.png
if [ ! -f "$1" ]; then
  echo 'No discovery cards found under docs/discoveries' >&2
  exit 1
fi

mkdir "$output"
cp index.html "$output/"
cp -R site "$output/site"
for asset in "$@" docs/discoveries/variable-stars/files/fig1_lmc_sky_and_detector_locations.png \
  docs/discoveries/variable-stars/files/fig1_lmc_sky_and_detector_locations.pdf \
  docs/discoveries/variable-stars/*/files/finder.png \
  docs/discoveries/variable-stars/*/files/measurements.json \
  docs/discoveries/variable-stars/*/files/light_curves.csv \
  docs/discoveries/variable-stars/*/files/illustration.jpg \
  docs/discoveries/variable-stars/*/files/illustration.gif; do
  test -f "$asset"
  mkdir -p "$output/$(dirname "$asset")"
  cp "$asset" "$output/$asset"
done

# Nginx workers need read access even when the source volume reports owner-only modes.
find "$output" -type d -exec chmod 755 {} +
find "$output" -type f -exec chmod 644 {} +
