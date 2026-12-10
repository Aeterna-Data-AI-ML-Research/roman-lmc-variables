# Frozen search on 300 new TESS stars

This is a search on new targets using the released [catalog-aware TESS pipeline](TESS_DISPOSITION.md#fresh-holdout-and-reserved-search). The independent release test recovered 267 of 300 injected 1% transits and put the one-sided 95% upper bound on unresolved alerts at 0.9936%. The preceding pilot searched 20 reserved targets. The present 300 are distinct from those and from every other previous benchmark and reserved target.

Use the same four sectors (2, 4, 7 and 8), with 75 distinct TIC IDs per sector, the same seeded archive order, and the same quality and coverage requirements. Exclude the 1,280 earlier TIC IDs before selection. Verify the public calibrated FITS files and record their SHA-256 values. [MAST TESS products](https://archive.stsci.edu/missions-and-data/tess/data-products.html)

The search verifies the original holdout release, its manifest, the original model source hashes, the frozen catalog snapshots, and the calibration before reading any candidate FITS. It reuses the same two-minute fitting, period and phase checks, and diagnostic vetoes. Run it without a network connection and with the science and calibration files mounted read-only. The report lists unresolved signals as follow-up leads. Catalog-matched planets, cataloged false signals, and signals rejected by physical vetoes have separate labels. A physical veto records its supporting test and does not establish the exact astrophysical source of the dip.

## Reproduce

Work at the repository root and stage the SQLite and resource outputs in `tmp/tess-candidate-search/`. Use the frozen snapshots already archived under `outputs/tess-disposition/`. The acquisition command can read the MAST indexes directly. To use the identical cached indexes, copy the four `sector*-products.sh` files from the earlier acquisition before running it.

```bash
set -e
set -o pipefail
export TMPDIR="$PWD/tmp"
work="$PWD/tmp/tess-candidate-search"
mkdir -p "$work"/{acquire,search} data/tess-candidate-search

COPYFILE_DISABLE=1 tar --format ustar --no-xattrs -cf - \
  Dockerfile requirements.txt src/*.py config/pilot-products.json |
  docker build --platform linux/arm64 -t roman-tess-candidate-search -

limits=(--cpus=1.5 --memory=2g --memory-swap=2g -e OMP_NUM_THREADS=1
  -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e TMPDIR=/output)
archive="type=bind,source=$PWD/data,target=/archive,readonly"
fresh="type=bind,source=$PWD/data/tess-candidate-search,target=/data"
catalog="type=bind,source=$PWD/outputs/tess-disposition/catalog,target=/catalog,readonly"
calibration="type=bind,source=$PWD/outputs/tess-disposition/development,target=/calibration,readonly"
gate="type=bind,source=$PWD/outputs/tess-disposition/holdout,target=/gate,readonly"
script=/app/src/tess_candidate_search.py

docker run --rm "${limits[@]}" --mount "$archive" --mount "$fresh" \
  --mount "type=bind,source=$work/acquire,target=/output" \
  --entrypoint python roman-tess-candidate-search "$script" acquire
docker run --rm "${limits[@]}" --network none --mount "$archive" --mount "$fresh,readonly" \
  --mount "$catalog" --mount "$calibration" --mount "$gate" \
  --mount "type=bind,source=$work/search,target=/output" \
  --entrypoint python roman-tess-candidate-search "$script" search
```

## Results

| Disposition | Stars |
| --- | ---: |
| Unresolved signals for follow-up | **0** |
| Catalog-matched known planets | **0** |
| Catalog-matched false signals | **0** |
| Transit-like alerts rejected by physical vetting | **5** |
| Targets with no alert | 295 |

All five rejected alerts had a secondary dip at least 35% as deep as the primary, with significance from 5.5 to 18.9 sigma. Three also showed significant transit-phase centroid motion and three had a harmonic fit that explained part of the primary. The tests overlapped for one target.

| TIC | Fitted period (days) | Secondary / primary depth | Additional veto evidence |
| --- | ---: | ---: | --- |
| 130265335 | 1.26812 | 65% | Harmonic variation |
| 123480394 | 0.92050 | 92% | Centroid motion |
| 255697796 | 0.82028 | 49% | Harmonic variation |
| 382631678 | 0.99761 | 74% | Centroid motion |
| 38450549 | 0.93674 | 35% | Centroid motion and harmonic variation |

The external mount briefly delayed manifest visibility after the successful transfer. An offline restart reconciled the existing manifest and all 300 acquisition ledger rows, with no downloads repeated. The scoring run verified the FITS checksums. Peak search usage was 0.36 CPU core and 136 MiB working memory. Both archived SQLite databases passed integrity checks. The per-target JSON and CSV, disposition report, resource logs, and SQLite databases are in `outputs/tess-candidate-search/`.
