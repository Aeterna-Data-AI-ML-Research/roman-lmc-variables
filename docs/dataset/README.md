# Roman LMC commissioning datasets

Each directory contains the Git profile for one source. The deposit ZIP adds the source-specific native-pixel products and SQLite snapshot inside the same directory layout. The data dictionaries, manifests, verified science tables, citation metadata and offline replay scripts are available in both profiles.

| Source | Dataset |
| --- | --- |
| WFI01-820 | [Release v1.0.0](zenodo_wfi01_820_v1/README.md) |
| LMC-1272 | [Release v1.0.0](zenodo_lmc_1272_v1/README.md) |
| WFI09-184508 | [Release v1.0.0](zenodo_wfi09_184508_v1/README.md) |
| WFI09-212287 | [Release v1.0.0](zenodo_wfi09_212287_v1/README.md) |

## Rebuild the WFI09 discovery releases

Use the original local workspace containing the sealed science archives and cached pixels. The builder reads source paths from the provenance index in each release. For LMC-1272, the catalog and original deposit SQLite ledgers have no upstream fixity seal. Their read-only snapshots pass SQLite integrity checks and their hashes are recorded at build time. The centroid and photometry files in that release use the earlier checksum-verified supplements.

Run this from the repository root with fresh output folders. The first invocation verifies and extracts just the two target rows from the original multi-source WFI09 packs, preserving the native arrays and WCS header prefixes. The second invocation verifies the source files selected for each bundle and writes the three ZIPs, checksum sidecars and Git profiles. The scripts reuse the pinned image. No remote data is required.

```sh
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
inputs="$PWD/tmp/wfi09_release_inputs"
stage="$PWD/tmp/zenodo_other_discoveries_v1"
mkdir "$inputs" "$stage"
volume=$(docker volume create)

docker run --rm --network none --cpus 1.5 --memory 2g --memory-swap 2g \
  -e OPENBLAS_NUM_THREADS=1 -e OMP_NUM_THREADS=1 -e PYTHONDONTWRITEBYTECODE=1 \
  -v "$PWD:/workspace:ro" -v "$inputs:/stage" --entrypoint python "$image" \
  /workspace/scripts/extract_wfi09_release_pixels.py --workspace /workspace --output /stage

docker run --rm --network none --cpus 1.5 --memory 2g --memory-swap 2g \
  -e OPENBLAS_NUM_THREADS=1 -e OMP_NUM_THREADS=1 -e PYTHONDONTWRITEBYTECODE=1 \
  -v "$PWD:/workspace:ro" -v "$volume:/stage" --entrypoint python "$image" \
  /workspace/scripts/build_wfi09_discovery_releases.py --workspace /workspace --stage /stage \
  --pixel-inputs /workspace/tmp/wfi09_release_inputs 1272 184508 212287

docker run --rm --network none --cpus 1.5 --memory 2g --memory-swap 2g \
  -v "$volume:/stage:ro" --entrypoint tar "$image" -C /stage -cf - . | tar -xf - -C "$stage"
find "$stage" -type f -name '._*' -delete
docker volume rm "$volume"
```

Verify each ZIP with the packaged `scripts/verify_release.py --zip` and its separate checksum sidecar. Follow each dataset's README for the numerical checks. Releases are staged for manual deposit. The citation metadata can be updated with assigned version DOIs after Zenodo publication.
