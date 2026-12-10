# Real Roman per-visit precision

The target comes from the [repeated-transit simulations](ROMAN_REPEATED_TRANSIT_SEARCH.md). That successful short-period scenario assumed 0.59–0.68% white scatter per visit for three profiles and lower short-correlated noise. This benchmark tests repeatability on real Level 2 pixel data. It is a precision test and excludes a candidate search.

## Test design

- Use the dense WFI09/F146 development patch at `(224, 2304)` from program 1018. Validate on a fresh 1,024 × 1,024 patch at reference pixels `(2304, 2304)` that had only been considered in the original source-count screen. It is disjoint from both dense analysis patches. Retrieve the first 36 visits of the existing 120-visit manifest for the fresh patch. Confirm the original Level 2 SHA-256 and retain only its new native science, error, and DQ cutout. This validates transfer across detector area and stars at the same cadence. The fresh patch has a shorter observing span and shares the visits with the development sequence.
- Compare the native joint empirical PSF with median reference-star normalization against three alternatives. These are the same joint fit with a robust weighted ensemble, and fractional 3.5- and 5-pixel apertures with a planar annular background and the weighted ensemble. Preserve DQ flags in both methods. Derive the ensemble weights on reference stars using training epochs only. Test aperture signal response with a separate empirical PSF trained on disjoint calibration stars.
- Alternate blocks of six visits between training and evaluation. Rank up to eight isolated stars by training precision using the baseline method. Select the photometry method by the median of the worse of the per-star normalized adjacent-difference MAD and visit-flux MAD over the same covered development stars. The frozen score divides by measured response, capped at unity, as a conservative screening diagnostic. Freeze the method before examining evaluation epochs on the fresh patch.
- On evaluation epochs, report adjacent-difference MAD divided by √2, visit-flux MAD, unfiltered RMS, propagated measurement error, source response, and coverage. The first metric estimates short-timescale per-visit noise. The RMS shows whether that precision holds across the evaluation span. Adjacent pairs may not span a skipped visit. Interpret the response-scaled fields as screening diagnostics. Aperture response to a fixed absolute injected flux includes encircled energy and is distinct from the attenuation of a fractional transit in a normalized isolated-star light curve.

## Reproduce

Use the clean Docker build context in [the dense benchmark](ROMAN_DENSE_OVERNIGHT.md#reproduce-and-monitor). In the following commands the updated image is tagged `roman-visit-precision`. The retrieval container has network access for public archive data. Both photometry containers use `--network none`. Run from `/Volumes/pics/kaggle/roman`.

```bash
work="$PWD/tmp/roman-visit-precision"
mkdir -p "$work"/{acquisition,fresh-cutouts,development,validation}
limits=(--cpus 1.5 --memory 2g --memory-swap 2g
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1)
archive=(--mount "type=bind,source=$PWD/data,target=/archive,readonly")
docker run --rm "${limits[@]}" "${archive[@]}" -e TMPDIR=/scratch \
  --tmpfs /roman-download-buffer:rw,size=768m \
  --mount "type=bind,source=$work/acquisition,target=/scratch" \
  --mount "type=bind,source=$work/fresh-cutouts,target=/data" \
  --entrypoint python roman-visit-precision /app/src/roman_dense_cutouts.py \
  --locked-manifest /archive/roman-dense-lmc/manifest.json --fresh-origin 2304 2304 --count 36 \
  --download-buffer /roman-download-buffer
docker run --rm "${limits[@]}" "${archive[@]}" --network none -e TMPDIR=/output \
  --mount "type=bind,source=$PWD/data/roman-dense-lmc,target=/data,readonly" \
  --mount "type=bind,source=$work/development,target=/output" \
  --entrypoint python roman-visit-precision /app/src/roman_visit_precision.py
docker run --rm "${limits[@]}" "${archive[@]}" --network none -e TMPDIR=/output \
  --mount "type=bind,source=$work/fresh-cutouts,target=/data,readonly" \
  --mount "type=bind,source=$work/development,target=/development,readonly" \
  --mount "type=bind,source=$work/validation,target=/output" \
  --entrypoint python roman-visit-precision /app/src/roman_visit_precision.py \
  --frozen /development/precision_report.json
```

The bounded temporary download buffer avoids staging full-frame network transfers on the external Docker bind mount. Verified cutouts, reports, and SQLite writes remain in the project workspace under `tmp/roman-visit-precision/`.

## Results

The weighted 3.5-pixel aperture won the frozen development comparison. On the six stars with valid evaluation coverage in all methods, the median of the worse of the direct point-to-point and visit-flux MAD estimates fell from 8.58% with the joint PSF and median ensemble to 2.78% with the selected aperture. The best development star, 7287, reached 0.623% adjacent-visit scatter from 42 pairs, 0.851% visit-flux MAD, and 1.019% unfiltered RMS.

The fresh patch covered 36 verified visits across 1.24 hours at 1.95-minute median cadence. The frozen aperture reduced the median direct noise from 3.51% to 2.90% on the six stars covered by all methods. On the eight selected fresh-patch stars, only star 2795 reached the 0.7% adjacent-visit target. Its estimate was 0.651% from 11 consecutive pairs among 16 valid evaluation visits, with 0.443% robust visit scatter, 0.768% unfiltered RMS, and 0.540% formal noise. None reached 0.7% for both adjacent-visit scatter and RMS. The response-scaled screening median on the six shared stars was 5.15% with the aperture and 4.97% with the baseline, so the fresh-patch improvement in raw scatter did not produce a gain on that diagnostic.

The results demonstrate short-timescale precision in the 0.6–0.7% range for one star on each patch. They leave the sustained and population-level noise targets unverified. The 36-visit sequence tests transfer across stars and detector position over a short span with shared observing conditions.

All three SQLite databases passed integrity and successful-stage checks. The fresh-patch analysis ran offline and peaked at 308 MiB working memory and 0.63 sampled CPU cores. Acquisition provenance, per-star measurements, coverage, and SQLite ledgers are in `outputs/roman-visit-precision/`.

## Why the short-timescale and overall scatter differ

The reconstructed light curve for fresh-patch star 2795 reproduces 0.651% adjacent-difference MAD and 0.768% RMS. Replacing the adjacent MAD with an adjacent RMS gives 0.666%, so the difference is mainly due to the timescales sampled. The three held-out blocks averaged +0.634%, +0.185%, and −0.168% relative to the median. Changes between blocks contribute 19.3% of the mean-centered variance, while the within-block RMS is 0.647%. Visit `0101802001001001067` was 1.930% above the median and supplied 39.5% of squared residuals about that median. Recentering after omitting it gives 0.618% RMS. The omission and block centering are diagnostic checks. Both the visit and the block offsets remain in the measured precision and holdout scoring.

## Longer-sequence test

The fresh detector patch extends to the first 72 visits of the same parent manifest, with the original and appended visits verified against their original Level 2 SHA-256. The initial 36 are used for method development only. Train the comparison ensemble, target selection, empirical PSF samples, and optional pixel-phase and sky regression before using the appended 36 visits. The 12 highest-ranked covered isolated stars were frozen using the original training epochs. The cohort includes an additional disjoint comparison subset that was available in the earlier reference catalog.

Compare the original tracked aperture with WCS-registered fixed apertures of 3.0, 3.5, and 4.25 native pixels, and a fixed 3.5-pixel aperture with a training-only pixel-phase, sky, and centroid-offset correction. The tuning segments selected 4.25 pixels by the number of stars below 0.7% on both raw adjacent-difference scatter and RMS, with paired median noise used to break ties. The same method, stars, and calibration fit are used for the 36 appended visits. The secondary longer-span comparison combines original evaluation epochs and all appended visits, using their actual time spacing. The original evaluation epochs helped select the method, so the combined span is descriptive. Counts require valid coverage in at least 70% of evaluation visits and enough adjacent pairs for the scatter estimate.

For reproduction, build the updated `roman-visit-precision` image. Extend the initial acquisition with `--count 72` and keep the original 36-visit manifest separately. With the unchanged read-only input mounts and Docker caps, use `/app/src/roman_precision_followup.py` as the Python entry point. First mount the archived original manifest read-only and pass `--manifest /locked/fresh_cutout_manifest.json`. Then mount the tuning output read-only at `/tuning`, the extended cutouts read-only at `/data`, and a separate workspace output, and pass `--manifest /data/manifest.json --frozen /tuning/precision_followup_frozen.json`.

### Verified 72-visit results

The extended sequence spans 2.48 hours. On the 36 previously unused visits, the frozen 4.25-pixel aperture lowered the paired median of the worse of adjacent-visit scatter and RMS from 1.43% to 1.21% across ten stars, an improvement of about 16%. It did not increase the number below the 0.7% target on both measures. Both the frozen and baseline methods reached the target on the same two stars out of 12 selected. The baseline covered 11 stars and the larger aperture covered 10.

| Star | New visits, fixed 4.25 px adjacent noise | New visits, fixed 4.25 px RMS | Combined evaluation RMS, fixed 4.25 px |
| --- | ---: | ---: | ---: |
| 7792 | 0.416% | 0.443% | 0.605% |
| 2795 | 0.586% | 0.655% | 0.714% |

Only star 7792 sustained both measures below 0.7% on the combined evaluation span with either the baseline or frozen aperture. The fixed aperture reduced the residual in the original suspect visit for star 2795 from +1.93% to +1.29%. The baseline comparison ensemble had a median residual near zero after normalization but 1.80% MAD that visit. The evidence identifies a differential excursion and slower offsets, with no single detector or stellar cause established.

All 72 Level 2 checksums match the parent sequence. All three follow-up SQLite databases passed integrity and completion checks. The validation ran offline at the same limits and peaked at 334 MiB working memory and 0.97 sampled CPU cores. The visit-level diagnosis, frozen method, held-out light-curve statistics, and ledgers are in `outputs/roman-visit-precision/longer/`.

## Bright-visit pointing, background, and detector audit

Recheck the same 72 checksum-locked cutouts with the original target IDs. Compare the bright visit's image registration residual, source centroid offset, subpixel position, fitted local sky, raw aperture flux, comparison-ensemble throughput, and pixel DQ footprint against the other visits. Record DQ flags separately in the fractional source aperture and the sky annulus. The cutouts support exposure-level astrometry and Level 2 DQ checks. They cannot establish intra-exposure pointing or exclude detector effects absent from the DQ array. [Roman WFI data quality](https://roman-docs.stsci.edu/data-handbook/wfi-data-levels-and-products/data-quality-information) · [WFI exposure-level calibration issues](https://roman-docs.stsci.edu/roman-news-hub/known-issues/known-issues-for-wfi-exposure-level-data-products)

Compare the frozen 4.25-pixel aperture with a training-only pointing correction, alternate sky fits, and their combination. The pointing correction uses subpixel phase and the tracked-to-fixed centroid offset. The sky tests separately exclude sky pixels within 2.5 pixels of cataloged neighbors, exclude sky pixels adjoining a DQ-flagged pixel, and apply both exclusions. Source-aperture DQ requirements stay fixed. All fits retain the suspect visit when usable. Neither its flux nor the appended visits enter the nuisance fits. Compare both adjacent-visit scatter and RMS against 0.7% using the existing coverage rule. This is a retrospective test on the same field and previous exposures.

Build the updated image and run `/app/src/roman_precision_visit_audit.py --frozen /tuning/precision_followup_frozen.json` with the same capped, offline container settings as the longer-sequence test. Mount the 72 cutouts at `/data`, the archived tuning directory at `/tuning`, and the original archive at `/archive`, all read-only. Stage outputs in `tmp/roman-visit-precision/visit-audit-factors/`.

### Verified audit results

The bright visit's astrometric registration residual was 0.050 pixels, versus a 72-visit median of 0.063 pixels. The patch background was 1.65995 in the calibrated pixel units, nearly equal to the median of 1.65971. The fitted local sky was moderately lower than usual, about 1.5 scaled MADs below its median. Neither the tracked aperture nor the fixed aperture contained DQ-flagged pixels, and their sky rings had no directly flagged pixels. One nearby pixel outside these footprints carried `DO_NOT_USE|TELEGRAPH`. Guarding its surroundings and neighboring sources changed the target's extracted flux at that visit by only 0.0065%, so the shift in the normalized residual is not evidence that the on-target sky fit caused the bright visit. Removing the measured pointing dependence changed the frozen-aperture excess from +1.29% to +1.19%. Neighbor masking reduced it to +0.84% after comparison-star calibration. These checks do not establish a pointing, background, or flagged-pixel cause.

| Method | Stars meeting 0.7% on 36 appended visits | Stars meeting 0.7% across the combined evaluation |
| --- | ---: | ---: |
| Earlier tracked 3.5 px | 2 | 1 |
| Frozen fixed 4.25 px | 2 | 1 |
| Pointing correction only | 1 | 1 |
| Neighbor mask in sky annulus | 2 | 1 |
| DQ margin mask in sky annulus | 2 | 1 |
| Both sky masks | 1 | 1 |
| Both sky masks with pointing correction | 0 | 0 |

Counts use both adjacent-visit scatter and RMS. The frozen fixed aperture and each correction had adequate coverage for ten of the twelve selected stars on those evaluation segments. The earlier tracked version covered eleven. The isolated pointing correction improved the combined paired median from 1.33% to 1.19%, while the number of sustained target stars stayed at one. The audit retained the suspect visit when usable, measured all 72 verified cutouts under the original offline limits, and passed SQLite integrity checks. Reports, per-visit audits, and the ledger are archived in `outputs/roman-visit-precision/visit-audit/`.
