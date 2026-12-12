# Roman Dataset M 17-detector sweep

The sweep tests the frozen WFI09 studentized transit search on fresh Roman stars. WFI09 is excluded. Candidate ranking uses a single Level 2 exposure, independent of the 438-visit search, with a 0.45% propagated aperture error ceiling and detector coordinates from 700 to 3400 pixels on both axes. Saturation and clean-core coverage determine reserve promotion. The scorer and physical vetoes retain the exact source fingerprints, thresholds, and weights from the WFI09 audit. [WFI09 recovery and alert audit](ROMAN_LMC_WFI09_FOLLOWUP.md)

## Sealed observing split

The STScI Dataset M list has 795 visits. The previous 141-visit late follow-up included the designated qualification image, `0101802001001001001`. The approved split keeps that visit for qualification and drops it from late confirmation. There is now one qualification visit, 438 search visits, 140 late confirmation visits, and 216 early confirmation visits. Every visit belongs to one set. [STScI Dataset M description](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/high-cadence-time-series-datasets)

## Verified offline audit

Preflight run `20261211T134603Z` completed in 20.8 seconds in the pinned offline Docker image. All ten random 33 × 33 stamps matched the full Level 2 exposure bit for bit for SCI, ERR, and DQ. Row-permutation differences were zero on the eight cached curves and on the shifted score matrix. The synchronized shift test raised 14 alerts on one of eight stars across 2,048 shifted star trials. The median alert rate was zero and the pooled rate was 0.684%. Those shifts share stars and visits. This is a scorer check and does not supply the survey false-alert bound.

The host preflight measured 98.3 GiB free on the external workspace. In an earlier attempt Docker had reported the nearly full internal volume through its bind-mount filesystem and disconnected during the subsequent audit. The completed audit records both readings. Its reported Docker bind free space was 14.1 GiB. The successful archive contains the SQLite snapshot, SHA-256 manifest, preflight report, resource log, and exact visit IDs.

The MAST missions query identified the exact WFI10 Level 2 qualification product. The download-info S3 URL returned HTTP 403. The alternate MAST retrieve-product URL redirected to the public S3 object and passed a range probe. The qualification acquisition uses that route and checks lengths, ETags, visit identity, and file hashes.

WFI10's qualification file and all 438 search WCS headers verified. The single-image selector found 77 eligible stars and sealed 30 primary targets, 10 reserves, and 12 disjoint PSF stars. The primary stars had a median qualification error of 0.356%. The target window spans detector rows 703.5–2001.2. One search visit used the archive operations bucket, so its native read used MAST's signed route and was checked against the original sealed header and ETag. The frozen target list and visit clock stayed fixed through the acquisition retries.

## Commands

Run from the repository root. The runner reuses the existing container with 1.5 CPU cores, a 2 GiB memory and memory-plus-swap ceiling, and one numerical thread. Science inputs are read-only. SQLite uses the project-owned external workspace under `tmp/roman-lmc-17det`. The preflight, qualification selector, photometry, and report stages run offline.

```sh
run=$(date -u +%Y%m%dT%H%M%SZ)
bash scripts/run_roman_lmc_17det.sh preflight "$run"
bash scripts/run_roman_lmc_17det.sh verify-preflight "$run"
bash scripts/run_roman_lmc_17det.sh pilot "$run" WFI10
```

The pilot runs `qual-acquire`, `qual-plan`, `det-acquire`, and `det-analyze` in order. The full qualification image and search headers stay in the current detector's staging directory. The offline selector seals the footprint before search stamp acquisition. The pilot stops on failed verification, an exceeded storage cap, or zero covered 1% native-pixel recoveries. `sweep-remaining` requires a verified WFI10 summary and successful staging purge. Keep the independent confirmation set unopened until all discovery candidates are sealed.

Run the following stages only after the pilot passes.

```sh
bash scripts/run_roman_lmc_17det.sh sweep-remaining "$run"
bash scripts/run_roman_lmc_17det.sh confirm-acquire "$run"
bash scripts/run_roman_lmc_17det.sh confirm-analyze "$run"
bash scripts/run_roman_lmc_17det.sh catalogs-and-q "$run"
bash scripts/run_roman_lmc_17det.sh verify "$run"
```

`confirm-acquire` opens the sealed confirmation sets. `catalogs-and-q` runs the catalog and Dataset Q fetch in one networked container and fits the already acquired Dataset Q stamps in a separate offline container. `verify` checks the stage report, full run ledger, archive digests, visit separation, and cleanup from disk. The preflight certificate uses its own manifest and ledger snapshot so network stages cannot change it.

## Resume after the workspace disconnect

After `/Volumes/pics` remounted on December 11, the original run ledger passed `PRAGMA integrity_check`. The last batch entry had 400 packs. Reading the per-visit receipts and rehashing the saved files verified 404 packs, each tied to the sealed visit, S3 object path, object extent, and ETag. The original SQLite ledger records the interruption and the read-back. The 34 outstanding packs retain the original visit IDs and cohort selection.

Docker's image store was empty after the interruption. The authorized ARM64 rebuild uses the archived build context at `tmp/roman-visit-precision/docker-context-visit-audit.tar`, which matches the repository Dockerfile and package lock. Offline preflight run `20261211T162504Z` passed the native-pixel parity, row-order, and synchronized null checks. The rebuilt image has a new digest. The runner checks that the replacement reproduces the original preflight science results before it accepts the replacement for the original run.

The first offline replay stopped at the explicit subtraction check because it wrote the injected pixels back to Float32. Repeating the subtraction in the aperture operator's Float64 precision reduced the maximum response error to \(4.02\times10^{-14}\) across 440 checks. The rounded sample exceeded the existing \(10^{-7}\) tolerance in 396 checks. SQLite records both measurements. The fix leaves the 1% amplitude, masks, error weights, scorer, and parity tolerance unchanged.

The 30 scored WFI10 stars produced 120,931 covered trials out of 142,080 scheduled trials. The frozen blind search recovered 558 injections, or 0.46% of covered trials and 0.39% of all trials. Supplying the exact ephemeris recovered 48,244 covered trials, or 39.9%. One unmodified alert was routed to periodic-variable review. Zero of 30 unmodified stars gave a vetted transit alert. The engineering pilot requires positive recovery, while the transit release criterion remains 80% held-out recovery.

WFI10 passed the pilot gate. The resumed acquisition completed all 438 packs. The ledger records 912 verified archive files, 533.4 MiB of staging before cleanup, and zero staged bytes after cleanup. The offline analysis peaked at 226 MiB of working-set memory and 1.00 CPU core under the original limits.

The independent verifier checked 922 files across the pilot archive and returned `ok` for the archived SQLite ledger. The remaining 16-detector sweep then began with WFI01 qualification. Its live output is in `tmp/roman-lmc-17det/20261211T134603Z/sweep-remaining.log` and its checkpoints use the same `progress.sqlite3`.

WFI01's first offline qualification stopped on a source that failed the aperture response cut. The selector now records source-level aperture quality failures in the `qualification_catalog` event and continues with the remaining sources. Nine of the preferred covered PSF standards remained after excluding the locked science targets. The selector chose three additional isolated, clean PSF standards using only the qualification image and search WCS headers. The recorded WFI01 cohort contains 30 primary targets, 10 reserves, and two disjoint groups of six PSF stars. The resumed stage reused the verified qualification exposure and all 438 WCS headers. The science targets, aperture response cut, brightness and crowding cuts, search grid, and physical vetoes stayed fixed.

All 438 WFI01 search packs verified before offline extraction found the same aperture response failure on a visit. The detector wrapper now records an unusable target measurement when the existing aperture operator finds insufficient response or a singular local fit. Every acquired visit remains in the light-curve grid with its quality reason. Each scored source still needs 250 usable visits and no saturation. Nonfinite measurements, checksum failures, and pixel-subtraction parity failures still abort. All seven frozen WFI09 source SHA-256 fingerprints match the archived freeze.

WFI01 completed with 13,847 usable target measurements and 48 operator rejections. All 438 explicit native-pixel checks passed, with a maximum relative error of \(4.20\times10^{-14}\). Across 30 scored stars, the blind search recovered 0 of 120,705 covered injections, or 0 of 142,080 scheduled trials. The exact-ephemeris check recovered 136 covered trials (0.113%). There were no raw alerts, vetted transit alerts, or periodic-variable flags. Median empirical point-to-point scatter was 13.2%, compared with a 0.36% median formal error on the qualification image. The archive verified 912 files and staging returned to zero bytes before WFI02 started.

The first WFI02 acquisition stopped when Docker could not reopen a WCS header after its write on the external bind mount. The checkpoint audit verified 336 complete header and receipt pairs and preserved two unreceipted headers separately. The resumed stage fetched the 102 outstanding headers. Acquisition now allows more time for a newly renamed file to become visible. A changed checksum or missing receipt still fails checkpoint verification.

WFI02's 30 scored stars recovered 3 of 121,138 covered 1% injections (0.0025%), or 3 of 142,080 scheduled trials. With the exact ephemeris, it recovered 10,914 covered trials (9.01%). Source 47707 raised one raw alert and was routed to periodic-variable review by the harmonic veto. No vetted transit alerts remained. All 463 explicit pixel checks passed, the archive verified 912 files, and staging cleared before WFI03 started.

WFI03 resumed after the host reboot and recovered five more WCS headers. The current checkpoint holds the verified qualification image and 382 of 438 search headers. Docker returned an I/O error while writing a receipt. Host writes passed, but Docker write, rename, and read-back probes failed on the external bind mount through both file-sharing backends and with an explicit workspace share. The original Docker configuration was restored, and SQLite passed its integrity check. The incomplete files are in the run's `checkpoint-quarantine/` directory. Resume `qual-acquire` on WFI03 once the staging path passes a Docker write and read-back check.

The historical WFI10 resume used these commands.

```sh
export ROMAN_17DET_IMAGE=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
export ROMAN_17DET_REVALIDATION=20261211T162504Z
run=20261211T134603Z
bash scripts/run_roman_lmc_17det.sh verify-preflight "$run"
bash scripts/run_roman_lmc_17det.sh det-acquire "$run" WFI10
bash scripts/run_roman_lmc_17det.sh det-analyze "$run" WFI10
bash scripts/run_roman_lmc_17det.sh report "$run"
bash scripts/run_roman_lmc_17det.sh verify "$run"
```

## APFS staging for the resumed sweep

The 24 GiB sparse APFS image is stored at `tmp/roman-lmc-17det/wfi-sweep-apfs.sparsebundle` on `/Volumes/pics`. macOS mounts it at `/Volumes/RomanSweep`. A container using the certified image passed 72 write, sync, rename, and read-back checks and 12 SQLite transactions on this volume. The launcher uses the same Docker limits and keeps the science inputs read-only. The original exFAT run and archive are the preserved snapshots from before the move.

On a remount, attach the image first. Check which stage can resume before using `--execute`.

```sh
hdiutil attach -nobrowse -noautoopen "$PWD/tmp/roman-lmc-17det/wfi-sweep-apfs.sparsebundle"
export ROMAN_17DET_STORAGE_ROOT=/Volumes/RomanSweep
run=20261211T134603Z
python3 "tmp/roman-lmc-17det/$run/sweep-resume.py"
python3 "tmp/roman-lmc-17det/$run/sweep-resume.py" --execute
```

The live SQLite ledger and `detector-progress.csv` are in `/Volumes/RomanSweep/work/20261211T134603Z/`. Verified archives are in `/Volumes/RomanSweep/archives/20261211T134603Z/`. The launcher checks for a volume marker before it opens an alternate staging path.

macOS detached the APFS volume during WFI03 stamp acquisition. After reattaching it, the SQLite ledger passed its integrity check and 352 packs matched their checksums and sealed archive identities. The resumed stage reused those packs and acquired the remaining 86. All 428 explicit native-pixel checks passed with a maximum relative error of \(3.31\times10^{-14}\). Detector staging returned to zero bytes after archive verification.

## Three-detector development results

The user capped this run at WFI03. The run marker blocks WFI04 acquisition before any download. The table counts unmodified alerts separately from injection recoveries. WFI10 remains a separate engineering pilot.

| Detector | Scored stars | Covered 1% injections recovered | Median visit-to-visit scatter | Raw alerts | Vetted transit alerts | Periodic review flags |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| WFI01 | 30 | 0 / 120,705 | 13.24% | 0 | 0 | 0 |
| WFI02 | 30 | 3 / 121,138 | 2.62% | 1 | 0 | 1 |
| WFI03 | 30 | 0 / 120,617 | 9.00% | 0 | 0 | 0 |

The development fields recovered 3 of 362,460 covered injections. The 90 unmodified stars produced one raw alert. WFI02 source 47707 was routed to periodic-variable review and remains unconfirmed. These fields now serve as development data for diagnosing detector-to-detector photometry differences. The release gates still require a separate validation cohort.

The offline verifier checked 3,658 archived files and passed SQLite integrity and the staging cleanup check. The archive contains the three development detectors and the WFI10 pilot. SQLite contains no WFI04 runs.
