# Denser M13 archive coverage

9 December 2026

The earlier transit benchmark subsampled 12 exposures across the November 4–5 Roman M13 commissioning epoch. The November F146 time series includes eight F146 × 91 visits, nominally 728 exposures. The previous selection avoided the first two exposures of each visit. STScI lists 66-second exposures in both M13 epochs and degraded focus during the November thermal recovery. [STScI Dataset L](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/high-cadence-time-series-datasets#dataset-l--m13-time-series)

The cadence probe selects every seventh exposure from 0004 through 0081 in WFI14/F146 visit `0105502001001012001`. It verifies the observation metadata, file checksum, and full footprint of the original outer M13 patch at reference pixels `(3104, 224)`. The original manifest and ASDF products are read-only. The new single-visit sample addresses sampling on transit timescales. Exposure duration and telescope focus still bound the per-frame precision.

Use the [Docker commands](PROJECT_GUIDE.md#verify-denser-m13-archive-coverage). Probe products are in `data/m13-cadence-probe/`. The verified inventory and SQLite events are under `outputs/m13-cadence-probe/`.

## Verified probe

After the internal disk was freed, the downloader reused the two cached files and obtained the ten remaining files. The first resumed pass encountered intermittent file visibility on the external Docker mount. A fresh container verified the cached transfers and downloaded only the two files still missing. The final archive run verified all 12 checksums and the full outer patch in every image.

The 12 Level 2 products total 2.32 GiB and span 105.31 minutes at a median 9.57-minute cadence. The original 12-exposure manifest is unchanged. Scratch downloads and live SQLite writes were staged under `tmp/m13-cadence-resume/` in the project workspace.

## Paired 1% transit rerun

The offline analysis added the 12 probe frames to the original 12 and kept the same 60 targets and 7,200 injections per comparison. It trained the local focus-aware PSF on the combined frames with the test stars excluded. The paired control used only the original timestamps, with fluxes extracted from that same fit and the same exposure masks and noise floor. Its counts can differ from the earlier independently trained 12-exposure benchmark.

| Metric | Original 12 timestamps | All 24 timestamps |
| --- | ---: | ---: |
| Trials with adequate usable coverage | 1,620 / 7,200 (22.5%) | 1,908 / 7,200 (26.5%) |
| Blind recoveries | 0 / 1,620 | 0 / 1,908 |
| Recoveries with exact transit timing | 0 / 1,620 | 0 / 1,908 |
| False alerts on searched unmodified controls | 0 / 19 | 0 / 20 |
| Median signal-to-noise gain from the injected dip at the true timing | 0.225 | 0.271 |

Adding the probe made a net 288 more trials evaluable. The extra samples improved coverage and gave a small sensitivity gain at fixed timing. No 1% dips crossed either detection threshold. The control sample is small and the trial phases reuse the same stars and visits.

The first offline attempt reached the photometry stage but used a 12-entry focus table. The retry used the local focus estimates for all 24 exposures. The direct native-image refit agreed with the cached injected-pixel calculation to within 2.9e-13 flux units. The successful run used 1.00 CPU core and 447 MiB peak working memory under the same 1.5 CPU and 2 GiB container limits. Both archive and transit SQLite integrity checks returned `ok`. Trial outputs are under `data/simulation/m13-transits-denser/`.
