# M13 versus the two LMC patches

9 December 2026

**Result.** The pooled PSF recipe transferred poorly to this M13 epoch. The median held-out pixel error was almost ten times higher than in the two LMC controls. The M13 patch supplied zero quality-passing blended light curves and zero correctly detected injections. This is a measurement-performance result for the selected images and does not measure the relative abundance of variable stars.

## Data and comparison design

This test uses 12 calibrated F146 exposures on Roman WFI14 from the single November 4–5, 2026 M13 epoch, CAR-912.2, MAST program 1055. It samples the undithered sequence across eight visits and excludes the first two exposures of each visit from selection. A detector-footprint check located the M13 catalog center within WFI14. The download records exposure time and identity from the ASDF metadata and verifies each file by SHA-256. [STScI commissioning dataset L](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/high-cadence-time-series-datasets) · [SIMBAD M13 position](https://simbad.harvard.edu/simbad/sim-id?Ident=M13)

The 12 files total 2.32 GiB. Their effective exposure time is 66.41188 seconds each and the first-to-last span is 16.63 hours. The M13 data manifest SHA-256 is `d8d97899437a3e436a6ea5fc0eadb29b9e79d661541808bcdd351ce3f2616539`.

To compare equal sample sizes and one epoch per field, the two earlier LMC patches are remeasured on 12 already downloaded WFI09 visits from their November block. The LMC sequence is ordered and selected to minimize squared elapsed-time differences from the M13 sequence. The comparison retains the actual exposure times in all synthetic light curves. The earlier 45-visit benchmark has different coverage rules and serves as historical context.

The first exposures are aligned at zero elapsed time. The maximum absolute timing mismatch is 22.8 minutes. No additional LMC data were downloaded.

The M13 benchmark patch is 512 × 512 pixels. It is chosen among geometrically offset regions around the cluster using only detections in a single reference image. Selection favors a reference source count close to the two LMC patches and enough isolated stars for PSF training. A single pooled ePSF is built for M13 from four evenly spaced selected exposures, while the LMC patches both use the existing pooled WFI09 model from their second block. The M13 epoch occurred during a thermal excursion that degraded focus. Detector, telescope state, and stellar population all differ between the two fields. [STScI commissioning caveats](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/high-cadence-time-series-datasets)

The fit uses native pixels, the same overlapping scene and background model in each field, and the same per-measurement cut of reduced chi-squared below 15 with a clean core. A blended star has a reference neighbor within nine pixels. At least six of 12 usable measurements are required for the light-curve coverage cut. Pairs are matched across all three fields by component brightness and separation. The residual comparison withholds five interleaved pixel folds per exposure and uses only slots with measurable cores in all three fields. Synthetic injections use the previous 10%, 20%, and 30% amplitude grid for 3.5-hour pulsations and eclipses and 0.65-hour flares. The temporal screen uses one block mean, at least six usable measurements, the same detection threshold in all fields, and the largest field scatter floor for all three.

The initial fit could not calibrate M13 with the PSF-based isolation and residual cuts. The rerun calibrates all three fields with the same 4.5-pixel-radius apertures on isolated stars, using a 6–9 pixel local sky annulus. It retains the original pooled-PSF quality cut for the target measurements. Photutils also reported biased subpixel sampling in the M13 ePSF training. The rerun logs those messages in SQLite. The benchmark describes performance of the pooled recipe in these observations, including that limitation.

## Results on equal-size samples

The M13 patch is centered near ICRS RA 250.447814°, Dec +36.431773°, about 1,200 detector pixels from the cluster center. It has 1,148 detected sources. The two LMC patches have 1,990 and 2,188. Twenty-four blend configurations were matched across all three fields, four in each separation and brightness-ratio bin. Two hundred seventy of 288 matched pair-slots had measurable cores in all fields.

| Metric | Original LMC patch | Second LMC patch | M13 |
| --- | ---: | ---: | ---: |
| Median held-out weighted pixel error | 24.27 | 22.52 | 222.73 |
| Blended star-visits below the residual cutoff with clean cores | 7,272/21,252 (34.2%) | 11,176/24,168 (46.2%) | 0/9,912 (0%) |
| Blended stars with at least six usable visits | 636/1,771 (35.9%) | 983/2,014 (48.8%) | 0/826 (0%) |
| Correct component recovered, all 3,456 injections per field | 458 (13.3%) | 619 (17.9%) | 0 (0%) |
| Amplitude recovered within 20%, all trials | 2,214 | 2,386 | 0 |

The same aperture calibration used 148, 131 and 201 comparison stars, respectively. M13 had at least 108 aperture controls available in every exposure. The field scatter floors were 3.43%, 2.94%, and 2.00%. The injection screen used the same conservative 3.43% floor in all three fields.

At 30% amplitude, the original and second LMC patches recovered 195 and 248 of 384 pulsations, and 101 and 122 of 384 eclipses. Neither LMC patch nor M13 recovered a flare under the two-excursion screen. Only 63 trials from one matched configuration sampled the injected signal in all three fields. No matched configuration had two usable and quiet components in all three, so a conditional three-field recovery comparison remains unavailable. The all-trial results measure practical recovery including fit-quality losses.

## Reproduction and logs

Use the [Docker commands](PROJECT_GUIDE.md#compare-m13-with-the-lmc-controls). Both jobs are capped at 1.5 CPU cores and 2 GiB memory, with swap disabled. The analysis uses a read-only input mount and runs offline. The real-stage SQLite database is `outputs/m13-comparison/progress.sqlite3`. The simulations keep separate databases under `data/simulation/m13-comparison/`.

Download run 2 verified all 12 files from the fresh mount after the first run could not reopen the newly published files. Analysis run 4 logged all 12 comparison slots, three field calibrations, and all three simulation jobs. All four SQLite databases passed integrity checks. The offline analysis peaked at 1.00 CPU core and 501 MiB working memory. The 10,368 simulated trials are separate from the real measurements.
