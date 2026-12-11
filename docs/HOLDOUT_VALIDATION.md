# Independent visit test for Roman source 1272

9 December 2026

**Result.** Source 1272 varied on the 12 previously unused visits. The model assigning the variability to 1272 best predicted held-out detector pixels in both blocks. Neighbor 1252 still failed the production residual cut, so the blend remains flagged for follow-up.

## Visit selection

The experiment uses six previously unused WFI09/F146 exposures from each of the two LMC observing blocks. It divides each block into six equal time intervals and chooses the unused visit farthest in time from any of the original 33 visits within each interval. Ties prefer the interval midpoint. The 12 IDs were saved before downloading and selected solely from the visit list and original manifest. Each calibrated ASDF was checked for its detector, filter, visit, image shape, and SHA-256. The new manifest and files live under `data/lmc-holdout/`. [STScI Dataset M visit list](https://roman-docs.stsci.edu/files/278176851/278176858/1/1796739026355/visits_M.csv)

| Block | Visit IDs | Distance to the closest archived visit |
| --- | --- | --- |
| 1 | `0101801003001001009`, `0101801003001001042`, `0101801003001001087`, `0101801003001001116`, `0101801003001001147`, `0101801003001001206` | 15.3–17.4 min |
| 2 | `0101802001001001026`, `0101802001001001197`, `0101802001001002039`, `0101802001001002133`, `0101802001001003050`, `0101802001001003146` | 47.0–65.3 min |

The downloads total 2.31 GiB. Five visits succeeded on a second transfer attempt. The manifest SHA-256 is `ab142df0d3ed91de8cf3f847adbe4e1115764758136caddcfa06d923f9066117`.

## Test and acceptance

The fitter uses the archived 512 × 512 reference patch, source and neighbor catalog, and one pooled ePSF per block. It rebuilds the ePSFs from the same archived visits and trains on none of the 12 new images. It fits native pixels jointly and derives each visit's relative throughput from previously selected isolated controls. The constancy test uses the archived clean-core and reduced chi-squared below 15 criteria. It uses separate means in each block, propagates neighbor and background covariance through the flux errors, and adds the larger of the archived and new control scatter floors. This is a targeted test on one previously selected source. An uncorrected constancy p below 0.01 provides evidence on the unused visits under the assumed error model. The empirical reference compares similarly bright blends on the same usable dates.

The local 1272/1252 fit also compares constant, 1272-only, 1252-only and both-variable models on five detector-pixel folds per exposure. A model's lower error indicates better prediction of unused pixels. The two tests address different questions. The light curve tests constancy on independent dates. The pixel folds help attribute the variability within the blend, with attribution limited by the neighbor's fit quality.

## Results on the unused visits

| Source 1272 | Quality-passing visits | Within-block peak-to-peak flux relative to mean | Constancy chi-squared | Degrees of freedom | Nominal p |
| --- | ---: | ---: | ---: | ---: | ---: |
| Block 1 | 6/6 | 33.2% | 27.29 | 5 | 5.00 × 10⁻⁵ |
| Block 2 | 6/6 | 26.3% | 23.02 | 5 | 3.35 × 10⁻⁴ |
| Both blocks, separate means | 12/12 | — | 50.31 | 10 | 2.34 × 10⁻⁷ |

The targeted result comes from the joint deviations across visits. The largest individual deviations were 2.95σ and 2.81σ in blocks 1 and 2, respectively. The original survey screen's two-excursion requirement is separate from this targeted constancy test. None of 20 comparably bright blended stars with valid data on the same dates had a statistic this large. Twenty controls give a coarse empirical tail estimate of 1/21 with the add-one correction. The nominal chi-squared probability relies on the adopted noise model. The fit retained the archived error floors of 4.40% and 2.00%, which exceeded the new measured floors in both blocks.

| Blend hypothesis | Held-out weighted mean squared error, block 1 | Block 2 |
| --- | ---: | ---: |
| Both constant within their blocks | 11.443 | 10.848 |
| Only 1272 varies | **10.511** | **10.590** |
| Only 1252 varies | 12.493 | 11.412 |
| Both vary | 11.549 | 11.165 |

Allowing only 1272 to vary reduced prediction error by 8.1% and 2.4% compared with both stars constant within their blocks. Source 1272 passed the pooled production fit-quality cut in every new visit. Neighbor 1252 had clear core DQ in all 12 visits, but its reduced chi-squared ranged from 16.20 to 22.32, above the cutoff of 15. The unused data reproduce the variability and favor localization to 1272. The remaining residuals and neighbor quality leave the astrophysical classification open.

## Reproduction

Use the [capped Docker commands](PROJECT_GUIDE.md#test-source-1272-on-unused-visits). Download and analysis share `outputs/lmc-holdout/progress.sqlite3`. The analysis container reads the data and original photometry with read-only mounts and no networking. It verifies all 12 checksums before fitting. The original 33-visit data and results stay in their original directories.

SQLite recorded 12 verified downloads and 12 successful offline joint fits and passed its integrity check. The fit produced 24 pair measurements and 240 held-out score records. Peak CPU usage was 1.01 cores in the downloader and 1.00 core in the fit. Peak working memory was 504 MiB and 404 MiB, respectively. The fit approached the 2 GiB limit including reclaimable cache.

```sh
sqlite3 -header -column outputs/lmc-holdout/progress.sqlite3 \
  'PRAGMA integrity_check; SELECT id, job, status, started_at, finished_at FROM runs ORDER BY id;'
sqlite3 -header -column outputs/lmc-holdout/progress.sqlite3 \
  'SELECT run_id, stage, status, count(*) FROM events GROUP BY run_id, stage, status;'
```
