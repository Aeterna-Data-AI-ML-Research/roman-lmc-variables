# Roman LMC repeat novelty audit

10 December 2026

The audit retains the original 11 phase-free repeat flags and zero period confirmations. Four development sources share a strong discovery trend, so the flags do not establish 11 independent discoveries. The direct catalog cones found no previously cataloged variable within 2 arcseconds, and zero of 330 matched controls passed the frozen confirmation gate. The detector origin of the shared trend remains unresolved.

## Development and holdout comparison

The applicable denominators are 28 reviewed development leads, 17 holdout leads, and 13 fresh-field leads. The repeat counts are 8, 1, and 2 respectively. The two-sided Fisher comparison between the first two patches gives `p = 0.122`. It describes the selected leads, and the shared trends limit its interpretation as a test of equal field rates.

- Development sources **959, 3428, 3712, and 6804** form a four-source group. All six discovery pairs among them have Pearson `r = 0.886–0.967` on 78–80 shared visits. Sources 3428 and 3712 share two of their three highest discovery epochs. Sources 3712 and 6804 share two of their three lowest discovery epochs. The top three discovery maxima and minima coincide for at most two of the eight stars at any one epoch. The stronger evidence is the broad shared light-curve shape.
- On the disjoint archive visits the median absolute pairwise correlation falls from **0.492 to 0.168**. The strongest remaining pair, 3428 and 3712, has **`r = 0.694` on 20 visits**. Four of the eight development sources reach bottom-three flux on visit `0101802001001001001`, and at most three share a top-three independent epoch. This is evidence of dependence that the per-source repeat test does not address.
- First-differencing adjacent discovery samples reduces the maximum absolute correlation to 0.384 and the median to 0.122. The eight-source median trend has `r = 0.056` against the median of 240 matched development controls and `r = −0.071` against the applied differential calibration factor. This points to a slow component concentrated in the selected leads. Zero of 1,000 groups drawn from those matched controls showed as many pairs with `|r| ≥ 0.8`. The selected controls had been screened for discovery alerts, so this is a descriptive comparison. The current tests do not identify the component's origin.
- The eight detector positions span **674 × 870 pixels**, with a median pair distance of **503 pixels**. In 1,000 matched-position draws, 35.7% are at least as compact. A 16-pixel stripe contains at most one repeat in detector x or two in detector y. The detector DQ persistence bit was absent in all usable discovery footprints for the 11 repeats. There were zero adjacent bright-footprint overlaps in 63 checkable discovery extrema. The proxy checks the immediately preceding cached visit within 30 minutes and leaves earlier illumination history unresolved.
- Across the development discovery run, a per-visit spatial plane fitted to the native core-to-wing flux ratio of 25 unsaturated reference stars gave `|r| ≤ 0.159` with the eight target curves. The registered x and y pointing traces gave `|r| ≤ 0.143`. These checks found no strong linear coupling to the measured pointing or PSF shape proxies. They do not measure the complete time-dependent PSF or persistence history.

Keep the four correlated development sources in a correlated-signal review group until their attribution is resolved. The other seven retain their phase-free evidence as candidate-level results. The audit does not establish intrinsic variability or novelty for any individual source.

## Live 2-arcsecond catalog cones

All 11 ICRS positions were queried directly online. The 176 source-by-catalog checks completed, including 11 successful queries through AAVSO's own VSX endpoint after switching hosts. The returned positions were used as catalog reference coordinates, without Gaia epoch propagation. The response files retain the query and payload for audit.

| Service | Matches within 2 arcseconds |
| --- | --- |
| OGLE Collection of Variable Stars and eight published OGLE-III LMC tables | Zero |
| Gaia DR3 `vari_summary` | Zero |
| AAVSO VSX direct and VizieR mirror | Zero |
| ASAS-SN published variable-star catalog | Zero |
| SIMBAD Harvard TAP mirror | Zero |
| Gaia DR3 `gaia_source` | 18 rows around 10 leads. The closest associations are 7751 at 0.018 arcseconds and 9235 at 0.023 arcseconds. |
| VISTA VMC DR6 `YJKs` | 10 rows around nine leads. The per-band magnitudes and flags are in the response payloads. |

Gaia source matches and VISTA colors provide positional counterparts or neighboring-source context. The narrow cones and catalog selection functions leave unresolved blends and uncataloged variables possible. [OGLE collection](https://ogledb.astrouw.edu.pl/~ogle/OCVS/index.php) · [Gaia DR3 variability tables](https://gea.esac.esa.int/archive/documentation/GDR3/Data_analysis/chap_cu7var/sec_cu7var_intro/ssec_cu7var_dataproducts.html) · [AAVSO VSX](https://vsx.aavso.org/) · [VISTA VMC DR6](https://vizier.cfa.harvard.edu/viz-bin/VizieR-3?-source=II%2F375) · [ASAS-SN catalog](https://vizier.cfa.harvard.edu/viz-bin/VizieR-3?-source=II%2F366) · [SIMBAD TAP mirrors](https://simbad.cds.unistra.fr/)

## Empirical matched controls

Selected 30 unmodified stars per repeat from the predefined discovery control population, matching log brightness and log crowding in the same patch. Controls had zero discovery alerts in either ranking, lay outside the lead and reference neighborhoods, and were separated from one another by more than nine detector pixels. Brightness ratios ranged from 0.75 to 1.31. The blocks used the same reference-star ensemble and data-quality and aperture rules as confirmation.

| Patch | Evaluable controls | Excess-statistic passes | Full gate passes |
| --- | ---: | ---: | ---: |
| WFI09 development | 240 | 0 | 0 |
| WFI09 holdout | 30 | 0 | 0 |
| WFI09 fresh | 60 | 0 | 0 |
| Total | 330 | 0 | 0 |

All controls had 13–23 usable visits. The frozen gate would apply the independent and discovery difference checks after an excess-statistic pass. Zero controls reached that step. The observed false-alert rate is **0/330** with a one-sided 95% exact binomial upper bound of **0.904%** under independent trials. That bound is for these screened controls. Their shared visits and calibration limit the independence assumption, and controls screened for discovery alerts do not estimate the false-discovery fraction among the 11 selected repeats.

The median target reduced chi-square among controls was 0.094 in development, 0.290 in holdout, and 0.062 in fresh. These small values help explain why the analytic p-values were conservative for the stable comparison sample.

## Period and amplitude interpretation

The measured 10th–90th percentile independent flux ranges are **12.5–47.6%** of each source's median. These are observed ranges that include measurement scatter and any shared trend. A 7.62% per-visit error yields an ideal white-noise sinusoidal amplitude error of **0.52 percentage points** at 438 visits. The archived forecast with the actual window and search penalty found that no projected lead reached 80% power at either 1% or 2% semi-amplitude. This audit retrieved no new exposures. A future 1–2% tier should start with bright, isolated stars at or below 1.0% measured per-visit error, then validate that tier with held-out data. The best matched control in this audit had 2.68% median per-visit error.

Fresh source 2986 remains the strongest period lead. Its lobe-corrected `p = 0.000763` missed the predeclared `0.000424` cutoff. The 11 phase-free repeats were selected on the same independent light curves, so using `0.05/11` now would be a retrospective threshold. A fresh period test may predeclare 2986 and its frequency window before measuring the new data.

All 11 independent curves span 21.21 hours in clock time while their longest run with gaps of at most five minutes spans only **7.7 minutes**. The period fitter used separate phases per observing block wherever both blocks had valid data. In this run, only the late block calibrated, so the fit used one intercept and one sine/cosine pair. The discovery period range and the independently sampled spectral window limit the result for longer-period stars and nonsinusoidal eclipses.

## Reproduction and evidence

```bash
bash scripts/run_roman_lmc_discovery.sh audit controls
bash scripts/run_roman_lmc_discovery.sh audit geometry
bash scripts/run_roman_lmc_discovery.sh audit catalogs
bash scripts/run_roman_lmc_discovery.sh audit archive
sqlite3 -readonly outputs/roman-lmc-discovery/repeat-audit/progress.sqlite3 'PRAGMA integrity_check;'
```

Photometry and detector checks ran in the existing Docker image with 1.5 CPU cores, 2 GiB of memory and memory-plus-swap, and one numerical thread. Only the catalog stage used networking. Controls peaked at about 827 MiB working memory and 1.00 CPU core. The archive contains the SQLite ledger, correlation matrices and overlap tables, detector map, matched-control results, and original cone response payloads under `outputs/roman-lmc-discovery/repeat-audit/`.
