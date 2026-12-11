# WFI09 pixel-phase experiment and six-lead follow-up

11 December 2026

The work separates improvements to the transit search from follow-up of known alerts. The experiment uses 300 prior WFI09 stars for development. All extraction and search tests use the pinned Docker image with 1.5 CPU cores, 2 GiB RAM and RAM-plus-swap, and one numerical thread. Network access is reserved for catalog queries and science-range retrieval. Stages are logged to SQLite.

## Protected phase experiment

The candidate correction uses a two-dimensional Fourier basis on the WCS fractional detector position. The common-mode variant adds two robust ensemble vectors trained on stars outside the scored development stripe. It projects the light curve and transit templates consistently to nominate a winner, then fits nuisance coefficients only outside that winner's transit windows. Baselines, recovery rules, and physical vetoes are held fixed. The comparison keeps the existing 4.249188 blind threshold to isolate the effect of the correction at the locked operating point.

| Development extraction and search | Covered 1% recovery | Vetted alerts |
| --- | ---: | ---: |
| WCS aperture and previous vetting | 48,177 / 78,562 (61.3%) | 4 / 300 |
| Protected 2D phase only | 44,422 / 78,562 (56.5%) | 5 / 300 |
| Protected 2D phase plus two common vectors | 44,373 / 78,562 (56.5%) | 4 / 300 |
| Second-harmonic phase plus two common vectors | 44,014 / 78,562 (56.0%) | 5 / 300 |

Phase plus two common vectors was the correction that met the development alert constraint. The locked 76-star reserve comparison used alternate PSF images injected into native stamps through each fixed aperture operator. These 76 stars were already used in the earlier WCS validation. Their native-pixel trials are new. An explicit pixel subtraction reproduced the cached linear response in 106 spot checks. Median depth response was 0.982.

| Native-pixel reserve comparison | Covered 1% recovery | All 1% trials | Vetted alerts |
| --- | ---: | ---: | ---: |
| WCS aperture and previous vetting | 11,948 / 19,999 (59.7%) | 11,948 / 24,320 (49.1%) | 1 / 76 |
| Frozen phase plus common vectors | 10,964 / 19,999 (54.8%) | 10,964 / 24,320 (45.1%) | 0 / 76 |

The correction did not reach 80%. The genuinely new cohort used 24 stars from 114 geometrically eligible, unused stars at the 0.8% discovery-error ceiling. They occupy a narrow strip at detector rows 296–465 and were selected without opening their time-series pixels. Both arms used the same 436 verified exposures. The archive denied access to two planned products after retries. This sample is independent of the original holdout stars and shares their observing sequence.

| New 24-star native-pixel holdout | Covered 1% recovery | All 1% trials | Vetted alerts |
| --- | ---: | ---: | ---: |
| WCS aperture and previous vetting | 2,066 / 6,242 (33.1%) | 2,066 / 7,680 (26.9%) | 0 / 24 |
| Frozen phase plus common vectors | 2,048 / 6,242 (32.8%) | 2,048 / 7,680 (26.7%) | 0 / 24 |

Each method raised one raw alert before vetting. The corrected arm's zero vetted alerts imply a one-sided 95% upper bound of 11.7% under independent stars. Forty-one explicit pixel subtractions reproduced the fresh sample's fixed-operator response to numerical precision. Median depth response was 0.982. The 80% sensitivity and below-1% alert requirements remain open, and the existing footprint has too few eligible new stars for a 350-star release sample.

On the reserve sample, recovery fell from 54.6% to 46.4% in the 30 development-registration stars and from 70.7% to 67.6% in the 41 fresh-registration stars. The five holdout-registration stars had zero recoveries under both methods. These are fixed-cohort strata of the same native-pixel replay.

## Six leads

The current full OGLE-IV LMC eclipsing table contained 63,252 rows. It and the all-class OCVS cone queries returned no counterparts within two arcseconds for 243430, 205451, 193737, 212287, 184508, or 180283. MACHO and EROS-2 variable tables also returned no matches. Gaia DR3 and VISTA VMC entries are retained with separations and measurement errors. The closest Gaia entries for 193737 and 180283 are 1.18 and 0.94 arcseconds away. Their astrometry cannot securely be assigned to the Roman sources. Source 184508 has a 0.023-arcsecond Gaia counterpart with missing parallax, proper motion, and RUWE. [OGLE LMC eclipsing catalog](https://www.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/ecl/) · [OCVS VO tables](https://skvo.science.upjs.sk/ogle/q/sdl/info)

The phase-decorrelated WFI09 box score for 193737 fell from 4.33 to 2.71. The other five signals retained comparable scores on the existing visits. These are measurements at preselected periods and serve as a stability test. The independent repeat search uses a declared frequency lobe and tests its maximum score against 512 sign flips of 30-minute groups. The null retains short correlated structure within a group.

Dataset M has 216 unused Nov 17 visits and 141 unused late-block visits relative to the 438-visit search. Four leads have nominal early coverage on WFI08. The other two are outside the nominal early footprints. All six have nominal late coverage on WFI09 and candidate products in the eight Dataset Q filters. Actual coverage is checked using each calibrated ASDF header before reading science bytes.

All 357 Dataset M products verified. The exact early WFI08 cutouts cover 193737, 212287, and 180283 in all 216 visits. The calibrated WFI08 footprint places 184508 beyond its edge, and cached early WFI09 full images also place it outside. The 141 late WFI09 cutouts cover all six leads. Eight initial Q products and 16 alternate dither products verified. Four F146 source cores and one F106 source core still had flagged pixels after the targeted dither retries.

The independent apertures yielded 1,049 usable measurements. The repeat test used a Bonferroni cutoff of 0.05/12 and required at least 1.5 cycles across the test block. The reported sign-flip probabilities are conditional on the chosen frequency lobe and residual correlation within 30-minute groups.

| Source | Usable early / late visits | Best late period | Late repeat probability | Disposition |
| --- | ---: | ---: | ---: | --- |
| 212287 | 62 / 113 | 10.08 h | 0.00195 | Repeating smooth periodic variable candidate |
| 184508 | 0 / 133 | 2.71 h | 0.00390 | Repeating short-period variable candidate |
| 243430 | 0 / 117 | 3.89 h | 0.04094 | Unconfirmed |
| 205451 | 0 / 109 | 3.73 h | 0.16764 | Unconfirmed |
| 193737 | 106 / 138 | 2.83 h | 0.36257 | Phase-sensitive alert, no independent repeat |
| 180283 | 136 / 135 | 3.29 h | 0.06628 | Earlier binary-like morphology remains unconfirmed |

The early result for 212287 showed structured variability but spanned 0.63 of its discovery period, so it did not qualify as a period repeat. The two supported late-block candidates have no secure subtype. A positive repeat in previously unused visits adds evidence for variability while common detector and cadence effects still limit inference.

Neighbor-subtracted Dataset Q apertures yielded 27 measurements, 16 upper limits, and five cases requiring review across 48 source-band pairs. Source 193737 has seven measured bands and a F062 upper limit. Source 180283 has four measured bands and four upper limits. Source 212287 is blue across the measured wavelength range, with F062 minus F213 of about −1.37 mag, while 184508 has only two measured bands. Dataset Q bands are not contemporaneous and these colors do not determine a variability subtype.

## Archive

Run `20261211T054459Z` writes the live ledger and cutouts to `tmp/roman-lmc-phase/` and checksummed science summaries, per-star trials, and catalog receipts to `outputs/roman-lmc-phase/`. The stage entry point is `scripts/run_roman_lmc_phase.sh`.

All nine stages completed. The archive passed SHA-256 readback and the SQLite ledger returned `ok` from `PRAGMA integrity_check`.

```bash
bash scripts/run_roman_lmc_phase.sh lead-plan 20261211T054459Z
bash scripts/run_roman_lmc_phase.sh phase 20261211T054459Z
bash scripts/run_roman_lmc_phase.sh native 20261211T054459Z
bash scripts/run_roman_lmc_phase.sh lead-data 20261211T054459Z
bash scripts/run_roman_lmc_phase.sh lead-fit 20261211T054459Z
bash scripts/run_roman_lmc_phase.sh fresh-plan 20261211T054459Z
bash scripts/run_roman_lmc_phase.sh fresh-data 20261211T054459Z
bash scripts/run_roman_lmc_phase.sh fresh-test 20261211T054459Z
```

Each invocation prints a container name. Wait for that container to exit successfully before starting the next stage. `lead-fit` runs the targeted Q dither acquisition first if its receipt archive is absent. The phase, native-pixel, photometry, and fresh-plan stages run offline.
