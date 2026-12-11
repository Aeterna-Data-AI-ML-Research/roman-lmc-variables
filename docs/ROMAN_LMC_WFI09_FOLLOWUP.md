# WFI09 transit recovery and alert audit

11 December 2026

The [frozen 300-star benchmark](ROMAN_LMC_STUDENTIZED_HOLDOUT.md) is the development cohort for this follow-up. The fresh holdout consists of the 76 stars marked `unused_reserve` in its archived cohort ledger. They were ranked after the original sample by independent discovery photometry and had no prior search scores. The follow-up separates their measurement and scoring from development, reuses the verified 438 WFI09/F146 visits, and acquires no new science pixels.

## Development tests

The audit replays the original search and partitions every covered miss into a prior alert on the unmodified curve, a score below threshold, a wrong period, or insufficient overlap with the true event mask. It compares the original patch-based pointing correction with the native aperture at the per-visit WCS position and with a per-visit local position fit. The local fit uses PSF derivatives, separate neighbor amplitudes, and a planar background. A fourth arm applies robust per-visit gains estimated from the quietest development apertures in the same registration group. Each development star is excluded from its own gain estimate. The holdout uses gains estimated entirely from development stars if that arm is chosen.

The vetoes check for a fitted depth above 5%, a secondary eclipse or an odd/even depth difference above four standard errors and large relative to the primary, a sine fit at the tested or harmonic period that improves chi-squared by more than nine, and more than 60% of positive dip evidence in a single visit. They apply to the winning box on both the unmodified and injected curves. The candidate arm is chosen on development using all-trial recovery among arms that retain at least 285 stars and reduce unmodified alerts. The blind and known-ephemeris thresholds remain fixed.

The ten old alerts are compared across extractions and against independently fitted target and neighbor fluxes from the native stamps. The catalog cross-check uses the local OGLE-IV tables and eligible cached cones. A close catalog counterpart and a periodic shape are reported separately from evidence that an alert is sensitive to centering. The audit does not establish astrophysical identities for unresolved sources.

## Why the original search recovered 57%

The exact replay reproduced 44,753 recoveries in 78,450 covered trials and ten unmodified alerts. Of the 33,697 covered misses, **29,126 (86.4%)** never reached the blind threshold. A pre-existing alert blocked 2,599, a competing period won 1,458, and 514 passed the period check but missed the event-mask overlap rule. At known timing, the original search recovered 86.6% of these covered trials. The eight-star experiment had selected stars with lower measured scatter, while the larger sample included a median studentized error of 3.82% in the 28 stars assigned to the holdout registration group. Those 28 contributed 7,251 covered trials and no blind recoveries.

The WCS-centered aperture raised development recovery from 57.0% to 60.9% before vetting. With vetting it recovered 48,177 of 78,562 covered trials (61.3%) and retained four of its 12 unmodified alerts. The local position fit with vetting reached 60.8% with five alerts. Adding development aperture gains reached 60.1% with five alerts. All four extractions measured the 300 development stars. The WCS-only aperture plus the fixed physical vetoes was frozen for validation.

## Ten-alert audit

| Roman source | Evidence |
| --- | --- |
| 198770 | OGLE-LMC-RRLYR-12360, double-mode RR Lyrae, 0.037 arcsec away. Published periods are 8.43 and 11.33 hours. |
| 216152 | OGLE-LMC-RRLYR-12456, RRab, 0.101 arcsec away. Published period is 13.75 hours. |
| 221094 | OGLE-LMC-RRLYR-12433, RRab, 0.073 arcsec away. Published period is 12.37 hours. |
| 223189 | OGLE-LMC-RRLYR-12442, RRab, 0.052 arcsec away. Published period is 11.82 hours. |
| 212287 | Smooth periodic variation survives recentering. The exploratory sinusoidal fit favored 10.08 hours. |
| 184508 | Smooth periodic variation survives recentering. The exploratory sinusoidal fit favored 2.61 hours. |
| 244831 | The strongest box shifts from 5.125 to 4.75 hours under recentering. The origin remains unresolved. |
| 169113 | The strongest box shifts from 3.875 to 5.625 hours under recentering. The origin remains unresolved. |
| 243430, 205451 | The strongest shallow box survives recentering and appears in the separately fitted target profile. The origins remain unresolved. |

All four published RR Lyrae periods lie outside the 2.5–7 hour blind grid. On these four sources, fits at the published periods strongly favor pulsation over the short-period box, even after a complexity penalty. Their box-like flux changes also appear in the fitted target profiles with much smaller changes in the modeled neighbors. The other candidates have no confirmed astrophysical classification in this audit. [OGLE RR Lyrae catalog and period tables](https://www.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/rrlyr/)

The targeted two-arcsecond checks found close Gaia DR3 counterparts for all six remaining alerts, with no Gaia variability-summary entries. SIMBAD and AAVSO VSX returned no matches in those cones. These checks leave the two smooth periodic candidates and four unresolved alerts provisional. The query receipts and model comparisons are archived in `alert_targeted_catalogs.json` and `alert_period_evidence.csv`.

## Fresh validation

| Search using each extraction's usable visits | Covered blind recovery | Overall blind recovery | Unmodified alerts |
| --- | ---: | ---: | ---: |
| Original aperture and search | 10,199 / 19,969 (51.1%) | 10,199 / 24,320 (41.9%) | 2 / 76 |
| Frozen WCS-centered aperture and physical vetoes | 12,188 / 19,999 (60.9%) | 12,188 / 24,320 (50.1%) | 1 / 76 |

Using exactly the same visits for both extractions, the original recovered 10,175 of 19,969 covered injections (51.0%), and the frozen update recovered 11,831 (59.2%). The common-visit run retained zero alerts with the updated pipeline. The native-mask run retained source 193737. Source 180283 showed secondary and sinusoidal evidence and was vetoed. Median studentized visit error declined from 1.25% to 1.17% on the native masks. The 80% recovery requirement remains unmet. With one alert on 76 fresh stars the one-sided 95% upper bound is 6.09% under independent sampling, above the 1% release criterion.

## Reproduction

```bash
bash scripts/run_roman_lmc_followup.sh develop 20261211T052729Z
bash scripts/run_roman_lmc_followup.sh freeze 20261211T052729Z
bash scripts/run_roman_lmc_followup.sh holdout 20261211T052729Z
bash scripts/run_roman_lmc_followup.sh evidence 20261211T052729Z
```

Finish each stage before starting the next. All stages reuse the pinned Docker image, 1.5 CPU cores, one numerical thread, and 2 GiB of memory and memory-plus-swap. Only the ancillary catalog evidence stage uses networking. Live staging and SQLite checkpoints are under `tmp/roman-lmc-followup/`. The immutable rule set, per-star tables, and verified archive are under `outputs/roman-lmc-followup/`. The 1% search tests inject on the extracted light curves.

All 29 archived files passed SHA-256 verification. SQLite returned `ok` and recorded successful development, freeze, holdout, and catalog evidence stages. The initial SIMBAD endpoint failed and the mirror succeeded on retry. All analysis containers exited successfully without an out-of-memory event.
