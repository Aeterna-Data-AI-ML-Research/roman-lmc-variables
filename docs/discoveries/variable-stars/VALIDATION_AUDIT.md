# Offline validation of Roman LMC sources 184508 and 212287

December 11, 2026. This audit reuses the cached WFI09 visits, Dataset Q photometry, and catalog receipts from the [two-source period and blend analysis](PERIODS_AND_BLEND_CHECKS.md).

## Phase transfer on 184508

The discovery stage selected two frequencies from the original WCS aperture photometry alone. It searched 0.05–3 cycles per hour, jointly refined eight candidate pairs, and required a separation of at least half the inverse discovery span. It saved a checksummed record of the two frequencies, phases, and input visits before evaluation. The test fixed both frequencies and the phase of the second signal. It fit a new flux zero point, allowed the first signal to fit freely at its locked frequency, and measured the signed amplitude of the locked second signal. The aperture test is primary. The recentered native-pixel fit measures the same exposures with a different photometric method.

| Discovery → test | Usable aperture visits | Locked periods | Second-signal amplitude on test | Δχ² | One-sided block-sign p at 30 / 60 / 120 min |
| --- | ---: | --- | ---: | ---: | --- |
| Original → additional visits, aperture | 427 → 133 | 2.649 h, 2.314 h | 0.75% | 9.89 | 0.00116 / 0.00421 / 0.01465 |
| Original → additional visits, native pixels | 427 → 133 | 2.649 h, 2.314 h | 0.80% | 22.38 | 0.00043 / 0.00134 / 0.00879 |
| First → second chronological half of original visits, aperture | 162 → 265 | 2.197 h, 2.854 h | 0.074% | 0.51 | 0.371 / 0.347 / 0.391 |
| First → second chronological half of original visits, native pixels | 162 → 267 | 2.197 h, 2.854 h | 0.064% | 1.05 | 0.393 / 0.373 / 0.453 |

The full original set independently selects periods close to the earlier 2.641 h and 2.310 h combined fit and predicts the second signal in the additional visits. The aperture and native fits agree. The original-only first half spans 10.54 h and selects a different pair that fails phase transfer. The two periods from the combined fit have a beat period of about 18.5 h, while each chronological half samples about 10.6 h. The exposure sets are disjoint. The original and additional visits overlap in date and share WFI09, and both sets had been inspected in the prior combined analysis. This is a retrospective test of the fitting rule on separated visits. Its block-sign probabilities are conditional on the freeze, the fitted noise model, and the chosen block lengths.

## WFI09 comparison stars and pointing

The control uses all 374 other cached WCS aperture curves on the original 438-visit schedule. Fits use each source's usable epochs. For each trial period, we compare single-frequency amplitudes, phase concentration, and the amplitude of the vector mean of all fits. The null flips 30-minute blocks in sync across the field to preserve cross-star covariance. A second phase statistic identifies two groups offset by half a cycle, as expected when a pointing oscillation raises some stars' flux and lowers others'.

| Trial period | Target semi-amplitude | Median of 374 controls | Controls with score at least target | Mean coherent amplitude among 370 after removing the four known RR Lyrae | Block-sign p for that mean |
| --- | ---: | ---: | ---: | ---: | ---: |
| 212287, 10.067 h | 3.10% | 0.069% | 3 | 0.0024% | 0.916 |
| 184508, 2.641 h | 1.05% | 0.064% | 3 | 0.0053% | 0.574 |
| 184508, 2.310 h | 1.02% | 0.067% | 3 | 0.0055% | 0.536 |

Every above-target score at the three candidate periods came from one of four previously matched OGLE RR Lyrae. Their full light curves have strong variability at other periods. With all 374 controls, the vector mean at 10.067 h is 0.075% and driven by these stars. After removing them, none of the other 370 reaches either candidate's noise-scaled score at any of the three periods. All three periods also show weak phase concentration in the 20 nearest controls in the same patch. Single-frequency amplitudes in this table are for the comparison-star diagnostic. The phase-transfer test above fits the two periods jointly.

The 23.42-minute positive control has a 0.120% median amplitude across 374 stars and a twofold phase resultant of 0.503 (block-sign p = 0.00024). The same period explains about 15% of the Y-shift variance in the archived pointing traces. The controls demonstrate sensitivity to a shared pointing signal and provide little evidence for a shared signature at the candidate periods. Detector effects specific to one source or its local scene remain possible. [RR Lyrae identifications](../../ROMAN_LMC_WFI09_FOLLOWUP.md) · [Pointing trace method](../../ROMAN_LMC_OFFLINE_REFINEMENT.md)

## Luminosity and membership

The table uses cached Gaia DR3 G magnitudes and an assumed LMC distance modulus of 18.477 mag. Absolute magnitudes are shown before extinction correction. The proper-motion comparison uses the Gaia LMC center as a reference, with no local kinematic membership model. [Geometric LMC distance](https://www.nature.com/articles/s41586-019-0999-4) · [Gaia EDR3 Magellanic Clouds analysis](https://arxiv.org/abs/2012.01771)

| Source | Gaia G | M_G at the LMC | Parallax (mas) | Proper motion (μα*, μδ) in mas/yr | Gaia BP − RP |
| --- | ---: | ---: | --- | --- | --- |
| 184508 | 20.357 | +1.88 | Unavailable | Unavailable | Unavailable |
| 212287 | 19.309 | +0.83 | −0.313 ± 0.242 | (2.187 ± 0.266, 0.560 ± 0.320) | 0.060 |

**184508.** At 0.110 days the published Galactic fundamental-mode δ Scuti relations predict G = 19.88, J = 19.34, and Ks = 19.20 at the LMC distance before extinction. The cached Q measurements F129 = 20.794 and F213 = 21.147 AB give approximate J/Ks proxies of 19.84 and 19.33 on the Vega scale. With illustrative A_V = 0.5 mag, the G/J/Ks residuals are +0.05/+0.36/+0.06 mag. These are compatible with the fundamental-mode luminosity scale once Q measurement errors of 0.35 and 0.25 mag and typical calibration scatter are included. The two Roman filters approximate the corresponding ground-based bands. The VMC counterpart has a Y measurement but lacks published J and Ks measurements in the cache. The comparison assumes extinction and transfers a Galactic calibration to an LMC distance, so it supplies consistency evidence for membership. The 0.875 period ratio lies above the usual fundamental/first-overtone range in the published OGLE LMC sample. The specific modes, δ Scuti versus SX Phe subtype, and distance remain open. [Jayasinghe et al. magnitude relations](https://doi.org/10.1093/mnras/staa499) · [Lancaster et al. Roman Vega offsets](https://doi.org/10.3847/1538-3881/ac8a95) · [OGLE LMC modes](https://arxiv.org/html/2309.15147)

**212287.** The proper motion is compatible with the LMC bulk reference (1.858, 0.385) mas/yr. At the LMC the expected parallax is about 0.020 mas, far below the uncertainty of this measurement. Gaia and the five Q detections support a blue variable. The broadband colors and conditional luminosity leave effective temperature, spectral type, pulsation versus binary modulation, and LMC membership open.

## Reproduce and verify

Run from the project directory with the [sealed two-source baseline](PERIODS_AND_BLEND_CHECKS.md) available. Both stages reuse the existing image with `--network none`, 1.5 CPU cores, 2 GiB memory and memory-plus-swap, one numerical thread, and read-only science mounts. Working files and live SQLite logs go under the project `tmp/` directory.

```bash
run=$(date -u +%Y%m%dT%H%M%SZ)
work="tmp/roman-lmc-two-leads/$run"
for stage in audit-freeze audit-evaluate; do
  bash scripts/run_roman_lmc_two_leads.sh "$stage" "$run" || exit 1
  test "$(docker wait "$(cat "$work/$stage.container")")" = 0 || exit 1
done
```

The completed replay is under `outputs/roman-lmc-two-leads/20261211T072713Z/`. It contains the frozen training periods and visit IDs, phase-transfer results, 1,496 comparison-star fits, pointing checks, luminosity comparisons, resource samples, and the SQLite ledger. The ledger records the original evaluation and a second evaluation identifying the four previously cataloged controls. Peak sampled working set was 320 MiB and CPU use was 0.66 cores. All output checksums and `PRAGMA integrity_check` passed.
