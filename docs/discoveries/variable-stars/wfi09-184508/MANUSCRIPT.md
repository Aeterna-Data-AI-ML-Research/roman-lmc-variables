# Two Short-Period Signals in Roman LMC Commissioning Source WFI09-184508

**Moran Zavdi** · Independent Researcher, Tel Aviv, Israel · ORCID [0009-0006-0494-9741](https://orcid.org/0009-0006-0494-9741)

**Keywords** · Variable stars — Delta Scuti variable stars — Large Magellanic Cloud — Space telescopes — Time series analysis — Photometry

## Abstract

WFI09-184508 shows two signals at 2.641 and 2.310 hours in recentered native-pixel photometry, with fractional flux semi-amplitudes of 0.98% and 0.89%. A retrospective test froze the periods and the second signal’s phase on the original visits. It recovered the second signal in 133 additional WFI09 visits. A shorter chronological discovery subset selected a different pair that did not transfer. Scene fits and field controls support a candidate multiperiodic pulsator, with its subtype, mode identifications, and LMC membership open.

## 1. Introduction

The Wide Field Instrument aboard the Nancy Grace Roman Space Telescope resolves crowded stellar scenes in the Large Magellanic Cloud. Source WFI09-184508 lies at ICRS RA 80.2072814465°, Dec −69.2161415990°. The analysis tests whether both short-period signals repeat, whether neighboring stars can account for them, and how the measured colors constrain their interpretation.

## 2. Commissioning Data and Sealed Follow-Up Design

### 2.1 Dataset M Time-Series Selection

Roman commissioning program 1018 supplied 438 original and 141 additional WFI09/F146 exposures from 29–30 November 2026. WCS-aperture photometry retained 560 visits. The recentered native-scene light curve retained 562. Verified early WFI08 and WFI09 footprints did not contain the target. The disjoint late samples overlap in date and share a detector.

### 2.2 Dataset Q Eight-Band Coverage

Program 1006 supplied eight-band coverage. Neighbor-subtracted apertures yielded qualified F129 and F213 measurements, five 3σ upper limits, and a flagged F146 core. The filters were observed at different times.

## 3. Timing Confirmation and Waveform Symmetry

The combined WFI09 series favors a two-frequency fit. The recentered fit accounts for close sources and a planar background on native detector pixels. The combined aperture fit improves χ² by 134 at the two fitted frequencies. A retrospective validation fit then selected periods on the original aperture visits alone and fixed the phase of the second signal for prediction on additional exposures.

| Diagnostic test | WCS aperture | Recentered native pixels | Interpretation |
| --- | --- | --- | --- |
| Combined usable F146 visits | 560 | 562 | Same WFI09 acquisitions |
| Combined fit at 2.641 and 2.310 h | 0.91%, 0.82% | 0.98%, 0.89% | Two fractional flux semi-amplitudes |
| Original-to-additional locked repeat at 2.314 h | 0.75%, Δχ² 9.89 | 0.80%, Δχ² 22.38 | Positive amplitude in 133 additional visits |
| Locked-repeat block-sign p at 30 / 60 / 120 min | 0.00116 / 0.00421 / 0.01465 | 0.00043 / 0.00134 / 0.00879 | Conditional on the selected periods and noise model |
| Blind chronological half-to-half search | 2.197 and 2.854 h | No locked repeat | The shorter discovery baseline selected a different pair |

Each chronological half spans about 10.6 h, while the combined-fit periods imply a beat period of about 18.5 h. Locked-phase agreement within WFI09 supports the two-signal interpretation. A separate detector confirmation and an alternating-minima depth measurement are unavailable.

## 4. Multi-Catalog Vetting and Local Crowding Environment

| Survey or test | Match or measurement | Interpretation |
| --- | --- | --- |
| OGLE-IV, MACHO, EROS-2 variable catalogs | No match within 2″ in queried tables | Catalog comparison is limited to those searches |
| Gaia DR3 | 4658273975407332480 at 0.023″, G = 20.357 | No usable color, parallax, or proper motion in the cached result |
| VISTA VMC DR6 | 558385872747 at 0.037″ | Y is available. The cached entry lacks J and Ks measurements. |
| Native-scene neighbor test | Two VMC neighbors at 1.555″ and 1.959″ | Their projected leakage is too small to explain the measured amplitudes under the fitted scene model |
| WFI09 field controls | Zero of 370 remaining comparison stars reach the target score after excluding four known RR Lyrae | Little evidence for a shared detector signature at the candidate periods |

## 5. Multiband Photometry and Period–Luminosity Assessment

### 5.1 Dataset Q Fluxes and Color

The F129 − F213 color is −0.35 ± 0.43 AB mag and is compatible with a flat flux-density slope across those two bands. The measurements lack the wavelength coverage needed for a temperature estimate. The upper limits below are the archived 3σ values.

| Filter (wavelength) | Detector | Qualified measurement | Flux (μJy) | AB magnitude | Extraction notes |
| --- | --- | --- | --- | --- | --- |
| F062 (0.62 μm) | WFI08 | 3σ upper limit | < 48.63 | — | Below the detection threshold |
| F087 (0.87 μm) | WFI08 | 3σ upper limit | < 101.37 | — | Below the detection threshold |
| F106 (1.06 μm) | WFI08 | 3σ upper limit | < 92.42 | — | Below the detection threshold |
| F129 (1.29 μm) | WFI03 | Detection | 17.48 ± 5.68 | 20.79 ± 0.35 | Neighbor-subtracted aperture |
| F146 (1.46 μm) | WFI08 | Flagged | — | — | 9 flagged core pixels |
| F158 (1.58 μm) | WFI08 | 3σ upper limit | < 73.11 | — | Below the detection threshold |
| F184 (1.84 μm) | WFI08 | 3σ upper limit | < 43.41 | — | Below the detection threshold |
| F213 (2.13 μm) | WFI08 | Detection | 12.63 ± 2.90 | 21.15 ± 0.25 | Neighbor-subtracted aperture |

### 5.2 Period–Luminosity and Membership

At an assumed LMC distance modulus of 18.477 mag, Gaia G implies M_G ≈ +1.88 before extinction correction. A Galactic fundamental-mode δ Scuti calibration and approximate Roman-to-J/Ks conversions give illustrative G/J/Ks residuals of +0.05/+0.36/+0.06 mag for A_V = 0.5 mag. This is compatible with that luminosity scale within the measurement and calibration uncertainties. The assumptions and the missing Gaia astrometry leave membership open. The observed period ratio of about 0.875 is above the usual fundamental/first-overtone range in the OGLE LMC sample.

## 6. Secondary Signals and Completeness Limits

The second period is 2.310 h in the combined fit and 2.314 h in the original-only fit used for phase transfer. Two frequencies fit the WFI09 data better than a single cadence alias. The phase test is conditional on this target and the observed sampling. The available work does not establish an amplitude-dependent completeness limit for additional modes.

### 6.1. Visit-disjoint check of the 2.310 h signal

The discovery-only fit used 427 usable aperture visits. It predicted positive second-signal amplitudes in 133 additional visits in both aperture and native-pixel photometry. The visit lists are disjoint, but the analyses reuse the same detector and previously inspected acquisitions. The [phase-transfer audit](../VALIDATION_AUDIT.md#phase-transfer-on-184508) provides the freeze, block-null and failed chronological-half results.

## 7. Conclusions

1. WFI09 data support two signals at 2.641 and 2.310 h. The second also repeats in the retrospective locked-phase test.
2. Cataloged neighbors and the measured field-wide pointing pattern account for little of the signal under the tested models.
3. The evidence supports a multiperiodic pulsator candidate. The mode assignments, subtype, and LMC membership remain open.

## Data and Code Availability

Roman WFI Level 2 data are available through [MAST](https://mast.stsci.edu/) under programs 1018 and 1006. The [measurements](files/measurements.json) include all eight Dataset Q assessments. The [F146 light curve](files/light_curves.csv) gives the usable recentered WFI09 target flux and formal errors relative to the median flux, with archive timestamps and cohort identifiers. The [period and blend analysis](../PERIODS_AND_BLEND_CHECKS.md) and [phase-transfer audit](../VALIDATION_AUDIT.md) document the archived inputs, SQLite records and offline Docker commands.

## References

- [Roman commissioning datasets](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets)
- [OGLE Collection of Variable Stars](https://ogle.astrouw.edu.pl/main/collections.html)
- [Soszyński et al. 2023, OGLE LMC δ Scuti stars](https://arxiv.org/abs/2309.15147)
- [Jayasinghe et al. 2020, δ Scuti period–luminosity relations](https://doi.org/10.1093/mnras/staa499)
- [Lancaster et al. 2022, Roman photometric offsets](https://doi.org/10.3847/1538-3881/ac8a95)
