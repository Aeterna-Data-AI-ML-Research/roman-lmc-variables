# A 10.067-Hour Blue Variable Candidate in Roman LMC Commissioning Source WFI09-212287

**Moran Zavdi** · Independent Researcher, Tel Aviv, Israel · ORCID [0009-0006-0494-9741](https://orcid.org/0009-0006-0494-9741)

**Keywords** · Variable stars — Delta Scuti variable stars — Large Magellanic Cloud — Space telescopes — Time series analysis — Photometry

## Abstract

WFI09-212287 shows a nearly sinusoidal 10.067-hour signal in late Roman WFI09 commissioning observations. Recentered native-pixel photometry gives a 3.19% fractional flux semi-amplitude. A measured neighbor contributes too little to explain the modulation under the tested scene model. An earlier WFI08 sequence samples less than one cycle and has substantial core-mask and PSF-wing sensitivity limits. Five Dataset Q detections and a Gaia color support a blue source. Its variability subtype, cross-detector phase coherence, and LMC membership remain open.

## 1. Introduction

Roman’s Wide Field Instrument can separate variable sources from nearby stars in crowded Large Magellanic Cloud fields. WFI09-212287 lies at ICRS RA 80.2770853578°, Dec −69.2379011939°. The investigation compares the late WFI09 period across observations and extraction methods, assesses earlier WFI08 sampling, and checks whether the colors and astrometry constrain a physical classification.

## 2. Commissioning Data and Sealed Follow-Up Design

### 2.1 Dataset M Time-Series Selection

Program 1018 provided 438 original and 141 additional WFI09/F146 exposures from 29–30 November 2026. Of these, 491 yielded usable aperture measurements and 484 yielded usable recentered native-scene measurements. The 17 November WFI08 footprint supplied 216 earlier cutouts. Strict-core fits retained 62 visits spanning 6.37 h. The early detector test fixed the period and injection amplitude using WFI09 alone.

### 2.2 Dataset Q Eight-Band Coverage

Program 1006 covered the source in eight filters. Neighbor-subtracted apertures measured F062, F087, F129, F184 and F213. F106 and F158 yielded upper limits, and the F146 core failed the aperture data-quality cut. The bands were acquired at different times.

## 3. Timing Confirmation and Waveform Symmetry

The two late acquisitions independently favor periods of about 10.00 and 10.10 h and agree within 0.022 cycles at the combined frequency. The WFI09 block-bootstrap central 95% interval is 9.95–10.17 h. Tests at doubled period favor the 10.067 h waveform under the fitted model. A nearly sinusoidal binary remains a viable alternative.

| Diagnostic test | WCS aperture | Recentered native pixels | Interpretation |
| --- | --- | --- | --- |
| Combined usable WFI09 visits | 491 / 579 | 484 / 579 | Different extraction quality cuts |
| WFI09 period and semi-amplitude | 10.067 h, 3.16% | Approximately 10.07 h, 3.19% | Main modulation persists after scene fitting |
| Separated aperture aliases | 7.84 h and 14.24 h fit substantially worse | Native solutions cluster near 10.07 h | WFI09 favors the same period across methods |
| Earlier WFI08 phase | Aperture phase offset of 0.11 cycles is compatible with the extrapolation range | Weak modulation with a different phase estimate in the original native-scene comparisons | Cross-detector phase coherence remains unresolved |

## 4. Multi-Catalog Vetting and Local Crowding Environment

| Survey or test | Match or measurement | Interpretation |
| --- | --- | --- |
| OGLE-IV, MACHO, EROS-2 variable catalogs | No match within 2″ in queried tables | Catalog comparison is limited to those searches |
| Gaia DR3 | 4658273219492856832 at 0.020″, G = 19.309, BP − RP = 0.060 mag | Blue optical counterpart |
| VISTA VMC DR6 | 558384949406 at 0.050″ | Near-infrared counterpart in the cached catalog |
| Native-scene neighbor test | Roman neighbor at 0.909″ | Alternate-PSF estimate projects about 0.001% of the primary modulation from this neighbor |
| WFI09 field controls | Zero of 370 remaining comparison stars reach the target score after excluding four known RR Lyrae | Little evidence for a shared signature at 10.067 h |

## 5. Multiband Photometry and Period–Luminosity Assessment

### 5.1 Dataset Q Fluxes and Color

The qualified detections give F062 − F213 = −1.37 ± 0.33 AB mag. The Roman slope and Gaia optical color support a blue source. Crowding, extinction and non-simultaneous measurements limit a quantitative temperature inference. The upper limits below are the archived 3σ values.

| Filter (wavelength) | Detector | Qualified measurement | Flux (μJy) | AB magnitude | Extraction notes |
| --- | --- | --- | --- | --- | --- |
| F062 (0.62 μm) | WFI08 | Detection | 54.37 ± 11.46 | 19.56 ± 0.23 | Neighbor-subtracted aperture |
| F087 (0.87 μm) | WFI08 | Detection | 43.21 ± 13.71 | 19.81 ± 0.34 | Neighbor-subtracted aperture |
| F106 (1.06 μm) | WFI08 | 3σ upper limit | < 79.91 | — | Below the detection threshold |
| F129 (1.29 μm) | WFI08 | Detection | 30.25 ± 8.03 | 20.20 ± 0.29 | Neighbor-subtracted aperture |
| F146 (1.46 μm) | WFI08 | Flagged | — | — | 3 flagged core pixels |
| F158 (1.58 μm) | WFI08 | 3σ upper limit | < 75.86 | — | Below the detection threshold |
| F184 (1.84 μm) | WFI08 | Detection | 24.39 ± 6.96 | 20.43 ± 0.31 | Neighbor-subtracted aperture |
| F213 (2.13 μm) | WFI08 | Detection | 15.45 ± 3.36 | 20.93 ± 0.24 | Neighbor-subtracted aperture |

### 5.2 Period–Luminosity and Membership

At an assumed LMC distance modulus of 18.477 mag, Gaia G implies M_G ≈ +0.83 before extinction correction. The proper motion (2.187 ± 0.266, 0.560 ± 0.320) mas yr⁻¹ is compatible with the adopted LMC bulk reference. The parallax is −0.313 ± 0.242 mas and is too imprecise to establish distance. A calibrated period–luminosity test requires a better-constrained variability class.

## 6. Secondary Signals and Completeness Limits

The strongest WFI09 aperture residual near 23.63 minutes has a 0.223% semi-amplitude, falling to 0.066–0.085% in native-pixel fits. Its frequency is consistent with the 23.42-minute ensemble pointing feature at the available resolution. It remains unconfirmed as stellar variability. The WFI08 injection analysis tests recovery of the primary signal only.

### 6.1. Visit-disjoint WFI08 check of the 10.067 h signal

The fixed-wing method reduced the median transferred-mask bias from −17.5 to 0.0 percentage points on paired accepted mask replays. The uncalibrated wing coefficient across 49 visits was 17.4% of the strict-core flux reference. Nearby comparison stars showed similarly low wing throughput, and the constant calibration raised the median to 50.8% of the strict-core reference. Recovery under that constant calibration was 24.0%, 68.6% and 69.8% for 30-, 60- and 120-minute null blocks. The 49 usable visits span 6.50 h. Those limits leave the cross-detector phase unresolved. See the [fixed-wing and comparison-star analysis](../../../ROMAN_WFI08_PHASE_TRANSFER.md).

## 7. Conclusions

1. The WFI09 signal repeats across late acquisitions and survives the native-pixel neighbor fit.
2. The earlier WFI08 baseline and calibrated wing recovery limit independent phase confirmation.
3. The colors favor a blue periodic variable. Its physical subtype and LMC membership remain open.

## Data and Code Availability

Roman WFI Level 2 data are available through [MAST](https://mast.stsci.edu/) under programs 1018 and 1006. The [measurements](files/measurements.json) include all eight Dataset Q assessments. The [F146 light curve](files/light_curves.csv) gives the usable recentered WFI09 target flux and formal errors relative to the median flux, with archive timestamps and cohort identifiers. The [two-source analysis](../PERIODS_AND_BLEND_CHECKS.md), [field audit](../VALIDATION_AUDIT.md), and [WFI08 transfer report](../../../ROMAN_WFI08_PHASE_TRANSFER.md) document the archived inputs, SQLite records and offline Docker commands.

## References

- [Roman commissioning datasets](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets)
- [Gaia Collaboration et al. 2023, Gaia DR3](https://doi.org/10.1051/0004-6361/202243940)
- [Gaia EDR3 Magellanic Clouds analysis](https://arxiv.org/abs/2012.01771)
- [OGLE Collection of Variable Stars](https://ogle.astrouw.edu.pl/main/collections.html)
