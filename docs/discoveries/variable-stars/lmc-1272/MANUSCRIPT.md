# Localized F146 Variability in Roman LMC Commissioning Source LMC-1272

**Moran Zavdi** · Independent Researcher, Tel Aviv, Israel · ORCID [0009-0006-0494-9741](https://orcid.org/0009-0006-0494-9741)

**Keywords** · Variable stars — Delta Scuti variable stars — Large Magellanic Cloud — Space telescopes — Time series analysis — Photometry

## Abstract

Native-pixel scene fits localize flux variability near LMC-1272 in 45 WFI09/F146 commissioning exposures. On 12 visits reserved for targeted follow-up, models letting 1272 vary predicted held-out pixels better than a model with constant flux within each block. The nearby source 1252 did not show simultaneous excursions after an expanded scene fit. Eight-band Dataset Q coverage yielded six aperture detections and two upper limits. The available sampling and non-simultaneous colors leave the period and variability class open.

## 1. Introduction

Crowding in the Large Magellanic Cloud can cause flux changes in one star to appear in measurements of another. Roman WFI separates source 1272 at ICRS RA 80.0887488638°, Dec −69.2138438187° from source 1252 by approximately 0.48″. This report follows the source attribution through pixel prediction, neighbor photometry, centroid measurements, and multiband follow-up.

## 2. Commissioning Data and Sealed Follow-Up Design

### 2.1 Dataset M Time-Series Selection

Program 1018 supplied 45 calibrated WFI09/F146 exposures across two observing blocks separated by roughly 12 days. The target–neighbor pair came from a 33-visit screen, followed by a targeted test on 12 previously unused visits. The discovery graphic uses 42 usable scene measurements. The models fit empirical point-spread functions and a local background directly in detector coordinates with flagged pixels excluded.

### 2.2 Dataset Q Eight-Band Coverage

Program 1006 covered the scene in all eight WFI filters. The analyses included simultaneous scene fitting of 1272 and 1252 and a later neighbor-subtracted three-pixel aperture measurement with a held-out PSF-core uncertainty floor. The aperture analysis provides the six detections and two upper limits summarized below.

## 3. Timing Confirmation and Waveform Symmetry

The test used flux excursions and held-out pixel predictions to evaluate variability and localization. The gaps between observing blocks leave cycle count, waveform symmetry and a periodic semi-amplitude undetermined.

| Diagnostic test | Result | Interpretation |
| --- | --- | --- |
| Dataset M visit sample | 45 exposures, 42 usable scene measurements plotted | Two separated observing blocks |
| Reserved follow-up | 12 additional exposures | Targeted repeat on previously unused visits |
| Held-out pixel prediction | Error fell 8.1% and 2.4% in the two blocks with 1272 variable versus both sources constant within each block | Supports assigning the variation to 1272 |
| Excursions with usable neighbor measurements | Eight large target excursions and no simultaneous excursion in 1252 | Expanded scene fit supports local attribution |
| Period or odd/even waveform test | Undetermined | Available sampling does not establish a repeating waveform |

The same 12 visits were later used to compare scene models. Those comparisons assess localization under the tested alternatives.

## 4. Multi-Catalog Vetting and Local Crowding Environment

| Survey or test | Match or measurement | Interpretation |
| --- | --- | --- |
| OGLE-IV, Gaia DR3 variability, MACHO, EROS-2 | No variable counterpart within 2″ in the queried catalogs | Survey coverage and crowding limit the comparison |
| Gaia DR3 general source table | Nearest entry at 2.53″ | Outside the match radius |
| Native Roman scene | Source 1252 at about 0.48″ | Simultaneous fitting is important in this blend |
| Relative centroid at flux extrema | (−0.056, −0.011) px and (+0.056, −0.006) px in the two blocks | Bootstrap 95% intervals include zero for every component |

The centroid bounds describe the adopted blend model and extrema selection. The likelihood and residual checks supply complementary localization evidence.

## 5. Multiband Photometry and Period–Luminosity Assessment

### 5.1 Dataset Q Fluxes and Color

The aperture color F106 − F158 is −0.27 ± 0.46 AB mag, with about 8.6 h between observations. Its uncertainty excludes intrinsic variability between those exposures. The earlier F213 scene fit gave 1.60 ± 0.31 μJy. The later aperture estimate of 1.27 ± 0.43 μJy fell below the detection threshold. The table uses the aperture result consistently. Upper limits are the archived 3σ values.

| Filter (wavelength) | Detector | Qualified measurement | Flux (μJy) | AB magnitude | Extraction notes |
| --- | --- | --- | --- | --- | --- |
| F062 (0.62 μm) | WFI06 | 3σ upper limit | < 14.58 | — | Below the detection threshold |
| F087 (0.87 μm) | WFI06 | Detection | 4.82 ± 1.51 | 22.19 ± 0.34 | Neighbor-subtracted aperture |
| F106 (1.06 μm) | WFI06 | Detection | 5.13 ± 1.42 | 22.12 ± 0.30 | Neighbor-subtracted aperture |
| F129 (1.29 μm) | WFI09 | Detection | 4.07 ± 0.69 | 22.38 ± 0.18 | Neighbor-subtracted aperture |
| F146 (1.46 μm) | WFI06 | Detection | 3.11 ± 0.80 | 22.67 ± 0.28 | Neighbor-subtracted aperture |
| F158 (1.58 μm) | WFI09 | Detection | 4.01 ± 1.30 | 22.39 ± 0.35 | Neighbor-subtracted aperture |
| F184 (1.84 μm) | WFI01 | Detection | 3.88 ± 0.95 | 22.43 ± 0.27 | Neighbor-subtracted aperture |
| F213 (2.13 μm) | WFI09 | 3σ upper limit | < 2.57 | — | Below the detection threshold |

### 5.2 Period–Luminosity and Membership

There is no secure period to compare with a period–luminosity relation. The non-simultaneous colors and lack of a nearby Gaia parallax leave the variability subtype and LMC membership open.

## 6. Secondary Signals and Completeness Limits

The current light curve supports a variability detection under the tested scene models. It provides neither a primary ephemeris nor a quantified recovery limit for secondary periodic signals. The repeat and localization tests use the observed excursions.

### 6.1. Visit-disjoint localization check

The original scene fits returned large residuals for 1252 on all 12 unused visits. Additional empirical scene components learned on the first 33 exposures reduced those residuals and brought the neighbor below the reduced-χ² threshold of 15. The improved scene kept the large excursions localized to 1272. The [neighbor and residual analysis](../../../BLEND_DIAGNOSIS.md) and [RNAAS draft](RNAAS_DRAFT.md) document the checks and their limits.

## 7. Conclusions

1. Native-pixel fits and the targeted additional visits support variability near 1272.
2. Tests of source 1252 and the relative centroid favor the same localization in both observing blocks under the adopted scene models.
3. The current data leave period, subtype and LMC membership open.

## Data and Code Availability

Roman WFI Level 2 data are available through [MAST](https://mast.stsci.edu/) under programs 1018 and 1006. The [measurements](files/measurements.json) include all eight Dataset Q assessments. The [F146 scene-fit light curves](files/light_curves.csv) include both 1272 and 1252 with visit times, flux errors and quality flags. The [release handoff](RELEASE.md) lists the pixel cutouts, reproducible Docker commands, checksums and the manual submission procedure. The [RNAAS draft](RNAAS_DRAFT.md) remains a separate publication document.

## References

- [Roman commissioning datasets](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets)
- [OGLE Collection of Variable Stars](https://ogle.astrouw.edu.pl/main/collections.html)
- [Gaia DR3 variability tables](https://vizier.cds.unistra.fr/local//viz-bin/VizieR-3?-source=I%2F358)
- [MACHO variable-star catalog](https://cdsarc.cds.unistra.fr/viz-bin/cat/II/247)
- [Kim et al. 2014, EROS-2 periodic variables](https://arxiv.org/abs/1403.6131)
