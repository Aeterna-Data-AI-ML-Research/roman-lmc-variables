# A localized variable source in Roman commissioning images of the Large Magellanic Cloud

**Moran Zavdi**\
Research Notes of the AAS draft for author review. Affiliation and corresponding email pending.

## Abstract

I report flux variability localized near a resolved source in Nancy Grace Roman Space Telescope Wide Field Instrument commissioning images of the Large Magellanic Cloud. I analyzed 45 F146 exposures from two observing blocks with empirical point-spread functions evaluated on native detector pixels. A targeted test on 12 previously unused visits reproduced the variability. Models assigning the flux variation to the target predicted held-out pixels better than models assigning it to its bright neighbor. Additional empirical components reduced the neighbor’s local residuals. This source illustrates the role of crowding and incomplete scene models in commissioning time-series photometry. Its variability class and period require further observations.

## Observations and measurements

I used 45 WFI09 F146 Level 2 exposures from commissioning program 1018. The two observing blocks were separated by roughly 12 days. Source 1272 is at ICRS RA 80.088748864°, Dec −69.213843819°. Source 1252 is approximately 0.48 arcsec away. The source numbers are internal to the reference catalog.

I measured the two stars simultaneously with empirical point-spread functions, a local background, and nearby scene components. Fits used the native detector coordinates and excluded flagged pixels. The initial screen on three exposures returned two sources that met every residual cut among 1,981 matched detections. Of these matched detections, 1,204 had a partial-window flag in at least one visit. I selected the 1272/1252 pair from a later 33-visit screen and reserved 12 unused visits for targeted follow-up.

## Variability and localization

On the unused visits, allowing only 1272 to vary reduced held-out pixel prediction error by 8.1% and 2.4% in the two blocks relative to allowing a separate constant baseline for each star and block. Neighbor 1252 exceeded the original reduced chi-square threshold of 15 on all 12 visits. A subsequent scene model learned extra light components on the first 33 visits. With those components, the neighbor passed the residual threshold on the unused visits. Eight large flux excursions of 1272 across the expanded 45-visit set had usable neighbor measurements, with no simultaneous excursion in 1252. The 12 unused visits were later reused to compare scene models, so the model comparisons provide local attribution evidence under the fitted alternatives.

I also fitted the centroids at the four highest and four lowest measured fluxes in each block. The high-minus-low displacement of 1272 relative to 1252 was (−0.056, −0.011) reference pixels in the first block and (+0.056, −0.006) in the second. Each component’s bootstrap 95% interval included zero. The measurements are consistent with a stationary variable source at the fitted position. They constrain shifts within the adopted blend model and extrema selection.

A 2-arcsec positional match found no entry in the queried OGLE-IV class catalogs, Gaia DR3 variability summary, MACHO variable-star index, or EROS-2 periodic-variable catalog. The nearest Gaia DR3 general-source entry is 2.53 arcsec from the Roman coordinate. The catalog comparison is limited by the survey footprints, selection functions, and the astrometric match radius.

## Exploratory multiband follow-up

Dataset Q program 1006 covers this scene in eight filters. I fit source 1272 and neighbor 1252 simultaneously in one verified native-pixel cutout per filter. In the F213 exposure on November 9, 2026 at 13:07:43 UTC, the target measured 1.60 ± 0.31 μJy (AB 23.39 ± 0.21), with reduced χ² of 2.86. The uncertainty includes propagated pixel errors, fit residuals, the change between two disjoint local PSF training groups, and the delivered flux conversion uncertainty. The other seven bands exceed the provisional scene residual threshold in both tested dithers. A multiband color or classification requires better scene fits and an assessment of non-simultaneous variability. [Dataset Q follow-up](../../../ROMAN_LMC_ACTIVE_DISCOVERY_RUN.md#source-1272-in-dataset-q)

A subsequent neighbor-subtracted 3-pixel aperture analysis using a held-out PSF-core uncertainty floor measured F087, F106, F129, F146, F158, and F184 above 3σ. F213 fell below 3σ in the aperture analysis at 1.27 ± 0.43 μJy. The preliminary F106−F158 color is −0.27 ± 0.46 AB mag from observations separated by approximately 8.6 hours. The color uncertainty excludes intrinsic variability between the observations, and the classification remains open. [Aperture follow-up](../../../ROMAN_LMC_OFFLINE_REFINEMENT.md#source-1272-colors)

## Data and references

The relevant Roman images are publicly available through MAST under programs 1018 and 1006. The repository provides the visit selection, methods, and native-pixel fitting commands. The accompanying data supplement contains the native scene cutouts, forced light curves, fit diagnostics, and checksums. The dataset DOI will be added after reservation. The measurements use commissioning observations obtained while the telescope and calibration were being characterized.

## Acknowledgments and disclosure

This work uses observations from NASA's Nancy Grace Roman Space Telescope, supported by NASA's Science Mission Directorate. The observations are associated with commissioning program 1018 and were retrieved from the Mikulski Archive for Space Telescopes at the Space Telescope Science Institute, operated by the Association of Universities for Research in Astronomy under NASA contract NAS5-26555. Catalog queries used the VizieR service at CDS, Strasbourg.

OpenAI Codex assisted with analysis code, preparation of the data supplement, and drafting and editing this manuscript. All numerical results were computed from the identified observational products and are traceable to the analysis files. The author must review the results, text and references and confirm the disclosure before submitting. [AAS AI-use guidance](https://journals.aas.org/author-llm-guidelines)

- [STScI commissioning time-series description](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/high-cadence-time-series-datasets)
- [OGLE Collection of Variable Stars](https://ogle.astrouw.edu.pl/main/collections.html)
- [Gaia DR3 variability tables](https://vizier.cds.unistra.fr/local//viz-bin/VizieR-3?-source=I%2F358)
- [MACHO variable-star catalog](https://cdsarc.cds.unistra.fr/viz-bin/cat/II/247)
- [Kim et al. 2014, EROS-2 periodic variables](https://arxiv.org/abs/1403.6131)
- [Initial crowded-field validation](../../../VALIDATION_REPORT.md)
- [Unused-visit test](../../../HOLDOUT_VALIDATION.md)
- [Neighbor and residual analysis](../../../BLEND_DIAGNOSIS.md)
- [Reproduction repository](https://github.com/Aeterna-Data-AI-ML-Research/roman-lmc-variables)
