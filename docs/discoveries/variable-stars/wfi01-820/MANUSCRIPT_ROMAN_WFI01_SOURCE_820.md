# An Uncataloged 1.59-Hour Blue Periodic Variable Star Resolved Near an Evolved Giant in Nancy Grace Roman Space Telescope LMC Commissioning Data

**Moran Zavdi** · Independent Researcher, Tel Aviv, Israel · ORCID [0009-0006-0494-9741](https://orcid.org/0009-0006-0494-9741)

**Keywords** · Variable stars — Delta Scuti variable stars — Large Magellanic Cloud — Space telescopes — Time series analysis — Photometry

## Abstract

We report the independent timing confirmation, cross-matching against 25 catalog resources, multiband characterization, and secondary-mode completeness analysis of an uncataloged short-period periodic variable star in the Large Magellanic Cloud (LMC) field, designated WFI01-820, located at (α, δ) ICRS = (80.374084443°, −69.532266847°) in commissioning data from the Nancy Grace Roman Space Telescope Wide Field Instrument (WFI). Excluding all 338 F146 exposures from the original Commissioning Dataset M (Program ID 1018) discovery manifest, we locked a thinned sequence of 118 previously unused WFI01 exposures on 2026 November 30 spanning 15.55 hr (9.77 photometric cycles). Across 114 usable 3-pixel aperture measurements, the predeclared 1.59095854 hr waveform is recovered at a semi-amplitude of 4.16 ± 0.27 percentage points using a 34-star local comparison ensemble (4.24 ± 0.26 percentage points raw), with zero of 8,192 sign-flip realizations exceeding the test statistic (add-one p = 1.22 × 10⁻⁴). None of the three closest neighbors and none of 38 comparison stars favor the waveform over a constant model. Folding at the doubled 3.18192 hr orbital period reveals indistinguishable odd and even minima (−0.76 ± 0.93 percentage points) and favors equal 1.591 hr cycles by ΔBIC = +16.94. Across 25 catalog checks, we find zero counterparts within 2.0″. The nearest Gaia DR3 source is 2.51″ away, and the bright long-period variable OGLE-LMC-LPV-45339 lies 2.76″ away (about 25 native WFI pixels). These neighbors illustrate the crowding around the approximately 8.3% peak-to-peak Roman signal. Four qualified Dataset Q bands in program 1006 (F062, F106, F158, F213) establish a blue optical-to-near-infrared slope (F106 − F213 = −1.38 ± 0.19 AB mag and F062 − F213 = −1.74 ± 0.38 AB mag), disfavoring cool M-dwarf eclipsing binaries (minimum χ² = 41.79 at Tₑff ≤ 4,500 K) and yielding synthetic extinction-insensitive Wesenheit magnitudes (Wᵢ = 19.58–19.98 mag) compatible with both LMC δ Scuti ridges. Prewhitened scans yield no confirmed secondary period. A denser, visit-disjoint follow-up also falls short at the proposed 1.249 hr period after accounting for frame gain and neighbor 806.

## 1. Introduction

Long-baseline ground-based monitoring by the Optical Gravitational Lensing Experiment (OGLE; Soszyński et al. 2023), MACHO, EROS-2 (Kim et al. 2014), and the VISTA survey of the Magellanic Clouds (VMC), supplemented by all-sky photometry from Gaia Data Release 3 (DR3; Gaia Collaboration et al. 2023), has produced comprehensive catalogs of short-period pulsators and eclipsing binaries across the Large Magellanic Cloud (LMC), including 15,256 cataloged δ Scuti stars in OGLE-IV alone. Even so, crowded fields in the LMC bar harbor significant blind spots within 1″–3″ of bright evolved red giants and long-period variables (LPVs). Under typical 1.0″–1.5″ ground-based seeing, a 20th-magnitude variable star situated ~2.5″–3.0″ from a luminous AGB or RGB star can lie in the point-spread function (PSF) halo of the bright neighbor. Crowding can also reduce the completeness of Gaia astrometry and photometry in dense scenes.

The Wide Field Instrument (WFI) aboard the Nancy Grace Roman Space Telescope provides native images of such crowded scenes across a wide near-infrared and optical bandpass (F062–F213, 0.62–2.13 μm) at a native pixel scale of 0.11″ pixel⁻¹. During commissioning in November 2026, Roman executed high-cadence wideband F146 (0.93–2.00 μm) time-series observations (Dataset M) and eight-filter multiband imaging (Dataset Q) toward the LMC. An initial variability search on detector WFI01 identified a strong 1.59096 hr periodic candidate, WFI01-820, at (α, δ) ICRS = (80.374084443°, −69.532266847°) (05h 21m 29.780s, −69°31′56.16″). Here we present an out-of-sample confirmation and physical characterization of WFI01-820 using previously untouched commissioning exposures, multi-detector multiband photometry, 25-catalog astrometric vetting, synthetic LMC Period–Luminosity modeling, and prewhitened secondary-mode completeness tests.

## 2. Commissioning Data and Sealed Follow-Up Design

All image products analyzed here are calibrated Level 2 (`*_cal.asdf`) exposures verified against official Space Telescope Science Institute (STScI) commissioning visit lists by archive ETag and SHA-256 checksums. The acquisition recorded the target position and verified visit selection in SQLite before retrieving science pixels. Photometric measurements ran with Docker networking disabled (`--network none`).

### 2.1 Dataset M Independent Time-Series Selection (WFI01)

Official Commissioning Dataset M (Program ID 1018) comprises 795 F146 visits acquired across 2026 November 17 and November 29–30. To construct a strictly disjoint confirmation test, we excluded all 338 Dataset M visits requested in the original discovery cadence manifest—including visits that had yielded no usable discovery measurement for WFI01-820. Header-range inspection using the Science Instrument Aperture File (SIAF) and calibrated Level 2 World Coordinate System (WCS) solutions confirmed that all 457 remaining unused visits contained WFI01-820 on detector WFI01. Whereas 2026 November 17 provided only two short windows (40 and 21 minutes), 2026 November 30 provided an uninterrupted 15.58 hr span.

Before downloading pixel arrays, we selected one detector (WFI01) and thinned sequential exposures to maintain at least 5 minutes between samples where cadence permitted, requiring coverage of at least three cycles of the 3.18192 hr binary hypothesis and at least 11 of 12 folded phase bins across all phase-bin origins. The resulting sealed schedule comprised 118 visits from 02:00:19 to 17:33:04 UTC on 2026 November 30 (15.55 hr span; 9.77 photometric cycles; 4.89 orbital cycles), with a median cadence of 7.82 minutes, a maximum gap of 11.91 minutes, 12/12 phase-bin coverage at 3.18192 hr, and a minimum detector-edge margin of 626 pixels. Byte-range requests transferred 1.21 GB to extract 137 × 137 native-pixel cutouts (science, ERR, DQ, and local WCS), retaining zero full-detector frames.

### 2.2 Dataset Q Eight-Band Coverage and Cutout Sizing (WFI14, WFI11, WFI01)

Commissioning Dataset Q (Program ID 1006, CAR-138) provides calibrated imaging across all eight WFI filters (F062, F087, F106, F129, F146, F158, F184, F213). Header-only WCS probes across 40 candidate products confirmed full eight-band containment with at least 125 pixels of edge margin; the highest-ranked footprint in every band fell on WFI14 (~1,917 pixels from the nearest detector edge), supplemented by WFI11 footprints in F062 and F213.

Our first acquisition retrieved ten 241 × 241 native-pixel cutouts (WFI14 in all eight bands plus WFI11 in F062 and F213; 175.2 MB range traffic) and applied a neighbor-subtracted, weighted 3-pixel aperture using band-specific empirical PSFs trained on separate local stars. That initial pass yielded zero qualified 3σ detections because 241 × 241 cutouts (26.5″ × 26.5″) on WFI14 contained too few clean, isolated stars to constrain a local empirical PSF, inflating propagated PSF-model uncertainties. A bounded retry of four larger 481 × 481 native-pixel cutouts (52.9″ × 52.9″) on WFI01 in F062, F106, F158, and F213 added 92.0 MB in range traffic. The full set of 14 ASDF cutouts occupied about 15 MiB, and the combined analysis yielded qualified photometry in four filters spanning roughly 0.62–2.13 μm.

## 3. Independent Timing Confirmation and Waveform Symmetry

Time-series photometry on the 118 held-out WFI01 cutouts used locally registered 3-pixel fractional-area apertures with weighted local sky subtraction and per-pixel DQ filtering, alongside 2.5- and 3.5-pixel radius checks. After an initial isolation screen proved overly restrictive, comparison candidates more than 15 pixels (1.65″) from WFI01-820 were ranked strictly from prior reference-frame brightness, crowding, and saturation records without inspecting new fluxes; 34 of 42 candidates passed identical per-visit quality cuts to form the differential ensemble.

Table 1 presents the sealed independent timing results. Across 114 usable 3-pixel measurements, fitting the predeclared discovery period of P = 1.59095854 hr recovers a semi-amplitude of 4.16 ± 0.27 percentage points (15.4σ) with the 34-star ensemble and 4.24 ± 0.26 percentage points (16.3σ) in the uncalibrated raw aperture. Splitting the 15.55 hr window into independent chronological halves yields virtually identical ensemble semi-amplitudes of 4.15 ± 0.38 and 4.16 ± 0.37 percentage points. Varying the extraction radius from 2.5 to 3.5 pixels leaves the semi-amplitude stable within 4.08%–4.49% across both raw and ensemble curves, supporting attribution of the primary signal to WFI01-820. Zero of 8,192 sign-flip realizations exceeded the fixed-period test statistic (add-one p = 0.000122), and an unconstrained local frequency scan (1.50–1.68 hr) independently peaked at 1.59375 hr in both raw and ensemble series.

**Table 1. Independent Dataset M (F146) Confirmation Results for WFI01-820 (2026 November 30)**

| Diagnostic Test | Ensemble-Normalized Result | Uncalibrated Raw Result | Interpretation |
| --- | --- | --- | --- |
| Usable 3.0-pixel visits (02:00–17:33 UTC) | 114 / 118 (15.55 hr, 9.77 cycles) | 114 / 118 (15.55 hr, 9.77 cycles) | Full 12-bin phase coverage at 2P |
| Locked 1.59096 hr semi-amplitude | 4.16 ± 0.27 pp | 4.24 ± 0.26 pp | Consistent within 0.2σ |
| Chronological Half 1 / Half 2 semi-amplitude | 4.15 ± 0.38 / 4.16 ± 0.37 pp | — | Stationary amplitude across 15.55 hr |
| Aperture radius check (2.5–3.5 px) | 4.08%–4.49% (combined range) | 4.08%–4.49% (combined range) | PSF-centered on WFI01-820 |
| Local frequency scan (1.50–1.68 hr) | 1.59375 hr | 1.59375 hr | Matches discovery frequency within lobe |
| Fixed-period sign-flip null (8,192 draws) | 0 / 8,192 (p = 0.000122) | — | High-significance out-of-sample repeat |
| Local neighbor & comparison-star BIC check | 0 / 3 neighbors; 0 / 38 comparisons | — | Supports attribution to target |
| Odd-minus-even depth at 2P = 3.18192 hr | −0.76 ± 0.93 pp (5 even, 4 odd) | −0.30 ± 0.89 pp | No alternating eclipse depth difference |
| Orbital (2P) minus equal-cycle (P) ΔBIC | +16.94 | +17.90 | Strongly favors 1.591 hr period |

To test whether WFI01-820 is an eclipsing or ellipsoidal binary with true orbital period 2P = 3.18191709 hr exhibiting unequal primary and secondary minima, we fitted an orbital model incorporating alternating minima and odd harmonics across the five even and four odd minima sampled on November 30. The odd-minus-even depth difference is consistent with zero (−0.76 ± 0.93 percentage points ensemble; −0.30 ± 0.89 percentage points raw), and the Bayesian Information Criterion (BIC) favors true repetition every 1.591 hr by ΔBIC = +16.94 (ensemble) and +17.90 (raw). Repeating the comparison at the local best-fit period of 1.59375 hr leaves this result unchanged.

## 4. Multi-Catalog Vetting and Local Crowding Environment

We queried 25 astronomical catalogs around (α, δ) ICRS = (80.374084443°, −69.532266847°) using a 2.0″ association threshold and a 5.0″ environmental context cone (retrieving a 30″ initial Gaia DR3 cone to propagate proper motions from epoch 2016.0 to the 2026.9 Roman epoch), testing published periods against both P = 1.591 hr and 2P = 3.182 hr within a half-inverse-baseline window of 0.032 cycles hr⁻¹.

**Table 2. Multi-Catalog Vetting Summary Around WFI01-820**

| Survey / Catalog Collection | Matches Within 2.0″ | Nearest Entry and Angular Separation | Neighbor Classification & Published Period |
| --- | --- | --- | --- |
| OGLE-IV LMC δ Scuti (15,256 stars) | 0 | 6.82″ | Short-period pulsator (unrelated star) |
| OGLE-IV LMC Eclipsing/Ellipsoidal (63,252 stars) | 0 | 37.64″ | Binary system (unrelated star) |
| OGLE-IV LMC Other Classes (5 tables) | 0 | Above 5.0″ | None in 5.0″ context cone |
| OGLE-III LMC Collections (8 tables) | 0 | OGLE-LMC-LPV-45339 at 2.76″ | Long-period variable (P = 72.06, 73.88, 109.25 d) |
| Gaia DR3 gaia_source (epoch-projected) | 0 | 4657986350039991936 at 2.51″ | No variability-summary entry |
| Gaia DR3 variability tables (selected) | 0 | 4657986354395454592 at 2.81″ | Classified LPV (counterpart to OGLE-LMC-LPV-45339) |
| EROS-2 / AAVSO VSX / SIMBAD | 0 | lm0012m17224 at ~2.8″ | Same LPV neighbor (P = 72.809513 d) |
| MACHO / ASAS-SN | 0 | None within 2.0″ | No short-period match in 5.0″ cone |
| VISTA VMC DR6 (YJKs) | 0 | Infrared source at 2.82″ | Counterpart to OGLE-LMC-LPV-45339 |

Table 2 confirms that WFI01-820 has zero cataloged counterparts within 2.0″ and zero matching short periods within 5.0″. The nearby sources show that the object lies in a crowded scene: WFI01-820 sits 2.51″ from Gaia DR3 4657986350039991936 and 2.76″–2.82″ from the luminous evolved long-period variable OGLE-LMC-LPV-45339 (EROS-2 lm0012m17224), alongside three faint scene neighbors modeled inside our Dataset Q stamps. At this separation, ground-based photometry can be affected by the wings of a bright giant’s PSF. Roman's 0.11″ pixel⁻¹ focal plane separates OGLE-LMC-LPV-45339 by 25.1 native pixels from WFI01-820 (and by at least 2.75″ from all three modeled close scene stars, none of which favored the 1.591 hr model in Table 1).

## 5. Multiband Spectral Slope and LMC Period–Luminosity Test

### 5.1 Dataset Q Fluxes and Temperature Constraints

Combining the qualified WFI11 and WFI01 cutouts yields four multiband detections above 3σ (Table 3, Panel A). In F062, WFI11 provides a 3.09σ detection (27.82 ± 9.00 μJy, AB = 20.289 ± 0.351 mag), and two DQ-flagged core pixels prevented a measured flux in the WFI01 retry stamp. In F213, independent extractions on WFI11 (4.94 ± 0.55 μJy) and WFI01 (6.22 ± 1.12 μJy) agree within 1.03 combined standard errors, combining to 5.58 ± 0.64 μJy (AB = 22.034 ± 0.125 mag). In F158, the PSF-subtracted weighted 3-pixel scene aperture gives 15.18 ± 2.67 μJy, while an independent 3–4 to 6 pixel growth-curve aperture check yields 11.05 ± 1.51 μJy (a 1.35σ difference retained explicitly in our sensitivity budget).

Incorporating a 0.060 mag per-band non-simultaneous pulsation phase allowance, WFI01-820 exhibits strongly blue optical-to-near-infrared colors of F062 − F213 = −1.74 ± 0.38 AB mag and F106 − F213 = −1.38 ± 0.19 AB mag (the latter anchored by the 9.8σ F106 detection and independent of F158). Fitting blackbody continua across filter pivot wavelengths places the unreddened minimum near 12,400 K (χ² = 5.58 for 2 degrees of freedom), with 6,500–8,500 K A/F-star temperatures lying only Δχ² ≈ 2 higher. Crucially, cool atmospheres at or below 4,500 K yield minimum χ² = 41.79 even under free positive reddening, disfavoring a cool M-dwarf eclipsing pair (e.g., Nefs et al. 2012).

**Table 3. Dataset Q Photometry and Synthetic LMC δ Scuti Period–Luminosity Comparison for WFI01-820**

| Panel A: Filter (effective wavelength) | Detector(s) | Qualified Stamps | Flux (μJy) | AB Magnitude | Extraction Notes |
| --- | --- | --- | --- | --- | --- |
| F062 (0.62 μm) | WFI11 | 1 | 27.82 ± 9.00 | 20.289 ± 0.351 | WFI01 retry masked (2 flagged core pixels) |
| F106 (1.06 μm) | WFI01 | 1 | 19.81 ± 2.03 | 20.658 ± 0.111 | 481 × 481 local-PSF retry (9.76σ) |
| F158 (1.58 μm) | WFI01 | 1 | 15.18 ± 2.67 | 20.947 ± 0.191 | Growth-curve aperture check: 11.05 ± 1.51 μJy |
| F213 (2.13 μm) | WFI11, WFI01 | 2 | 5.58 ± 0.64 | 22.034 ± 0.125 | WFI11 (4.94 ± 0.55) vs. WFI01 (6.22 ± 1.12): 1.03σ |

| Panel B: Optical PL Diagnostic (P = 0.066290 d) | OGLE LMC Fundamental Ridge | OGLE LMC First-Overtone Ridge | 4-Band CALSPEC Fit (Vega mag) | 4-Band Blackbody Fit (Vega mag) | Range Across All 6 Scenarios |
| --- | --- | --- | --- | --- | --- |
| Dereddened I₀ (mag) | 20.553 | 20.242 | 19.98 (−0.12 / +0.18) | 19.82 (−0.13 / +0.14) | 19.79–19.98 |
| Dereddened V₀ (mag) | 20.933 | 20.539 | 19.92 (−0.12 / +0.42) | — (~2.2σ bright) | 19.80–20.21 |
| Wesenheit Wᵢ = I − 1.55(V − I) (mag) | 20.051 | 19.652 | 19.98 (−0.19 / +0.19) | — | 19.58–19.98 |

Note. Panel A uncertainties precede the 0.060 mag non-simultaneous phase allowance (F087, F129, F146, and F184 were not retried at 481 × 481 pixels). Panel B ridges come from Table 2 of Soszyński et al. (2023) using local OGLE-IV red-clump reddening E(V − I) = 0.048 mag (effective prior width 0.095 mag; Skowron et al. 2021).

### 5.2 Synthetic LMC δ Scuti Period–Luminosity Assessment

To test whether WFI01-820's absolute flux scale at P = 0.06628994 d matches an LMC pulsator, we retrieved an 8′ cone of the OGLE-IV red-clump reddening map (Skowron et al. 2021). The nearest cell (25.4″ away) gives E(V − I) = 0.048 mag (34-percentile widths 0.087/0.090 mag; 14-cell RMS within 3′ of 0.011 mag; adopted nonnegative prior width 0.095 mag). Integrating blackbody grids, five STScI CALSPEC A- and F-star templates, and F062–F106 optical slope interpolations through SVO Roman, Bessell V/I, and instrumental OGLE-IV V/I responses under Cardelli et al. (1989) extinction (Rᵥ = 2.5, 3.1, 3.7, plus a 0.05 mag per-band conversion allowance) yields the synthetic Vega-system magnitudes in Table 3 (Panel B).

In the extinction-insensitive Wesenheit index Wᵢ, all six modeling scenarios (19.58–19.98 mag) fall within two combined standard deviations of the Soszyński et al. (2023) LMC fundamental (20.051 mag) and first-overtone (19.652 mag) ridges. The four-band CALSPEC fit gives I₀ = 19.98 (−0.12 / +0.18) mag, lying 0.27 mag brighter than the first-overtone ridge—well within the ~0.20 mag intrinsic ridge dispersion and measurement uncertainty. Substituting the growth-corrected F158 flux (11.05 μJy), widening the dust prior, or swapping Bessell for OGLE-IV filter curves shifts median I₀ by at most 0.02 mag and Wᵢ by less than 0.03 mag. The absolute scale and the optical color remain sensitive to the assumed spectrum and the marginal F062 point. The data leave the pulsation mode and LMC membership open.

## 6. Search for Secondary Pulsation Modes and Completeness Bounds

Double-mode LMC δ Scuti stars pulsating simultaneously in the fundamental (F) and first-overtone (1O) radial modes cluster tightly around P₁O / P_F = 0.755–0.785 (Soszyński et al. 2023). Using the 241 continuous-segment measurements from the discovery run (fitted P₁ = 1.57879 hr; 1.45% residual RMS after subtracting P₁, its first harmonic, and a frequency-uncertainty derivative term per segment) and the 114 disjoint follow-up measurements (fitted P₁ = 1.59341 hr; 1.41% residual RMS), we executed an orthogonalized prewhitened search across both canonical radial-mode windows—1.201–1.249 hr (if 1.591 hr is F) and 2.027–2.107 hr (if 1.591 hr is 1O)—plus an exploratory 0.70–4.00 hr band, calibrating search-adjusted significance via 25-minute block-residual sign flips (Table 4).

**Table 4. Prewhitened Secondary-Mode Search and Injection-Recovery Power on WFI01-820**

| Panel A: Frequency Window | Original Peak (hr) | Original Search-Adjusted p (Cutoff 0.05) | Independent Peak (hr) | Independent Locked-Period p (Cutoff 0.025) | Disposition |
| --- | --- | --- | --- | --- | --- |
| Candidate 1O (1.201–1.249 hr) | 1.24890 | 0.131 | 1.24890 (1.266 unclipped) | 0.040 | Unconfirmed (boundary + gain sensitive) |
| Candidate F (2.027–2.107 hr) | 2.10723 | 0.212 | 2.10723 | 0.497 | Null |
| Exploratory (0.70–4.00 hr) | 0.97699 | 0.316 | 1.26975 | 0.063 | Null |

| Panel B: Injected Secondary Semi-Amplitude | Independent Scan Recovery (1.201–1.249 / 2.027–2.107 hr) | Original-to-Independent Transfer Recovery (1.201–1.249 / 2.027–2.107 hr) |
| --- | --- | --- |
| 0.25% | 93 / 512 (18.2%) / 85 / 512 (16.6%) | 16 / 512 (3.1%) / 11 / 512 (2.1%) |
| 0.50% | 348 / 512 (68.0%) / 324 / 512 (63.3%) | 219 / 512 (42.8%) / 200 / 512 (39.1%) |
| 1.00% | 512 / 512 (100.0%) / 512 / 512 (100.0%) | 512 / 512 (100.0%) / 511 / 512 (99.8%) |

No secondary oscillation frequency is confirmed. Although the 1.201–1.249 hr scan nominated a peak pinned to its upper boundary at 1.24890 hr (P₂ / P₁ = 0.785; independent differential amplitude 0.43 ± 0.23 percentage points, raw 0.29 ± 0.21 percentage points), it failed the discovery threshold (p = 0.131), shifted to ~1.266 hr when the window edge was removed, coincided with spectral-window sidelobes and a p = 0.002 feature in nearby star 806, and declined to 0.30 ± 0.25 percentage points (p = 0.27) on 112 shared visits once conditioned on neighbor 806 and ensemble gain. Injecting 512 block-resampled synthetic signals per amplitude and window demonstrates 99.8%–100% end-to-end discovery-to-confirmation transfer completeness at 1.00% semi-amplitude (and ~40% at 0.50%), showing high sensitivity to a steady F146 signal at that amplitude in the tested radial-mode windows. Weaker modes remain possible.

### 6.1. Visit-disjoint check of the 1.249 hr feature

A subsequent follow-up used 305 previously unused WFI01 cutouts from the same November 30 observing block, interleaved with the earlier timing sample. The cadence was verified before acquisition. After quality cuts, 290 visits spanned 15.55 hr and 12.45 cycles at the locked period. Fitting frame gain and the measured light curve of neighbor 806 gave a 1.249 hr semi-amplitude of 0.18 ± 0.15 percentage points (block-null p = 0.186). The same test recovered 1,011 of 1,024 injected stable signals at 0.45% semi-amplitude and 803 of 1,024 at 0.30%. The locked feature remained unconfirmed on the new visits.

## 7. Conclusions

1. Out-of-sample confirmation in a crowded evolved-star neighborhood: WFI01-820 is an uncataloged periodic variable at (α, δ) ICRS = (80.374084443°, −69.532266847°) whose 1.59096 hr modulation repeats across 9.77 independent cycles on WFI01 at 4.16 ± 0.27% semi-amplitude (p = 1.22 × 10⁻⁴). Separated by 2.76″ (25.1 native Roman pixels) from the luminous long-period variable OGLE-LMC-LPV-45339 and 2.51″ from a Gaia DR3 neighbor, it exemplifies the crowded-field short-period population unlocked by Roman's 0.11″ pixel⁻¹ resolution.
2. Physical classification and remaining degeneracies: Indistinguishable alternating minima at 3.18192 hr (ΔBIC = +16.94), a blue four-band optical-to-2.13 μm continuum (F106 − F213 = −1.38 ± 0.19 AB mag) disfavoring cool M-dwarf pairs, and synthetic Wesenheit magnitudes (Wᵢ = 19.58–19.98 mag) compatible with both Soszyński et al. (2023) LMC ridges favor a δ Scuti-like interpretation. The secondary-mode searches yielded no confirmed additional period. Because WFI01-820 lacks a Gaia DR3 parallax and single-mode photometry cannot formally exclude an equal-minima binary composed of warmer stars, radial-velocity or multi-epoch color follow-up is warranted to fix its definitive subtype and distance.
3. Operational guidelines for Roman cutout follow-up: Five-minute cadence thinning reduced Dataset M archive byte-range traffic to 1.21 GB without losing phase resolution across 12 orbital bins, while larger Dataset Q cutouts of 481 × 481 pixels provided more local reference stars for this source.

## Data and Code Availability

Roman WFI Level 2 commissioning exposures are publicly available through [MAST](https://mast.stsci.edu/) as part of [Datasets M and Q](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets) (program IDs 1018 and 1006). The [derived measurements](files/measurements.json) and [F146 light curves](files/light_curves.csv) are published with this manuscript. The SQLite analysis records cover runs 78–97. The checksum-verified working archives contain cutout receipts, source photometry, catalog queries, period–luminosity comparisons, and injection results. The [repository](https://github.com/Aeterna-Data-AI-ML-Research/roman-lmc-variables) holds the manuscript and the published derived data. Analysis used a pinned Docker image with a 1.5-CPU limit, 2 GiB memory and memory-plus-swap limits, and one numerical thread. The offline stages ran with networking disabled.

## References

- [Cardelli, Clayton, & Mathis (1989), ApJ, 345, 245](https://doi.org/10.1086/167900)
- [Gaia Collaboration et al. (2023), A&A, 674, A1](https://doi.org/10.1051/0004-6361/202243940)
- [Kim et al. (2014), A&A, 566, A43](https://doi.org/10.1051/0004-6361/201323252)
- [Nefs et al. (2012), MNRAS, 425, 950](https://academic.oup.com/mnras/article/425/2/950/1201698)
- [Skowron et al. (2021), ApJS, 252, 23](https://doi.org/10.3847/1538-4365/abcb81)
- [Soszyński et al. (2023), Acta Astronomica, 73, 105](https://doi.org/10.32023/0001-5237/73.2.1)
