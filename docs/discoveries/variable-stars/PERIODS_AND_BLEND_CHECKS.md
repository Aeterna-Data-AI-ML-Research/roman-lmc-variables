# Roman LMC sources 212287 and 184508

December 11, 2026. Follow-up used only cached Roman commissioning exposures and archived catalog results.

## Periods and blend checks

| Source | Usable WFI09 aperture visits | Strongest single period | Native-scene result | Nearby sources |
| --- | ---: | --- | --- | --- |
| 212287 | 491 of 579 | 10.067 h, 3.16% flux semi-amplitude | 10.066–10.075 h and 3.17–3.19% | Roman neighbor at 0.91″ |
| 184508 | 560 of 579 | 2.654 h, 0.99% flux semi-amplitude | 2.640–2.641 h alone. The joint two-period fit gives 2.641 h and 2.310 h. | VISTA VMC neighbors at 1.55″ and 1.96″ |

For 212287, the original and follow-up visits separately favor 10.00 h and 10.10 h and agree in phase to 0.022 cycles at the combined frequency. The WFI09 bootstrap spans 9.95–10.17 h for the central 95% of draws. The next separated period solutions, 7.84 h and 14.24 h, fit much worse. The tested model with a second harmonic at a doubled orbital period has a worse BIC. A nearly sinusoidal binary light curve could still leave orbital-period ambiguity.

The 62 usable WFI08 visits cover less than one 10-hour cycle. Their aperture phase is 0.11 cycles from the prediction, inside the extrapolated central 80% range of −0.23 to +0.21 cycles. The two native-scene fits show weak modulation and a different phase estimate. Joint fits favor 10.064 h, with nearby alternatives at 9.848 h and 10.289 h only about 5.7 in Δχ² worse. The early data are compatible with the WFI09 signal, and cross-detector phase coherence remains unresolved.

The 23.63-minute residual in 212287 has a 0.223% semi-amplitude in aperture photometry. It weakens to 0.066–0.085% in the two native-pixel fits and falls within the frequency resolution of the 23.42-minute ensemble pointing feature. A weak X-position feature is also present near that frequency. Treat the residual as likely pointing-related. [Pointing analysis](../../ROMAN_LMC_OFFLINE_REFINEMENT.md)

For 184508, the 2.29 h peak initially competed as a single-period solution. The joint fit resolves periods of 2.641 h and 2.310 h with semi-amplitudes of 0.91% and 0.82% in apertures and 0.98% and 0.89% in recentered native fits. The second signal appears in the original visits, the additional visits, and both chronological halves. Its aperture semi-amplitude is 0.83% in the original visits and 0.92% in the additional visits, with phases agreeing within 0.062 cycles. The two-period model improves the combined aperture χ² by 134 at fixed frequencies. The frequency-scan null reaches 1/385 and the fixed-frequency tests reach the same resolution floor on the splits. The frequencies were selected on the combined data, so these splits test consistency within WFI09. The period ratio is 0.875 and centroid modulation at the second frequency is consistent with noise. Two frequencies are better supported than a single cadence alias in this field.

Modeled contamination is too small to explain the signals. The alternate-PSF calculation projects the 0.91″ neighbor of 212287 into about 0.001% of the primary modulation. The two cataloged neighbors of 184508 together project into about 0.011% of the modeled modulation at either frequency. These are model-based estimates for the cataloged neighbors. The WFI09 data leave unresolved companions and shared detector effects possible.

## Dataset Q and classification

| Source | Measured bands | Upper limits | Color, AB | Interpretation |
| --- | --- | --- | --- | --- |
| 212287 | F062, F087, F129, F184, F213 | F106, F158 | F062 − F213 = −1.37 ± 0.33 mag | Blue periodic variable. The color and smooth 10-hour modulation leave the subtype open. |
| 184508 | F129, F213 | F062, F087, F106, F158, F184 | F129 − F213 = −0.35 ± 0.43 mag | Candidate multiperiodic pulsator. The two periods are compatible with δ Scuti variability. The color is consistent with a flat spectrum in these bands, and the available astrometry leaves LMC membership open. |

F146 is flagged in Dataset Q for both objects. Gaia DR3 provides a close blue optical counterpart for 212287 (BP − RP = 0.06 mag). The Gaia match for 184508 is at 0.023″ and lacks usable color, parallax, and proper motion in the cached results. The Q detections leave both precise subtypes and mode identifications open. [Cached catalog audit](../../ROMAN_WFI09_PHASE_AND_LEADS.md) · [Published LMC δ Scuti sample](https://arxiv.org/abs/2309.15147)

## Inputs and method

Dataset M supplies 438 original and 141 follow-up WFI09/F146 visits from November 29–30. The November 17 WFI08 stamps also cover 212287 in 216 visits. Source 184508 falls outside the verified early footprints. These are geometric visit counts. The photometry uses the visits with usable uncertainties and unflagged native pixels.

The primary period scan uses the archived WCS aperture light curves and separate flux zero points for the two late acquisitions. It searches 0.05–3 cycles per hour with the actual visit times and scales formal errors using adjacent-visit differences. The 30-minute block bootstrap reports period and phase sensitivity to correlated noise. Its intervals are conditional on the data and sinusoidal model. A global bootstrap test checks for residual modes and a two-harmonic model tests whether the light curve favors an orbital period twice the primary period.

The blend check fits each target, its Roman and distinct VISTA VMC neighbors, and a planar background directly to the native pixels. Two fits use WCS positions and locally recentered positions. An alternate PSF estimates how much measured neighbor variability could pass into the fitted target at the trial frequency. Stamp coverage limits which neighbors can be measured. The WFI08 scene uses separate empirical PSFs built from disjoint nearby stars in the cached cutouts.

The diagnostics stage jointly refines the primary and strongest residual frequency on the combined aperture curves. It then holds both frequencies fixed for the photometry variants, visit splits, position offsets, and neighbor scene components.

Dataset Q colors use archived neighbor-subtracted apertures, with the existing PSF-core error floor. The filters were observed at different times. Magnitudes and errors are in the AB system.

## Reproduce

Run the stages in order. The runner mounts the cached inputs read-only and reuses the same image offline with 1.5 CPU cores, 2 GiB RAM, a 2 GiB memory-plus-swap ceiling, and one numerical thread.

```bash
run=$(date -u +%Y%m%dT%H%M%SZ)
work="tmp/roman-lmc-two-leads/$run"
for stage in extract analyze diagnostics; do
  bash scripts/run_roman_lmc_two_leads.sh "$stage" "$run" || exit 1
  test "$(docker wait "$(cat "$work/$stage.container")")" = 0 || exit 1
done
```

The archive under `outputs/roman-lmc-two-leads/20261211T065959Z/` includes the fitted scene time series, period and color JSON, mode diagnostics, neighbor leakage table, resource samples, and SQLite stage ledger. All archived hashes matched `SHA256SUMS`, and the SQLite integrity check returned `ok`. The maximum sampled working set was 334 MiB and CPU use peaked at 0.98 cores across all stages.
