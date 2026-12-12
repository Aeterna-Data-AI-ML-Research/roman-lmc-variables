# Roman Dataset M alert vetting and detector holdout

## Four alerts from the development replay

The audit used WFI01–03 for development. It matched samples inside each alerted transit window to nearby visits in the same observing segment with similar subpixel positions. It streamed 51-pixel native stamps from 98 distinct detector products and checked the archived visit identity, calibrated WCS header, object extent, ETag, and cutout SHA-256. No fresh detector data entered these checks.

Each depth below is a median of the paired out-minus-in aperture contrasts within a separate event. The aperture uses the native pixels and local planar sky without the phase-throughput correction. The difference centroid uses alignment only for localization. Positive depths correspond to dips. These are retrospective checks on the discovery visits.

| Detector and source | Corrected discovery depth | Native event depths | Interpretation |
| --- | ---: | --- | --- |
| WFI01 89455 | 1.14% | 0.42%, −0.05%, 0.11%, −0.21%, 0.02%, 0.04% | Mixed signs and no repeated native dip consistent with the alerted depth. The strongest evidence favors a phase-calibration artifact. |
| WFI01 102477 | 2.91% | −0.18%, −0.17%, 0.37%, 0.41% | The alerted depth is absent in native apertures, even though the signal repeats under several phase fits. A brighter Gaia source lies 1.50 arcsec away. The data do not identify that neighbor as the cause. |
| WFI01 89323 | 1.20% | −0.09%, 0.81%, 0.42% | The paired events are weaker and inconsistent. The difference centroid is about 0.46 pixels off the source. The signal is calibration-sensitive and its cause remains unresolved. |
| WFI03 80941 | 1.03% | 0.68%, 0.85%, 0.84% | Three positive native events and a difference centroid about 0.27 pixels from the target support a real dip. Independent variability confirmation and classification are pending. |

The Gaia DR3 and OGLE-IV queries returned successfully for all four coordinates. Gaia counterparts were found for all four targets. Neither queried variability table matched these targets within 2 arcsec. The native analysis used 10 pairs for WFI03 source 80941. These data constrain the apparent origin of its dips and do not establish a planet.

## Frozen test design

The development comparison reruns the same three fields and all covered 1% injection trials. The additional vet checks a candidate's ephemeris under a less flexible third-order phase fit. Each injected trial passes through both fixed linear aperture responses. A second tested option also required at least three events with positive half-sigma evidence and capped the fraction of positive evidence from any one event at 70%. The selection rule prefers the fewest unmodified alerts while retaining at least 90% of the original development recoveries. The strongest-recovery method is used if all tested rules fall below that retention floor.

| Development vet | Covered recoveries out of 362,460 | Recovery count relative to original | Vetted alerts out of 90 |
| --- | ---: | ---: | ---: |
| Original development replay | 265,192 | 100.0% | 4 |
| Alternate score at least 4.25 | 258,978 | 97.7% | 3 |
| Alternate score at least 4.25 plus event consistency | 255,324 | 96.3% | 3 |
| Alternate score at least 4.75 | 247,731 | 93.4% | 2 |
| Alternate score at least 5.5 | 219,108 | 82.6% | 1 |

The freeze selected the 4.75 alternate-calibration score. WFI01 source 102477 and WFI03 source 80941 still alerted under it. The independent native checks above show why a stable calibrated score can still need pixel-level follow-up. The SQLite freeze checkpoint records SHA-256 `8837cc089e854e7f14656809bd1579d19b371d9e88590f897557d53d498fa8e2` before the first WFI04 acquisition stage.

The independent fields are WFI04 and WFI05 on the sealed 438-visit Dataset M clock. Their target selection uses the original qualification image and quality cuts. Their local phase-calibration stars are separate from their scored targets. They are fit with the frozen model family and leave-one-reference-out loss. The search bank and primary thresholds, physical vetoes, and 1% native-pixel injection amplitudes are fixed. The holdout freeze records the source fingerprints, development evidence, algorithms, and detector IDs before either detector enters acquisition.

The two fields can test whether the method transfers to new stars. Even zero alerts among 60 controls gives a one-sided 95% upper bound of 4.87% under the binomial model. The release gate requires a larger control cohort.

## Verified WFI04 and WFI05 results

Both fields passed the pre-acquisition freeze check, full 438-visit coverage planning, and native-pixel subtraction parity. The nearest selected star to a prior field was 225.83 arcsec for WFI04 and 248.09 arcsec for WFI05. The two detected cohorts contributed 30 scored stars each. The original and frozen methods were tested on the same stars and transit windows.

| Detector | Median scatter before → after | Covered 1% blind recovery before → after | Recovery over all trials after | Raw alerts before → after | Vetted transit alerts before → after |
| --- | ---: | ---: | ---: | ---: | ---: |
| WFI04 | 4.02% → 0.57% | 336 → 115,850 / 120,949 (95.78%) | 81.54% | 0 → 2 | 0 → 0 |
| WFI05 | 0.64% → 0.49% | 87,929 → 90,429 / 120,881 (74.81%) | 63.65% | 3 → 5 | 1 → 1 |
| Combined | — | 88,265 → 206,279 / 241,830 (85.30%) | 72.59% | 3 → 7 | 1 → 1 |

The covered 1% recovery gate passed when pooling the two fresh fields. WFI05 recovered below 80% on its own. Supplied with the exact ephemeris, the frozen pipeline recovered 227,584 of the covered injections (94.11%). The combined apparent alert rate was 1/60 (1.67%) with a one-sided 95% upper bound of 7.66%. The alert gate remains open.

The alternate-calibration veto rejected WFI04 source 56004 and WFI05 sources 74682 and 119195. The earlier physical vetoes routed WFI04 source 58529 and WFI05 sources 117934 and 83636 to periodic review. Source 138024 on WFI05 survived both the original and frozen pipelines, with a period of 2.75 hours, duration of 30 minutes, and fitted depth of 0.48% after correction. The holdout report counts it as a vetted alert on an unmodified star.

An offline review of source 138024 used 18 matched pairs from its already archived pixels. Six native event depths ranged from −0.76% to +1.18%, with three dimmings, three brightenings, and a median of +0.10%. The review did not support a repeatable 0.48% depth. This was a post-freeze diagnostic, so the benchmark still counts the alert.

The offline verifier read back 1,888 detector archive files and checked both detectors' cleanup receipts, sealed source hashes, and SQLite integrity. The highest observed working-set memory during acquisition and analysis was about 474 MiB. The detector runs used the same certified Docker image and limits.

## Reproduce

Use the certified Docker image, the same 1.5 CPU/2 GiB limits and one numerical thread, and the continued APFS-backed SQLite ledger.

```sh
run=20261211T134603Z
vetting=20261211T231125Z
bash scripts/run_roman_lmc_detector_replay.sh acquire-alerts "$run" "$vetting"
bash scripts/run_roman_lmc_detector_replay.sh develop-vetting "$run" "$vetting"
bash scripts/run_roman_lmc_detector_replay.sh freeze-vetting "$run" "$vetting"
bash scripts/run_roman_lmc_frozen_holdout.sh "$run" "$vetting"
```

The holdout runner resumes only stages recorded under the exact same freeze SHA-256. Network access is permitted during pixel and catalog acquisition only. Development scoring and holdout scoring are offline. The live ledger is `/Volumes/RomanSweep/work/20261211T134603Z/progress.sqlite3`. The evidence and holdout outputs are in `/Volumes/RomanSweep/archives/detector-vetting/20261211T231125Z/`.
