# Roman LMC discovery graphics

Roman WFI commissioning data. All finder, difference, and color panels use calibrated pixels.

## Location map

![ICRS footprint map marking four sources and the full WFI09 discovery exposure](files/fig1_lmc_sky_and_detector_locations.png)

[Vector PDF](files/fig1_lmc_sky_and_detector_locations.pdf)

Panel A marks all four sources on the ICRS footprints for representative Dataset M pointings and the Dataset Q products displayed. WFI01-820 is at RA 80.3740844430°, Dec −69.5322668474°. Panel B shows the full 4088 × 4088 calibrated F146 science plane of visit `0101802001001001001` on WFI09 with its three source labels. Detector axes use zero-indexed pixels with centers at integer coordinates.

## Finder, difference images, and photometry

![Three-source finder, Dataset Q color, difference signal-to-noise, and photometry matrix](files/fig2_discovery_closeups_and_deblending.png)

[Vector PDF](files/fig2_discovery_closeups_and_deblending.pdf)

Finder images combine the nearest clean native pixels on a 51 × 51 reference detector grid using an inverse-variance weighted median. The gray finder borders mark areas beyond the cached native stamps for the two short-period candidates. The inner and outer rings have radii of 1.75 and 3.0 px. The 1″ bar uses the local east-axis scale. Difference maps subtract phase-model troughs from peaks within each acquisition. For 1272 they use measured flux extrema within each observing block. A mask-preserving registration propagates the contributing pixel variances. Adjacent map pixels are correlated and the displayed SNR is formal and per pixel.

The north-up Dataset Q panels use a common 0.11″/pixel grid, with east left. The Lupton RGB assigns F213/F129/F087 to red/green/blue. Gray pixels are masked. UL denotes a calibrated upper limit, DQ a flagged core, and QC another photometric qualification failure. Upper-limit channels show the observed pixels and may contain noise or nearby sources. The RGB rendering is a field view. The SED uses verified neighbor-subtracted flux measurements and upper limits.

| Source | ICRS RA (deg) | ICRS Dec (deg) | Discovery X (px) | Discovery Y (px) | Finder origin X, Y (px) | Usable F146 visits |
| --- | ---: | ---: | ---: | ---: | --- | ---: |
| WFI09-184508 | 80.2072814465 | -69.2161415990 | 1077.92251 | 2246.79108 | 1053, 2222 | 562 |
| WFI09-212287 | 80.2770853578 | -69.2379011939 | 599.07244 | 3281.36075 | 574, 3256 | 484 |
| LMC-1272 | 80.0887488638 | -69.2138438187 | 775.55689 | 838.95674 | 751, 814 | 42 |

The four reference stars are 198770, 216152, 221094, and 223189. Their ICRS positions and OGLE identifications are in [figure metadata](files/figure_metadata.json).

## WFI09-184508

![WFI09-184508 discovery card](wfi09-184508/files/card_WFI09_184508.png)

The target lies at local finder pixel (24.92251, 24.79108). Marked neighbors are VMC-558384934307 at 1.959″; VMC-558385741695 at 1.555″. The maximum formal difference-map pixel SNR within 1.5 px of the target is 24.64. The period fits and the Dataset Q quality labels retain the uncertainties of the underlying photometry.

## WFI09-212287

![WFI09-212287 discovery card](wfi09-212287/files/card_WFI09_212287.png)

The target lies at local finder pixel (25.07244, 25.36075). Marked neighbors are Roman-neighbor-1 at 0.909″. The maximum formal difference-map pixel SNR within 1.5 px of the target is 76.05. The period fits and the Dataset Q quality labels retain the uncertainties of the underlying photometry.

## LMC-1272

![LMC-1272 discovery card](lmc-1272/files/card_LMC_1272.png)

The target lies at local finder pixel (24.55689, 24.95674). Marked neighbors are 1252 at 0.474″. The maximum formal difference-map pixel SNR within 1.5 px of the target is 36.80. The period fits and the Dataset Q quality labels retain the uncertainties of the underlying photometry.
The two light-curve panels use separate time origins, block 1 at MJD 61361.67598699, block 2 at MJD 61373.97412916.

The worst calibrated WCS round-trip residual across 1,121 checks was 1.12e-09 px. The renderer refines the serialized inverse against the calibrated forward WCS. [Checksums](SHA256SUMS) · The SQLite ledger is in the verified local run at `outputs/roman-lmc-graphics/20261211T080254Z/progress.sqlite3`.

## WFI01-820

![Calibrated WFI01 F146 finder image of source 820 and its 1.591-hour phase fold](wfi01-820/files/card_WFI01_820.png)

The finder marks source 820, neighbor 806, and the long-period variable OGLE-LMC-LPV-45339. Flagged pixels in the bright star’s core are masked. The phase fold shows 114 usable visits from the independent timing sequence, repeated over two plotted cycles. [Discovery record](wfi01-820/README.md) · [Manuscript](wfi01-820/MANUSCRIPT_ROMAN_WFI01_SOURCE_820.md)

The [article finder](../../../site/images/wfi01-820-finder.png) shows a 96 × 54 native-pixel crop of the same calibrated WFI01/F146 product, `r0101802001001001081_0001_wfi01_f146_cal.asdf`. It uses a power-law stretch with exponent 0.4, masks nonzero `DQ`, and enlarges the native grid with nearest-neighbor interpolation. The clickable marker uses the product WCS at RA 80.3740844430°, Dec −69.5322668474°. The PNG metadata records the parent cutout checksum and marker position.

## Artist’s illustrations

The homepage discovery cards show the supplied still illustrations. The articles present the closer views and play the animations on request.

| Source | Still | Animation |
| --- | --- | --- |
| WFI01-820 | [JPEG](../../../site/images/wfi01-820-illustration.jpg) | [GIF](../../../site/images/wfi01-820-illustration.gif) |
| WFI09-184508 | [JPEG](wfi09-184508/files/illustration.jpg) | [GIF](wfi09-184508/files/illustration.gif) |
| WFI09-212287 | [JPEG](wfi09-212287/files/illustration.jpg) | [GIF](wfi09-212287/files/illustration.gif) |
| LMC-1272 | [JPEG](lmc-1272/files/illustration.jpg) | [GIF](lmc-1272/files/illustration.gif) |

## Reproduce

The WFI09 article finder panels show central crops of the verified F146 finder stacks. Sources 184508 and 212287 use 32 × 18 pixels within the stack coverage, and 1272 uses 48 × 27 pixels. The PNG metadata records the input checksum and marker position. `scripts/export_discovery_article_data.py` takes the sealed graphics checkpoint directory, the sealed two-source baseline directory, and an output directory. It also exports the recentered WFI09 light curves for sources 184508 and 212287 with archive timestamps and fluxes and formal errors divided by the median target flux. Use the same offline graphics dependencies and read-only inputs as the figure renderer.

Stage the hash-pinned Python 3.12 ARM64 graphics wheels listed in `config/roman-graphics-requirements.txt` under `tmp/roman-lmc-graphics/wheels/`. The render and verification containers install them offline into their private filesystems. All stages reuse the pinned science image with networking disabled, 1.5 CPU cores, a 2 GiB RAM and memory-plus-swap ceiling, one numerical thread, and read-only science inputs.

```bash
run=$(date -u +%Y%m%dT%H%M%SZ)
for stage in prepare render verify; do
  bash scripts/run_roman_lmc_graphics.sh "$stage" "$run" || exit 1
done
```
