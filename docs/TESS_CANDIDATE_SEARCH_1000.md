# Frozen search on 1,000 fresh TESS stars

Apply the released catalog-aware transit search to a new discovery cohort of 250 stars per sector in TESS Sectors 2, 4, 7 and 8. Exclude the 1,280 original benchmark and reserved targets and the 300 stars from the preceding discovery search. Use the same archive order, FITS eligibility, native two-minute fitting, vetting, and catalog matching. [Previous candidate search](TESS_CANDIDATE_SEARCH_300.md) · [Frozen release](TESS_DISPOSITION.md#fresh-holdout-and-reserved-search)

Verify the release and all frozen model and catalog hashes before scoring. Use the unchanged limits of 1.5 CPU cores, 2 GiB memory, 2 GiB total memory plus swap, and one numerical-library thread. The acquisition stage uses up to 12 concurrent file requests. The offline scoring stage runs up to two target tasks and writes the individual measurements in 20-target SQLite transactions. The batches allow restart without rescoring completed targets when the manifest and release hashes match. The release test covered 1% injections over 0.8–5 days. This discovery sample has no injections or independent negative labels.

## Reproduce

Use the [300-star Docker commands](TESS_CANDIDATE_SEARCH_300.md#reproduce), with these substitutions.

- Set the work directory to `$PWD/tmp/tess-candidate-search-1000`.
- Use `data/tess-candidate-search-1000/` as the fresh data mount and `roman-tess-candidate-search-1000` as the image tag.
- Append `--per-sector 250 --previous-search tess-candidate-search` to both `acquire` and `search`.
- Reuse the earlier sector product index files in the acquisition output directory. Continue to mount the frozen `outputs/tess-disposition/` snapshots and gate for scoring.
- Keep the same workspace paths when resuming an interrupted run. The acquisition and search SQLite ledgers retain completed batches.

Archive the final search and acquisition outputs under `outputs/tess-candidate-search-1000/`. Separate unresolved leads from catalog-matched planets and from cataloged or physically vetoed false alerts.

## Results

| Frozen disposition | Stars |
| --- | ---: |
| Unresolved alerts sent to follow-up | **2** |
| Catalog-matched known planets | **1** |
| Catalog-matched false signals | **1** |
| Alerts rejected by physical vetting | **9** |
| No alert | 987 |

The search recovered **WASP-77 A b** (TIC 1129033, TOI 398.01) at 1.360205 days and 1.813% depth, with 15 supported events. The frozen catalog period was 1.360028 days. [Published TESS transit fit](https://ntrs.nasa.gov/api/citations/20220003072/downloads/Colon_A%20Uniform%20Search%20for%20Nearby%20Planetary.pdf#page=12)

TIC 279569718 matched a cataloged eclipsing binary. Each of the nine other frozen rejections had significant secondary dimming. The archived scores preserve every rejection reason.

### Follow-up of the two unresolved alerts

| TIC | Frozen fitted period | Depth | Supported events | Follow-up finding |
| --- | ---: | ---: | ---: | --- |
| 404804908 | 2.206945 d | 0.866% | 8 | The published binary period is 4.41408941 d. Its primary and secondary eclipse times agree with alternating events in the frozen fit within 1.60 and 0.87 minutes. The search detected the binary at half its orbital period. |
| 7429754 | 2.264161 d | 0.310% | 4 | This star is a published slowly pulsating B star. A multi-frequency model trained on out-of-transit cadences and selected on held-out out-of-transit blocks lowered validation scatter from 0.206% to 0.088%. At the fixed transit ephemeris, the fitted depth changed from 0.310% to −0.0025% (−0.16 sigma). The original difference image was displaced by 1.20 pixels. |

The follow-up left **no strong new planet lead** from this batch. Both candidates remain in the frozen output as unresolved, with separate supplemental evidence above. The binary period and eclipse times come from the published machine-readable catalog. [Justesen and Albrecht binary catalog](https://doi.org/10.3847/1538-4357/abefcd) · [Catalog row at VizieR](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J%2FApJ%2F912%2F123&TIC=404804908) · [Published classification of TIC 7429754](https://academic.oup.com/view-large/201375129)

The offline search completed in about four minutes and peaked at 156 MiB of working memory, within the unchanged Docker limits. The complete 1,000-target acquisition and scoring ledgers, the two follow-up checks, and the per-target CSV and JSON are in `outputs/tess-candidate-search-1000/`. The binary follow-up uses the archived catalog row. The archived pulsation script runs inside the same Docker image with the discovery data at `/data`, search output at `/search`, and the triage directory at `/output`. The target-pixel product is `tess2019006130736-s0007-0000000007429754-0131-s_tp.fits`, whose checksum is recorded in the pixel-acquisition database.
