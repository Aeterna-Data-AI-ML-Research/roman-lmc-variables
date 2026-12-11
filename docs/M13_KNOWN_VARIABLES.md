# Published variables in the outer M13 patch

9 December 2026

No published variability was recovered. The patch contains no confirmed variable from Clement’s M13 catalog and no Gaia DR3 source flagged as variable. Gaia DR4 adds targets inside the patch. None of the Gaia matches has a single Roman measurement that passes the existing native-pixel PSF quality cuts, so the recovery fraction is undefined.

## Catalog coverage

The cross-match used the same 12 WFI14/F146 Level 2 images from program 1055, the 512 × 512 outer patch at reference detector coordinates `(3104, 224)`, and the archived local focus-aware PSF light curves. It reproduced the 945-source reference catalog, verified the positions of all 465 previously ranked sources, and checked the visit IDs and timestamps of all 11,340 archived measurements. [Local PSF](M13_LOCAL_PSF.md), [blind variability search](M13_VARIABLES.md)

Clement’s positions are J2000. Gaia DR3 and DR4 positions were propagated to the Roman reference epoch when both proper-motion components were available. The Gaia query used a 0.20° cone around the patch center. The reference GWCS assigned catalog entries to the full patch and the 22-pixel inset used for photometry. A light curve was assigned only if one detected counterpart lay within 0.35″ in the inset. The 0.10″ column shows how many matches remain with a tighter radius. [Clement’s M13 catalog](https://www.astro.utoronto.ca/gccat/cat/C1639p365), [Gaia DR3 variability](https://gea.esac.esa.int/archive/documentation/GDR3/Data_analysis/chap_cu7var/sec_cu7var_intro/ssec_cu7var_dataproducts.html), [Gaia DR4 variability](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu7var/sec_cu7var_intro/ssec_cu7var_dataproducts.html)

| Catalog group | Queried | In outer patch | In photometry inset | Unique Roman matches ≤0.35″ | Within 0.10″ |
| --- | ---: | ---: | ---: | ---: | ---: |
| Clement published variables | 39 | 0 | 0 | 0 | 0 |
| Clement possible variables | 21 | 0 | 0 | 0 | 0 |
| Gaia DR3 `VARIABLE` | 83 | 0 | 0 | 0 | 0 |
| Gaia DR4 `VARIABLE` | 17,249 | 51 | 42 | 13 | 9 |
| Gaia DR4 `POSSIBLE` | 5,446 | 32 | 29 | 13 | 10 |

Clement also had 15 positions labeled constant or possibly constant, all outside the patch. The nearest published Clement variable, V6, was 109.55″ from the patch edge. The nearest possible Clement variable, V74, was 4.45″ outside. All 12 WFI14 images geometrically cover 35 of the 39 published Clement variable positions elsewhere on the detector. This coverage check uses WCS geometry alone.

## Roman measurement quality

| Gaia DR4 group | Matched light curves | Matched source-visits | Flagged Roman core | Clean core, reduced χ² ≥ 15 | Usable |
| --- | ---: | ---: | ---: | ---: | ---: |
| `VARIABLE` | 13 | 156 | 95 | 61 | 0 |
| `POSSIBLE` | 13 | 156 | 104 | 52 | 0 |

Gaia’s `VARIABLE` flag indicates a pipeline result. All 51 `VARIABLE` entries in the patch have an empty published best class. All 51 have a `vari_summary` row, and zero appear in the 13 class-specific tables checked, including RR Lyrae, Cepheids, eclipsing binaries, and long-period variables. `POSSIBLE` is a separate general variability flag. Neither the tighter positional radius nor the original radius yields a usable Roman light curve. [Gaia DR4 catalog flag definitions](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu7var/sec_cu7var_intro/ssec_cu7var_dataproducts.html)

The recovery test requires six usable visits, uses the archived uncertainties for a weighted constant-flux fit, and can check a fixed catalog period when phase coverage supports it. The threshold is 1% with a Bonferroni correction across evaluable tests. Here both the constancy and fixed-period tests have zero eligible targets. The same Docker image reproduced the archived constancy p-value on source 21 to verify the calculation and verified the phase-coverage gate.

## Reproduction and audit

Run the [Docker commands](PROJECT_GUIDE.md#cross-match-published-variables-in-the-outer-m13-patch) with 1.5 CPU cores and 2 GiB of memory, with swap disabled. Only the catalog containers use the network. The offline run mounts all inputs read-only and reuses the existing Roman measurements. Its peak measured usage was 1.00 CPU core and 179.5 MiB of working memory.

`outputs/m13-known-variables/` contains `catalog_footprints.csv`, `known_variable_recovery.json`, `resources.csv`, and `progress.sqlite3`. The SQLite log records the query URLs, catalog and measurement checksums, footprint counts, and per-object quality counts. The first download attempt encountered a transient read-back failure after an atomic write to the Docker bind mount. Recording the checksum from the verified downloaded bytes resolved the retry. Run 2 fetched the catalogs, run 4 completed the final offline recovery test, and run 5 verified the Gaia DR4 class-specific flags. The SQLite integrity check returned `ok`.
