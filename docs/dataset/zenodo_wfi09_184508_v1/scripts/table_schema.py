"""Units and meanings for the WFI09 release CSV fields."""
import csv
from pathlib import Path


def definitions(names, unit):
    return {name: (unit, description) for name, description in names.items()}


TEXT = definitions({
    "visit": "Roman visit identifier. Read as a string to preserve initial zeroes.",
    "clean_visit": "Visit supplying originally usable pixels.",
    "donor_visit": "Visit supplying the imposed bad-core mask.",
    "product": "Archived parent Roman Level 2 product filename.",
    "program_id": "Roman commissioning program identifier.",
    "detector": "Roman WFI detector identifier.",
    "filter": "Roman WFI filter identifier.",
    "source": "Internal Roman target identifier.",
    "source_id": "Internal Roman scene component identifier.",
    "cohort": "Acquisition cohort defined in the README.",
    "sample": "Original discovery or targeted holdout sample designation.",
    "model": "Native-pixel fit variant.",
    "method": "Archived photometric extraction or calibration method.",
    "component": "Scene component label. The first component in the archive is the target.",
    "block": "Observation block identifier.",
    "group": "Flux-extrema group or comparison-star calibration partition.",
    "status": "Archived acquisition, photometry, or execution status.",
    "reason": "Archived explanation of the status.",
    "ab_mag_error_origin": "Archived uncertainty or propagation through AB magnitude from the same flux error.",
    "dither": "Dataset Q alternate-pointing label.",
    "comparison": "Local comparison-star identifier.",
    "format": "Native file representation. npz_row indexes an array in the named NPZ.",
    "bundle_path": "Path within the full release.",
    "parent_cloud": "Archived cloud host and object path for the parent product.",
    "parent_etag": "Archived parent HTTP entity tag.",
    "sha256": "SHA-256 of the packaged file.",
    "source_pack_sha256": "SHA-256 of the upstream multi-source pack from which the target was extracted.",
    "header_sha256": "SHA-256 of the original ASDF header byte prefix.",
    "id": "Original SQLite run identifier within the archive.",
    "job": "Original SQLite job name.",
    "archive": "Original archive key used alongside the SQLite ID.",
}, "text")

COLUMNS = TEXT | definitions({
    "utc": "Archived exposure start timestamp or Q timestamp as recorded by the acquisition.",
    "start_utc": "Roman calibrated exposure start.",
    "started_at": "Original SQLite run start.",
    "finished_at": "Original SQLite run finish.",
}, "UTC ISO 8601") | definitions({
    "width_px": "Cutout width.",
    "height_px": "Cutout height.",
    "local_dx_px": "Measured local registration shift along detector X.",
    "local_dy_px": "Measured local registration shift along detector Y.",
    "shift": "JSON-style pair of fitted native-pixel X and Y shifts.",
    "target_distance_px": "Distance from the target in native detector pixels.",
    "pixel_phase_distance": "Distance between clean and donor pointing phases.",
}, "pixel") | definitions({
    "dx": "Fitted target X displacement.", "dy": "Fitted target Y displacement.",
    "neighbor_dx": "Fitted neighbor X displacement.", "neighbor_dy": "Fitted neighbor Y displacement.",
}, "reference pixel") | definitions({
    "mjd_start_utc": "Calibrated exposure start as Modified Julian Date.",
}, "day (MJD UTC)") | definitions({
    "exposure_seconds": "Effective exposure length.",
}, "s") | definitions({
    "elapsed_hours": "Elapsed time on the WFI08 reduction's relative clock.",
}, "h") | definitions({
    "ra_deg": "ICRS right ascension.", "dec_deg": "ICRS declination.",
}, "degree") | definitions({
    "separation_arcsec": "Scene component separation from the target.",
}, "arcsec") | definitions({
    "flux_microjy": "Recorded F-nu estimate, including a sub-threshold estimate where available.",
    "error_microjy": "Paired one-sigma flux uncertainty.",
    "upper_3sigma_microjy": "Archived three-sigma upper limit.",
    "core_floor_microjy": "PSF-core systematic uncertainty contribution.",
    "psf_split_microjy": "Flux difference attributable to independent PSF training splits.",
}, "uJy") | definitions({
    "ab_mag": "AB-system apparent magnitude.", "ab_mag_error": "Paired magnitude uncertainty.",
}, "mag (AB)") | definitions({
    "flagged_core_pixels": "Native nonzero-DQ pixels in the recorded target core.",
    "core_calibrators": "Comparison stars available to the core error estimate.",
    "newly_masked_pixels": "Pixels added to the mask by applying a donor pattern.",
    "masked_core_pixels": "Masked native pixels in the WFI08 target core.",
    "usable_core_pixels": "Unmasked native pixels in the modeled WFI08 core.",
    "comparison_stars": "Comparison stars contributing to the visit gain.",
    "visits": "Number of exposures represented by the summary.",
    "measured_visits": "Number of usable scene measurements.",
    "strict_visits": "Visits passing the strict-core fit.",
    "paired_visits": "Visits with both wing and core fits.",
}, "count") | definitions({
    "usable": "Fit is usable under the archived scene rule.",
    "accepted": "Original mask-replay measurement accepted.",
    "wing_accepted": "Fixed-wing mask-replay measurement accepted.",
    "target_fit": "The target centroid solution passed the archived fit check.",
    "neighbor_fit": "The neighbor centroid solution passed the archived fit check.",
}, "boolean") | definitions({
    "paired_flux_change_pp": "Paired flux change relative to the clean fit.",
    "wing_paired_flux_change_pp": "Fixed-wing paired flux change relative to the clean fit.",
    "neighbor_semiamplitude_relative_target_pp": "Neighbor modulation relative to the target median.",
}, "percentage point") | definitions({
    "row_index": "Zero-based native array row index, shared by data, err, dq, origins and visit.",
    "core_dq": "Roman native data-quality bitfield in the fitted core.",
    "relative_f146_flux": "Publication flux divided by the median accepted WFI09 scene rate.",
    "relative_f146_error": "Formal uncertainty on the same median-normalized scale.",
    "psf_support": "Fraction of the modeled PSF supported by the pixels.",
    "alternate_response": "Modeled leakage response with an alternate PSF.",
    "phase_x": "Fractional detector X coordinate.",
    "phase_y": "Fractional detector Y coordinate.",
    "throughput": "Estimated aperture throughput.",
    "heldout_core_floor_fraction": "Fractional PSF-core systematic floor from held-out stars.",
    "core_inflation": "Error inflation factor from core checks.",
    "full_scene_chi2": "Archived full-scene fit statistic.",
    "reduced_chi2": "Fit chi-square per degree of freedom.",
    "heldout_pixel_mse": "Mean squared error of the standardized held-out pixel residuals.",
    "chi2_gain": "Chi-square decrease from allowing the target centroid to move.",
    "median_in_frame_psf_fraction": "Median fraction of the modeled PSF in the scene.",
    "alt_response_q95": "95th percentile of the absolute alternate-PSF leakage response.",
    "projected_blend_fraction": "Predicted contaminating amplitude divided by the target amplitude.",
    "neighbor_coherent_score": "Square root of the nonnegative coherent fit improvement.",
    "visit_gain": "Relative wing-to-core throughput correction for the visit.",
    "raw_median": "Median uncalibrated wing/core flux ratio.",
    "static_median": "Median constant-gain wing/core flux ratio.",
    "visit_gain_median": "Median visit-gain calibrated wing/core flux ratio.",
    "static_relative_mad": "Relative median absolute deviation after constant gain calibration.",
    "visit_gain_relative_mad": "Relative median absolute deviation after visit gain calibration.",
    "strict_relative_mad": "Relative median absolute deviation of comparison strict-core flux.",
    "paired_wing_to_core_median": "Median paired wing/core flux ratio.",
    "two_component_wing_template_fraction": "Template retained in the two-component wing fit.",
    "expanded_reduced_chi2": "Reduced chi-square for the expanded scene.",
    "two_component_reduced_chi2": "Reduced chi-square for the two-component scene.",
}, "dimensionless")


def field(column, path):
    if column in ("flux", "flux_error", "effective_error") and path.name in {
        "centroid_extrema.csv", "target.csv", "neighbor_1252.csv",
    }:
        desc = "Archived gain-aligned scene flux." if column == "flux" else "Archived effective scene flux uncertainty."
        return "relative scene rate", desc
    if column in ("rate", "formal", "contamination", "flux", "flux_error", "strict_flux_median"):
        return "DN/s", {
            "rate": "Weighted native aperture rate.", "formal": "Propagated formal aperture rate uncertainty.",
            "contamination": "Modeled neighbor contribution to the aperture rate.",
            "flux": "Summed native aperture or fitted scene rate.", "flux_error": "Paired formal rate uncertainty.",
            "strict_flux_median": "Median strict-core comparison-star rate.",
        }[column]
    if column in COLUMNS:
        return COLUMNS[column]
    if column.endswith(("_flux", "_error")) and path.name.startswith("wfi08_"):
        description = "Paired one-sigma rate uncertainty." if column.endswith("_error") else "Fitted native rate."
        return "DN/s", description
    if column.endswith("_response") and path.name.startswith("wfi08_"):
        return "dimensionless", "Response to a synthetic source in this arm."
    raise ValueError(f"Missing data dictionary entry for {path.name}/{column}")


def schema_rows(root):
    for path in sorted(Path(root).rglob("*.csv")):
        if path.name.startswith(".") or "._" in path.parts:
            continue
        with path.open(newline="") as stream:
            for column in next(csv.reader(stream)):
                unit, description = field(column, path)
                yield dict(table=path.relative_to(root).as_posix(), column=column, unit=unit, description=description)
