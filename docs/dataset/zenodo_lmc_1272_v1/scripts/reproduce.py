"""Reproduce source-scoped timing, localization and color checks from the release."""
import argparse
from collections import Counter
import csv
from datetime import datetime
import hashlib
import json
from math import hypot
from pathlib import Path

import numpy as np


def rows(root, name):
    with (root / name).open(newline="") as stream:
        return list(csv.DictReader(stream))


def read(root, name):
    return json.loads((root / name).read_text())


def numeric_check(measured, archived):
    np.testing.assert_allclose(measured, archived, rtol=2e-7, atol=2e-8)


def phase_fit(table, periods, epoch):
    values = [(datetime.fromisoformat(r["utc"]), float(r["flux"]), float(r["flux_error"]), r["cohort"])
              for r in table if r["detector"] == "WFI09" and r["flux"] and r["flux_error"] and float(r["flux_error"]) > 0]
    time = np.array([(row[0] - epoch).total_seconds() / 3600. for row in values])
    flux = np.array([row[1] for row in values])
    error = np.array([row[2] for row in values])
    zero = np.median(flux)
    flux, error = flux / zero, error / zero
    groups = np.array([row[3] for row in values])
    cohort_columns = [groups == tag for tag in np.unique(groups)]
    nearby = (np.diff(time) * 3600 <= 300) & (groups[:-1] == groups[1:])
    difference = np.diff(flux) / np.hypot(error[:-1], error[1:])
    adjusted = error.copy()
    for group in cohort_columns:
        delta = difference[nearby & group[:-1]]
        if len(delta) >= 15:
            scale = 1.4826 * np.median(np.abs(delta - np.median(delta)))
            adjusted[group] *= max(scale, .05)
    phases = [2 * np.pi * time / period for period in periods]
    waves = [func(phase) for phase in phases for func in (np.sin, np.cos)]

    def fit(components):
        design = np.column_stack(cohort_columns + components) / adjusted[:, None]
        y = flux / adjusted
        beta = np.linalg.lstsq(design, y, rcond=None)[0]
        resid = y - design @ beta
        return beta, float(resid @ resid)

    _, chi_primary = fit(waves[:2])
    beta, chi_joint = fit(waves)
    amplitude = np.linalg.norm(beta[-len(waves):].reshape(-1, 2), axis=1)
    return {"visits": len(values), "semi_amplitudes": amplitude.tolist(), "second_delta_chi2": chi_primary - chi_joint}


def timed_summary(root):
    diag = read(root, "data/derived/mode_diagnostics.json")
    result = read(root, "data/derived/two_lead_results.json")
    native = rows(root, "data/timeseries/native_target.csv")
    aperture = rows(root, "data/timeseries/wcs_aperture.csv")
    epoch = min(datetime.fromisoformat(row["utc"]) for row in native if row["detector"] == "WFI09")
    variants = {"aperture": aperture}
    variants["wcs_native"] = [row for row in native if row["model"] == "wcs_native"]
    variants["recentered_native"] = [row for row in native if row["model"] == "locally_centered_native"]
    fitted = {}
    for mode, table in variants.items():
        measured = phase_fit(table, diag["periods_hours"], epoch)
        reference = diag["tests"][mode]["combined"]
        for key, value in measured.items():
            numeric_check(value, reference[key])
        fitted[mode] = measured
    adopted = result["aliases"][0]["period_hours"]
    band_summary = result["dataset_q"]
    return {"primary_alias_hours": adopted, "diagnostic_periods_hours": diag["periods_hours"], "fits": fitted,
            "q_expected": band_summary}


def centroid_summary(root):
    measurements = rows(root, "data/timeseries/target.csv")
    neighbors = rows(root, "data/timeseries/neighbor_1252.csv")
    target = {(r["visit"], r["model"]) for r in measurements}
    assert len(target) == 90 and target == {(r["visit"], r["model"]) for r in neighbors}
    assert {r["source_id"] for r in measurements} == {"1272"}
    extrema = rows(root, "data/derived/centroid_extrema.csv")
    archive = read(root, "data/derived/centroid_report.json")
    shifts = {}
    rng = np.random.default_rng(1272)
    for block, reference in archive["blocks"].items():
        vectors = [
            np.array([[float(r["dx"]) - float(r["neighbor_dx"]), float(r["dy"]) - float(r["neighbor_dy"])]
                      for r in extrema if r["block"] == block and r["group"] == group])
            for group in ("high", "low")
        ]
        high, low = vectors
        difference = high.mean(axis=0) - low.mean(axis=0)
        sampled = [v[rng.integers(0, len(v), (4096, len(v)))].mean(axis=1) for v in vectors]
        interval = np.quantile(sampled[0] - sampled[1], [.025, .975], axis=0)
        numeric_check(difference, reference["shift_ref_pixels"])
        numeric_check(interval, reference["bootstrap_interval_95"])
        shifts[block] = {"shift_ref_pixels": difference.tolist(), "bootstrap_interval_95": interval.tolist()}
    return {"scene_rows": len(measurements) + len(neighbors), "distinct_exposures": len({v for v, _ in target}),
            "differential_centroid": shifts}


def color_summary(root, expected):
    bands = {row["filter"]: row for row in rows(root, "data/multiband/bands.csv")}
    assert set(bands) == {"F062", "F087", "F106", "F129", "F146", "F158", "F184", "F213"}
    good = {k: v for k, v in bands.items() if v["status"] == "measured"}
    assert all(float(band["error_microjy"]) > 0 and float(band["ab_mag_error"]) > 0 for band in good.values())
    if expected:
        assert len(good) == expected["measured"]
        left, right = expected["color_filters"]
    else:
        left, right = "F106", "F158"
        assert len(good) == 6
    a, b = good[left], good[right]
    color = float(a["ab_mag"]) - float(b["ab_mag"])
    uncertainty = hypot(float(a["ab_mag_error"]), float(b["ab_mag_error"]))
    if expected:
        numeric_check(color, expected["color_ab"])
        numeric_check(uncertainty, expected["color_error"])
    return {"measured_bands": list(good), "color": f"{left}-{right}", "ab_color_mag": color,
            "formal_color_error_mag": uncertainty}


def pixel_summary(root):
    manifest = rows(root, "cutouts/manifest.csv")
    profile = read(root, "provenance/profile.json")
    if profile["profile"] == "full":
        for name in {row["bundle_path"] for row in manifest if row["format"] == "npz_row"}:
            selection = [row for row in manifest if row["bundle_path"] == name]
            with np.load(root / name, allow_pickle=False) as pack:
                assert len(pack["visit"]) == len(selection) == 438
                assert pack["data"].shape == pack["err"].shape == pack["dq"].shape
                offsets = pack["header_offsets"]
                raw = pack["header_bytes"]
                assert len(offsets) == len(selection) + 1 and len(raw) == offsets[-1]
                for row in selection:
                    i = int(row["row_index"])
                    assert row["visit"] == pack["visit"][i]
                    assert hashlib.sha256(raw[offsets[i]:offsets[i+1]]).hexdigest() == row["header_sha256"]
    return dict(Counter(str(row["program_id"]) for row in manifest))


def main(root):
    source = read(root, "provenance/build.json")["source"]
    replay = centroid_summary(root) if source == "LMC-1272" else timed_summary(root)
    replay["multiband"] = color_summary(root, replay.pop("q_expected", None))
    replay["native_rows_by_program"] = pixel_summary(root)
    return dict(source=source, **replay)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    print(json.dumps(main(args.root), indent=2, allow_nan=False))
