"""Export WFI09 article finders and light curves from verified Roman checkpoints."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from PIL import Image, PngImagePlugin


SOURCES = {"wfi09-184508": "184508", "wfi09-212287": "212287", "lmc-1272": "1272"}


def verified(path, expected):
    with path.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != expected:
            raise ValueError(f"Checksum mismatch: {path}")
    return path


def write_finder(array, target_xy, checksum, source, output):
    x, y = target_xy
    width, height = (48, 27) if source == "1272" else (32, 18)
    x0, y0 = round(x) - width // 2, round(y) - height // 2
    crop = array[y0:y0 + height, x0:x0 + width]
    valid = np.isfinite(crop)
    if crop.shape != (height, width) or not valid[round(y) - y0, round(x) - x0]:
        raise ValueError(f"Invalid finder crop for source {source}")
    low, high = np.percentile(crop[valid], (25, 99.7))
    if high <= low:
        raise ValueError(f"Finder has no display contrast for source {source}")
    level = np.clip((crop[valid] - low) / (high - low), 0, 1) ** 0.42
    image = np.empty((*crop.shape, 3), dtype=np.uint8)
    image[:] = (10, 17, 30)
    image[valid] = np.rint(np.array([15, 23, 36]) + level[:, None] * np.array([221, 221, 219])).astype(np.uint8)
    position = (100 * (x - x0 + .5) / width, 100 * (1 - (y - y0 + .5) / height))
    metadata = PngImagePlugin.PngInfo()
    metadata.add_text("Source", f"Roman WFI09 F146 registered finder stack, source {source}")
    metadata.add_text("Input SHA-256", checksum)
    metadata.add_text("Marker position", f"{position[0]:.5f}% from left, {position[1]:.5f}% from top")
    metadata.add_text("Rendering", f"Crop origin {x0},{y0}; power-law display stretch; nearest-neighbor enlargement")
    Image.fromarray(image[::-1]).resize((960, 540), Image.Resampling.NEAREST).save(output, pnginfo=metadata, optimize=True)
    print(f"{source} finder marker: {position[0]:.5f}%, {position[1]:.5f}%")


def write_light_curve(archive, manifest, source, expected_visits, output):
    index, scene = f"{source}_scene_index.json", f"{source}_scenes.npz"
    events = json.loads(verified(archive / index, manifest[index]).read_text())["events"]
    with np.load(verified(archive / scene, manifest[scene])) as saved:
        rates = saved["rates"][:, 1, :, 0]
    usable = np.array([row["detector"] == "WFI09" for row in events]) & np.isfinite(rates).all(axis=1) & (rates[:, 1] > 0)
    if int(usable.sum()) != expected_visits or len({row["visit"] for row in events}) != len(events):
        raise ValueError(f"Unexpected light-curve visit count for {source}")
    median = np.median(rates[usable, 0])
    if median <= 0:
        raise ValueError(f"Nonpositive light-curve normalization for {source}")
    with output.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("cohort", "visit", "utc", "relative_f146_flux", "relative_f146_error"))
        for event, (flux, error) in zip(np.asarray(events)[usable], rates[usable] / median, strict=True):
            cohort = "original_wfi09" if event["origin"] == "original" else "additional_wfi09"
            writer.writerow((cohort, event["visit"], event["utc"], flux, error))
    print(f"{source} light curve: {expected_visits} visits")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("graphics", type=Path)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    checkpoints = json.loads((args.graphics / "checkpoints.json").read_text())
    inputs = verified(args.graphics / "figure_inputs.json", checkpoints["figure_inputs.json"])
    rows = json.loads(inputs.read_text())["sources"]
    lines = (args.baseline / "SHA256SUMS").read_text().splitlines()
    manifest = {name: checksum for checksum, name in (line.split("  ", 1) for line in lines)}
    arrays = "figure_panels.npz"
    with np.load(verified(args.graphics / arrays, checkpoints[arrays])) as data:
        for slug, source in SOURCES.items():
            directory = args.output / slug
            directory.mkdir(parents=True, exist_ok=True)
            row = rows[source]
            write_finder(data[f"{source}_finder"], row["finder_target_xy"], checkpoints[arrays], source, directory / "finder.png")
            if source != "1272":
                write_light_curve(args.baseline, manifest, source, row["usable_light_curve_visits"], directory / "light_curves.csv")


if __name__ == "__main__":
    main()
