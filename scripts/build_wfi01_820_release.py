"""Build the WFI01-820 v1 deposit from the named, locally sealed archives."""
import argparse
from ast import literal_eval
import csv
import hashlib
import json
import math
from pathlib import Path, PurePosixPath
import re
import sqlite3
import zipfile

ROOT = Path(__file__).resolve().parents[1]
NAME = "zenodo_wfi01_820_v1"
TEMPLATE = ROOT / "docs/dataset" / NAME
IMAGE = "sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c"
ARCHIVES = {
    "q": ("source-820-q/20261212T024718Z", "78–82"),
    "timing": ("source-820-independent/20261212T030500Z", "83–86"),
    "catalogs": ("source-820-catalogs/20261212T034700Z", "87–90"),
    "pl": ("source-820-pl/20261212T041000Z", "91–92"),
    "modes": ("source-820-modes/20261212T050000Z", "93–94"),
}


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def safe_path(name):
    path = PurePosixPath(name)
    if path.is_absolute() or any(part.startswith(".") or part == "__pycache__" for part in path.parts):
        raise ValueError(f"Unexpected path: {name}")
    return path


def seal(folder):
    rows = dict(line.split("  ", 1)[::-1] for line in (folder / "SHA256SUMS").read_text().splitlines())
    for name, digest in rows.items():
        if sha(folder / safe_path(name)) != digest:
            raise ValueError(f"Upstream checksum mismatch: {folder / name}")
    return rows


def load(path):
    return json.loads(path.read_text())


def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def clean(value):
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, list):
        return [clean(v) for v in value]
    if isinstance(value, dict):
        return {k: clean(v) for k, v in value.items()}
    return value


class Release:
    def __init__(self, root):
        self.root = root
        self.sources = {}

    def write(self, name, data, origin):
        path = self.root / safe_path(name)
        path.parent.mkdir(parents=True, exist_ok=True)
        if path.exists():
            raise ValueError(f"Repeated release path: {name}")
        path.write_bytes(data)
        self.sources[name] = origin

    def copy(self, name, path, origin):
        self.write(name, path.read_bytes(), origin)

    def json(self, name, data, origin):
        self.write(name, (json.dumps(clean(data), indent=2, ensure_ascii=False, allow_nan=False) + "\n").encode(), origin)

    def csv(self, name, rows, fields, origin):
        import io
        stream = io.StringIO(newline="")
        writer = csv.DictWriter(stream, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
        self.write(name, stream.getvalue().encode(), origin)

    def finalize(self):
        rows = [{"path": name, "bytes": (self.root/name).stat().st_size, "sha256": sha(self.root/name), "origin": source}
                for name, source in sorted(self.sources.items())]
        self.csv("FILE_INVENTORY.csv", rows, ["path", "bytes", "sha256", "origin"], "Generated from release payload")
        self.write("SHA256SUMS", "".join(f"{sha(self.root/name)}  {name}\n" for name in sorted(self.sources)).encode(),
                   "Release fixity manifest")


def catalog_receipt_metadata(folder, hashes):
    for rel, digest in sorted(hashes.items()):
        if not rel.startswith("catalog_receipts/"):
            continue
        payload = load(folder/rel)
        # Record request metadata and fixity without relaying full catalog responses.
        metadata = {key: payload[key] for key in ("url", "request", "status") if key in payload}
        if re.search(r"(api[_-]?key|password|access[_-]?token|secret|authorization)[=:]", json.dumps(metadata), re.I):
            raise ValueError(f"Credential-shaped data in catalog request {rel}")
        body = payload.get("body", "")
        yield dict(archive_path=rel, sha256=digest, bytes=(folder/rel).stat().st_size,
                   response_body_sha256=hashlib.sha256(body.encode()).hexdigest(), **metadata)


def provenance(out, folders, manifests, full):
    rows = {name: {"archive_id": name, "sqlite_runs": None, "manifest_sha256": sha(folder/"SHA256SUMS"),
                   "manifest_entries": len(manifests[name])} for name, folder in folders.items()}
    for alias, (name, runs) in ARCHIVES.items():
        rows[name]["sqlite_runs"] = runs
        out.copy(f"provenance/manifests/{alias}.sha256", folders[name]/"SHA256SUMS", name+" upstream seal")
    out.json("provenance/archives.json", list(rows.values()), "Verified upstream SHA-256 manifests")
    last_name = ARCHIVES["modes"][0]
    ledger = folders[last_name]/"progress.sqlite3"
    with sqlite3.connect(f"{ledger.as_uri()}?mode=ro&immutable=1", uri=True) as db:
        db.row_factory = sqlite3.Row
        if db.execute("PRAGMA integrity_check").fetchone()[0] != "ok":
            raise ValueError("Source SQLite integrity check failed")
        runs = [dict(r) for r in db.execute("SELECT * FROM runs WHERE id BETWEEN 78 AND 94 ORDER BY id")]
        events = [dict(r) for r in db.execute("SELECT * FROM events WHERE run_id BETWEEN 78 AND 94 ORDER BY id")]
        schemas = [db.execute("SELECT sql FROM sqlite_master WHERE name=?", (table,)).fetchone()[0] for table in ("runs", "events")]
    if [r["id"] for r in runs] != list(range(78, 95)) or any("source_820" not in r["job"] for r in runs):
        raise ValueError("SQLite export is missing requested source-only runs")
    out.csv("provenance/sqlite_runs.csv", runs, list(runs[0]), last_name+" progress.sqlite3")
    out.json("provenance/sqlite_events.json", [dict(r, details=json.loads(r["details"])) for r in events],
             last_name+" progress.sqlite3, runs 78–94")
    if full:
        name = "provenance/source_runs_78_94.sqlite3"
        with sqlite3.connect(out.root/name) as db:
            db.execute("PRAGMA foreign_keys=ON")
            for schema, table, records in zip(schemas, ("runs", "events"), (runs, events), strict=True):
                db.execute(schema)
                placeholders = ",".join("?" for _ in records[0])
                db.executemany(f"INSERT INTO {table} VALUES({placeholders})", [tuple(r.values()) for r in records])
            if db.execute("PRAGMA integrity_check").fetchone()[0] != "ok" or db.execute("PRAGMA foreign_key_check").fetchone():
                raise ValueError("Filtered SQLite integrity check failed")
        out.sources[name] = last_name+" progress.sqlite3, runs 78–94"


def generate(out, args):
    folders = {name: args.archives/name for name, _ in ARCHIVES.values()}
    manifests = {name: seal(folder) for name, folder in folders.items()}
    q, timing, catalogs, pl, modes = (folders[ARCHIVES[k][0]] for k in ARCHIVES)
    full = args.profile == "full"
    provenance(out, folders, manifests, full)
    out.json("provenance/build.json", {"profile": args.profile, "source": "WFI01-820", "version": "1.0.0",
             "coordinate_frame": "ICRS", "ra_deg": 80.37408444303405, "dec_deg": -69.53226684743163,
             "archive_roots": list(folders), "pipeline_container_image_id": IMAGE, "sqlite_run_min": 78,
             "sqlite_run_max": 94, "pixel_profile_included": full}, "Release profile")
    for alias, rel, dest in [
        ("q", "coverage.json", "provenance/q_coverage.json"),
        ("q", "cutout_receipts.json", "provenance/q_cutout_receipts.json"),
        ("timing", "coverage.json", "provenance/timing_coverage.json"),
        ("timing", "cutout_receipts.json", "provenance/timing_cutout_receipts.json"),
        ("catalogs", "catalog_queries.json", "provenance/catalog_queries.json"),
        ("catalogs", "catalog_assessment.json", "data/derived/catalog_assessment.json"),
        ("q", "colors.json", "data/multiband/q_photometry_report.json"),
        ("timing", "independent_period_report.json", "data/derived/independent_period_report.json"),
        ("pl", "calibration_receipts.json", "provenance/calibration_receipts.json"),
        ("pl", "period_luminosity_report.json", "data/derived/period_luminosity_report.json"),
        ("modes", "second_mode_report.json", "data/derived/second_mode_report.json"),
        ("modes", "control_diagnostic.json", "data/derived/secondary_control_diagnostic.json"),
    ]:
        name = ARCHIVES[alias][0]
        if rel not in manifests[name]:
            raise ValueError(f"Unsealed release input: {rel}")
        out.copy(dest, folders[name]/rel, f"{name}/{rel}")
    out.json("provenance/catalog_receipt_metadata.json", list(catalog_receipt_metadata(catalogs, manifests[ARCHIVES["catalogs"][0]])),
             ARCHIVES["catalogs"][0]+"/catalog_receipts, request metadata and response digests")
    for folder, rel in [(catalogs, "catalog_neighbors.csv"), (pl, "period_luminosity_comparison.csv"),
                        (modes, "periodograms.csv"), (modes, "prewhitened_light_curves.csv"), (modes, "recovery.csv")]:
        rows = read_csv(folder/rel)
        out.csv("data/derived/"+rel, rows, list(rows[0]), f"{folder.relative_to(args.archives)}/{rel}")
    science_tables(out, args, q, timing, modes)
    pixel_manifest(out, q, timing, manifests, full)
    out.copy("cutouts/wfi01_820_finder_and_phase_fold.png",
             ROOT/"docs/discoveries/variable-stars/wfi01-820/files/card_WFI01_820.png", "Published WFI01-820 discovery card")
    for name in ("README.md", "zenodo_metadata.json", "CITATION.cff", "scripts/LICENSE",
                 "scripts/reproduce.py", "scripts/verify_release.py"):
        out.copy(name, TEMPLATE/name, "Versioned release documentation or offline code")
    out.finalize()


def science_tables(out, args, q, timing, modes):
    stellar_name = "stellar-search/20261212T020952Z"
    discovery_file = args.archives/stellar_name/"lc_wfi01-cadence_820.csv"
    source_hashes = load(modes/"second_mode_report.json")["input_sha256"]
    inputs = [discovery_file, timing/"independent_light_curves.csv", timing/"independent_period_report.json"]
    if any(sha(path) != source_hashes[path.name] for path in inputs):
        raise ValueError("Target light curves or timing report do not match modes evidence")
    out.json("provenance/discovery_input.json", {"archive_id": stellar_name, "source_file": discovery_file.name,
             "sha256": source_hashes[discovery_file.name], "source_seal_sha256": sha(discovery_file.parent/"SHA256SUMS")},
             "Modes run 93 original target input digest")
    data = read_csv(discovery_file)
    out.csv("data/timeseries/discovery.csv", data, list(data[0]), stellar_name+"/"+discovery_file.name)
    columns = ("visit detector utc mid_mjd elapsed_hours source role rate error relative_flux relative_error "
               "raw_relative_flux comparison_stars gain registration_stars dx_px dy_px target_x_px target_y_px target_masked_area").split()
    subsets = {"target": [], "neighbors_and_controls": []}
    for row in read_csv(timing/"independent_light_curves.csv"):
        masks = literal_eval(row.pop("target_masked_area"))
        row.update({f"target_masked_fraction_{label}px": value for label,value in zip(("3", "2p5", "3p5"),masks,strict=True)})
        row = {k:("" if v in ("nan","inf","-inf") else v) for k,v in row.items()}
        subsets["target" if row["role"] == "target" else "neighbors_and_controls"].append(row)
    for name, data in subsets.items():
        out.csv(f"data/timeseries/independent_{name}.csv", data, columns[:-1]+[
                "target_masked_fraction_3px", "target_masked_fraction_2p5px", "target_masked_fraction_3p5px"],
                ARCHIVES["timing"][0]+"/independent_light_curves.csv (scope-filtered and normalized nulls)")
    for name in ("independent_aperture_replay.csv", "radius_replay_checks.json", "discovery_checkpoint_target.csv",
                 "discovery_checkpoint_receipt.json"):
        path = args.replay/name
        out.copy(("provenance/" if name.endswith("json") else "data/timeseries/")+name, path,
                 "Offline extract or native-aperture replay from verified local checkpoints")
    color = load(q/"colors.json")
    fields = "filter status attempted detections flux_microjy error_microjy upper_3sigma_microjy ab_mag ab_mag_error dither_difference_sigma".split()
    out.csv("data/multiband/bands.csv", [dict(filter=band,**{k:v for k,v in data.items() if k in fields})
            for band,data in color["bands"].items()], fields, ARCHIVES["q"][0]+"/colors.json")
    fields = ["color", "ab_color", "measurement_error", "error_with_phase_scale"]
    out.csv("data/multiband/colors.csv", [dict(color=k,**v) for k,v in color["ab_colors"].items()], fields, ARCHIVES["q"][0]+"/colors.json")
    fields = ("product filter detector utc width_px height_px estimator status reason method flux_microjy error_microjy "
              "upper_3sigma_microjy ab_mag ab_mag_error ab_mag_error_origin four_pixel_flux_microjy "
              "four_pixel_flux_error_microjy aperture_reference_radius_px").split()
    widths = load(args.replay/"discovery_checkpoint_receipt.json")["q_widths_verified_from_asdf"]
    exposures = []
    for row in color["measurements"]:
        for estimator, result in [("adopted",row), ("scene_psf",row["psf_result"]), ("growth_curve",row["growth_result"])]:
            values = {k: result.get(k) for k in fields if k not in ("product","filter","detector","utc","width_px","height_px","estimator")}
            flux, error = values["flux_microjy"], values["error_microjy"]
            if values["ab_mag_error"] is not None:
                values["ab_mag_error_origin"] = "archived"
            elif values["ab_mag"] is not None and flux and flux > 0 and error is not None:
                values["ab_mag_error"] = 2.5 / math.log(10) * error / flux
                values["ab_mag_error_origin"] = "propagated_from_flux_error"
            exposures.append(dict(**{k:row[k] for k in ("product","filter","detector","utc")}, **values,
                                  width_px=widths[row["product"]], height_px=widths[row["product"]], estimator=estimator))
    out.csv("data/multiband/exposures.csv", exposures, fields, ARCHIVES["q"][0]+"/colors.json and cutout_receipts.json")


def pixel_manifest(out, q, timing, manifests, full):
    rows = []
    for alias, folder, pid in (("q",q,1006), ("timing",timing,1018)):
        archive = ARCHIVES[alias][0]
        for row in load(folder/"cutout_receipts.json")["attempts"]:
            name = row["product"]
            if not re.fullmatch(r"r\d{19}_\d{4}_wfi\d\d_f\d{3}_cal\.asdf", name) or row["status"] != "verified":
                raise ValueError(f"Invalid verified exposure: {name}")
            for kind, key in [("cutouts","sha256")]+([("headers","header_sha256")] if alias=="timing" else []):
                original = f"{kind}/{name}"
                if manifests[archive][original] != row[key]:
                    raise ValueError(f"Receipt and manifest disagree: {original}")
                destination = f"cutouts/{alias}/{kind}/{name}"
                if full:
                    out.copy(destination, folder/original, f"{archive}/{original}")
                rows.append(dict(product=name, program_id=pid, detector=row["detector"],
                                 filter=row.get("filter","F146"), utc=row["utc"], file_type="native_cutout" if kind=="cutouts" else "asdf_header_prefix",
                                 width_px=(row.get("width_px",241 if alias=="q" else 137) if kind=="cutouts" else None),
                                 height_px=(row.get("width_px",241 if alias=="q" else 137) if kind=="cutouts" else None),
                                 parent_url="https://"+row["cloud"], parent_etag=row["etag"],
                                 bytes=(folder/original).stat().st_size, sha256=row[key], archive_id=archive,
                                 archive_path=original, zip_path=destination, included_in_profile=full))
    if len(rows) != 250:
        raise ValueError("Unexpected number of verified cutouts and header prefixes")
    out.csv("cutouts/manifest.csv", rows, list(rows[0]), "Matched archive receipts and seals")


def make_zip(root, destination):
    with zipfile.ZipFile(destination, "x", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as archive:
        for path in sorted(root.rglob("*")):
            if path.is_file() and not path.is_symlink():
                name = safe_path(path.relative_to(root).as_posix())
                info = zipfile.ZipInfo(f"{root.name}/{name}", (2026,12,12,0,0,0))
                info.create_system = 3
                info.external_attr = 0o100644 << 16
                archive.writestr(info, path.read_bytes(), compress_type=zipfile.ZIP_DEFLATED, compresslevel=9)
    destination.with_suffix(".zip.sha256").write_text(f"{sha(destination)}  {destination.name}\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archives", type=Path, required=True)
    parser.add_argument("--replay", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--profile", choices=("full","repository"), required=True)
    parser.add_argument("--zip", type=Path)
    args = parser.parse_args()
    args.output.mkdir()
    generate(Release(args.output), args)
    # macOS may create AppleDouble metadata when writing to an external volume.
    for path in args.output.rglob("._*"):
        if path.is_file():
            path.unlink()
    if args.zip:
        make_zip(args.output, args.zip)


if __name__ == "__main__":
    main()
