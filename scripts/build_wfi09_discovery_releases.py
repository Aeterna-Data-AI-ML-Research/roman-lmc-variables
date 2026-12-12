"""Build and verify source-scoped Zenodo bundles from the WFI09 discovery archives."""
import argparse
import csv
from hashlib import sha256
from io import BytesIO
import json
from math import log
from pathlib import Path
import sqlite3
import zipfile

import asdf
import numpy as np

from build_wfi01_820_release import Release, load, make_zip, read_csv, safe_path, sha

SOURCES = {1272: ("lmc-1272", "LMC-1272"), 184508: ("wfi09-184508", "WFI09-184508"),
           212287: ("wfi09-212287", "WFI09-212287")}
BASE = "outputs/roman-lmc-two-leads/"
ARCHIVES = {
    "discovery": "docs/discoveries/variable-stars",
    "deposit": "tmp/roman-1272-release/dataset",
    "deposit-run": "outputs/roman-1272-release",
    "audit1272": "outputs/roman-audit-followup/source1272",
    "q1272": "outputs/roman-lmc-discovery",
    "aperture1272": "outputs/roman-lmc-discovery/offline-refinement",
    "phase": "outputs/roman-lmc-phase/20261211T054459Z",
    "original": "outputs/roman-lmc-holdout/20261211T044638Z",
    "followup": "outputs/roman-lmc-followup/20261211T052729Z",
    "scene": BASE + "20261211T065959Z",
    "audit": BASE + "20261211T072713Z",
    "strict": BASE + "20261211T124305Z",
    "wing": BASE + "20261211T125248Z",
    "calibration": BASE + "20261211T130820Z",
}
BUILD_IMAGE = "sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c"
SCIENCE_IMAGE = "sha256:e30b983ce15858ae8408e6eb3e730d16e1580c4f93fb8809b864e65acc5ec502"
BAND_FIELDS = ("filter product detector utc status reason flux_microjy error_microjy "
               "ab_mag ab_mag_error ab_mag_error_origin upper_3sigma_microjy flagged_core_pixels").split()
PIXEL_FIELDS = ("visit product program_id detector filter utc cohort format width_px height_px "
                "bundle_path row_index sha256 parent_cloud parent_etag source_pack_sha256 header_sha256").split()
LEDGER_REDACTION = "Shared event. Full payload retained in the upstream ledger."


def number(value):
    if isinstance(value, (float, np.floating)):
        return float(value) if np.isfinite(value) else None
    if isinstance(value, str) and value.strip().lower() in {"nan", "inf", "-inf", "none", "null", "--"}:
        return None
    return value


def table(out, name, rows, origin, fields=None):
    fields = fields or list(dict.fromkeys(key for row in rows for key in row))
    out.csv(name, [{k: number(v) for k, v in row.items()} for row in rows], fields, origin)


def paired_ab_error(row):
    result = dict(row)
    if number(row.get("ab_mag_error")) not in (None, ""):
        result["ab_mag_error_origin"] = "archived"
    elif number(row.get("ab_mag")) not in (None, "") and row.get("flux_microjy") and row.get("error_microjy"):
        flux, error = float(row["flux_microjy"]), float(row["error_microjy"])
        if flux > 0 and error > 0:
            result.update(ab_mag_error=2.5 / log(10) * error / flux,
                          ab_mag_error_origin="propagated_from_same_flux_error")
    return result


class Evidence:
    def __init__(self, root, release):
        self.root = root
        self.release = release
        self.hashes = {}
        self.checked = {}

    def get(self, group, name, external=None):
        directory = self.root / ARCHIVES[group]
        if group not in self.hashes:
            manifest = directory / "SHA256SUMS"
            self.hashes[group] = dict(line.split("  ", 1)[::-1] for line in manifest.read_text().splitlines())
        path = external if external is not None else directory / safe_path(name)
        digest = self.hashes[group][name]
        if (group, name) not in self.checked:
            if sha(path) != digest:
                raise ValueError(f"Upstream checksum mismatch for {group}/{name}")
            self.checked[group, name] = dict(archive=group, path=name, sha256=digest, bytes=path.stat().st_size,
                                             fixity="upstream_manifest")
        return path

    def snapshot(self, group, name):
        path = self.root / ARCHIVES[group] / safe_path(name)
        self.checked[group, name] = dict(archive=group, path=name, sha256=sha(path), bytes=path.stat().st_size,
                                         fixity="snapshot_at_build")
        return path

    def json(self, group, name):
        return load(self.get(group, name))

    def copy(self, group, name, dest):
        self.release.copy(dest, self.get(group, name), f"{ARCHIVES[group]}/{name}")

    def write_provenance(self):
        for group in sorted(self.hashes):
            path = f"{ARCHIVES[group]}/SHA256SUMS"
            self.release.copy(f"provenance/manifests/{group}.sha256", self.root / path, path)
        self.release.json("provenance/evidence_index.json", sorted(self.checked.values(),
                          key=lambda row: (row["archive"], row["path"])), "Verified upstream manifest entries used")


def put_pixel(out, rows, payload, dest, origin, **meta):
    verified_hash = sha256(payload).hexdigest()
    if meta.pop("expected_sha256") != verified_hash:
        raise ValueError(f"Cutout receipt checksum mismatch for {dest}")
    with asdf.open(BytesIO(payload), lazy_load=True) as opened:
        science = opened["data"]
        if science.shape != opened["err"].shape or science.shape != opened["dq"].shape:
            raise ValueError(f"Inconsistent native arrays in {dest}")
        if "wcs" not in opened and "source_wcs" not in opened:
            raise ValueError(f"No native WCS in {dest}")
        height, width = science.shape
    out.write(dest, payload, origin)
    rows.append(dict(meta, bundle_path=dest, format="asdf", width_px=width, height_px=height, sha256=verified_hash))


def release_1272(out, ev, pixels):
    rows = read_csv(ev.get("deposit", "light_curves.csv"))
    if {x["source_id"] for x in rows} != {"1272", "1252"} or len(rows) != 180:
        raise ValueError("Unexpected 1272 scene membership")
    for source, file in (("1272", "target.csv"), ("1252", "neighbor_1252.csv")):
        table(out, "data/timeseries/" + file, [r for r in rows if r["source_id"] == source], "Sealed 1272 deposit light curves")
    ev.copy("deposit", "catalog_report.json", "data/derived/catalog_assessment.json")
    catalog_receipts = [ev.snapshot("audit1272", name) for name in (
        "eros2_periodic_0.ecsv", "gaia_dr3_sources_0.ecsv", "gaia_dr3_variables_0.ecsv",
        "macho_variables_0.ecsv", "ogle_iii_lpv_0.ecsv")]
    out.json("provenance/catalog_receipts.json", [ev.checked["audit1272", path.name] for path in catalog_receipts],
             "Hash and size of available single-target catalog results")
    ev.copy("deposit", "centroid_report.json", "data/derived/centroid_report.json")
    table(out, "data/derived/centroid_extrema.csv", read_csv(ev.get("deposit", "centroid_extrema.csv")), "Sealed 1272 deposit")
    scene = ev.json("deposit", "scene_manifest.json")
    ev.copy("deposit", "scene_manifest.json", "provenance/scene_manifest.json")
    for visit in scene["visits"]:
        path = ev.get("deposit", visit["cutout"])
        put_pixel(out, pixels, path.read_bytes(), "cutouts/dataset_m/" + path.name,
                  "Sealed 1272 64-pixel release cutout", visit=visit["visit"], product=visit["product"],
                  program_id=1018, detector="WFI09", filter="F146", utc=visit["start_utc"],
                  cohort=visit["sample"], expected_sha256=visit["cutout_sha256"])

    q = ev.get("q1272", "roman-lmc-1272-dataset-q-supplement.zip")
    with zipfile.ZipFile(q) as z:
        checks = dict(row.split("  ", 1)[::-1] for row in z.read("SHA256SUMS").decode().splitlines())
        for name, digest in checks.items():
            if sha256(z.read(name)).hexdigest() != digest:
                raise ValueError(f"Dataset Q supplement checksum failed for {name}")
        out.write("provenance/manifests/q1272-supplement.sha256", z.read("SHA256SUMS"), "Sealed Q ZIP")
        for dither, name in (("q-1272", "q_1272_manifest.json"), ("q-1272-retry", "q_1272_retry_manifest.json")):
            manifest = ev.json("q1272", name)
            ev.copy("q1272", name, "provenance/" + name)
            for band, row in manifest.items():
                member = f"{dither}/{band}.asdf"
                if row["cutout_sha256"] != checks[member]:
                    raise ValueError(f"Q manifest and supplement disagree for {member}")
                put_pixel(out, pixels, z.read(member), f"cutouts/dataset_q/{dither}/{row['product']}",
                          f"Sealed Q supplement {member}", visit=row["visit"], product=row["product"],
                          program_id=1006, detector=row["detector"], filter=band, utc=row.get("utc"),
                          cohort=dither, parent_cloud=row.get("cloud_object"), expected_sha256=checks[member])
    ev.copy("q1272", "q_1272_sed.json", "data/multiband/scene_psf_report.json")
    ev.copy("q1272", "q_1272_coverage.json", "provenance/q_coverage.json")
    exposures = read_csv(ev.get("aperture1272", "q1272_aperture_exposures.csv"))
    table(out, "data/multiband/exposures.csv", [paired_ab_error(row) for row in exposures],
          "Sealed neighbor-subtracted aperture photometry")


def archived_scene(out, ev, source):
    index = ev.json("scene", f"{source}_scene_index.json")
    ev.copy("scene", f"{source}_scene_index.json", "provenance/scene_index.json")
    with np.load(ev.get("scene", f"{source}_scenes.npz"), allow_pickle=False) as pack:
        rates, offset, transfer, support = (pack[k] for k in ("rates", "offset", "transfer", "support"))
    events, components = index["events"], index["components"]
    primary, neighbors = [], []
    for i, visit in enumerate(events):
        cohort = "wfi09_discovery" if visit["origin"] == "original" else "wfi09_additional" if visit["detector"] == "WFI09" else "wfi08_early"
        for j, model in enumerate(("wcs_native", "locally_centered_native")):
            for k, item in enumerate(components):
                flux, error = rates[i, j, :, k]
                row = dict(visit=visit["visit"], utc=visit["utc"], detector=visit["detector"], cohort=cohort,
                           model=model, component=item["label"], flux=flux, flux_error=error,
                           usable=bool(np.isfinite(flux) and np.isfinite(error) and error > 0),
                           alternate_response=transfer[i, j, k], psf_support=support[i, j, k],
                           local_dx_px=offset[i, 0], local_dy_px=offset[i, 1])
                (primary if k == 0 else neighbors).append(row)
    table(out, "data/timeseries/native_target.csv", primary, "Sealed native scene rates, errors and diagnostics")
    table(out, "data/timeseries/native_neighbors.csv", neighbors, "Nearby fitted components from the same native scenes")
    with np.load(ev.get("followup", "develop_flux.npz"), allow_pickle=False) as pack:
        target = pack["source"].tolist().index(source)
        arm = pack["arms"].tolist().index("wcs")
        original = dict(zip(pack["visits"].tolist(), pack["rates"][arm, :, :, target], strict=True))
    independent = {row["visit"]: row for row in read_csv(ev.get("phase", "lead_independent_lightcurves.csv"))
                   if int(row["source"]) == source}
    if set(original) & set(independent):
        raise ValueError("Source aperture cohorts overlap")
    aperture = []
    for visit in events:
        key = visit["visit"]
        row = independent.get(key, {})
        flux, error = original.get(key, (row.get("flux"), row.get("error")))
        cohort = "wfi09_discovery" if key in original else "wfi09_additional" if visit["detector"] == "WFI09" else "wfi08_early"
        aperture.append(dict(visit=key, utc=visit["utc"], detector=visit["detector"], cohort=cohort,
                             flux=flux, flux_error=error, phase_x=row.get("phase_x"), phase_y=row.get("phase_y")))
    table(out, "data/timeseries/wcs_aperture.csv", aperture, "Sealed discovery and additional WCS apertures")
    return {visit["visit"]: visit for visit in events}


def lead_catalogs(out, ev, source):
    key = str(source)
    scope = f"wfi09-development-{source}"
    catalog = ev.json("phase", "lead_catalogs.json")
    sliced = {name: dict(status=entry["status"], result=entry["result"].get(match))
              for name, match in (("gaia_dr3", key), ("ogle_iv_ecl", key), ("ogle_ocvs_all", scope))
              for entry in [catalog[name]]}
    sliced["vizier"] = catalog[f"vizier_{source}"]
    out.json("data/derived/catalog_assessment.json", sliced, "Target-only rows from the sealed catalog assessment")
    receipts = []
    receipt_root = ev.root / "tmp/roman-lmc-phase/20261211T054459Z/catalog_receipts"
    for name in ("gaia_dr3_full.json", "ogle_iv_ecl.json", "ogle_ocs-skvo.science.upjs.sk.json", f"vizier-{source}.json"):
        path = ev.get("phase", f"catalog_receipts/{name}", receipt_root / name)
        receipt = load(path)
        response = receipt.get("body")
        item = dict(file=name, bytes=path.stat().st_size, sha256=sha(path), status=receipt.get("status"),
                    response_body_sha256=sha256(response.encode()).hexdigest() if isinstance(response, str) else None)
        if name.startswith("vizier-"):
            item["target_request"] = receipt.get("request")
        elif name == "ogle_iv_ecl.json":
            item["endpoint"] = receipt.get("url")
        receipts.append(item)
    out.json("provenance/catalog_receipts.json", receipts, "Scoped request metadata and upstream receipt hashes")


def lead_pixels(out, ev, source, staged, pixels, events):
    original_file = staged / f"{source}_original_pixels.npz"
    original_path = "cutouts/dataset_m/wfi09_discovery.npz"
    out.copy(original_path, original_file, "Target slice of 438 checksum-verified discovery packs and ASDF WCS prefixes")
    original_hash = sha(original_file)
    freeze = ev.json("original", "holdout_freeze.json")
    receipts = {r["visit"]: r for r in ev.json("original", "holdout_acquisition.json")["results"]}
    plans = {r["visit"]: r for r in freeze["visits"]}
    original_rows = read_csv(staged / "original_pixels.csv")
    for row in original_rows:
        v = row["visit"]
        if v not in events or events[v]["origin"] != "original":
            raise ValueError(f"{v} is outside the original discovery cohort")
        if row["source_pack_sha256"] != receipts[v]["sha256"] or row["header_sha256"] != plans[v]["header_sha256"]:
            raise ValueError(f"Original pixel receipt drift for {v}")
        pixels.append(dict(row, program_id=1018, bundle_path=original_path, format="npz_row",
                           cohort="wfi09_discovery", sha256=original_hash))
    if len(original_rows) != 438 or {row["visit"] for row in original_rows} != set(plans):
        raise ValueError("The native slice must match the full discovery visit set")
    cached = ev.root / "tmp/roman-lmc-phase/20261211T054459Z/micro-stamps"
    for group, files in ((1018, ("lead_m_products.json",)), (1006, ("lead_q_products.json", "lead_q_retries.json"))):
        seen = set()
        for name in files:
            for row in ev.json("phase", name):
                for stamp in row["results"]:
                    if stamp["source"] != source or stamp["product"] in seen:
                        continue
                    seen.add(stamp["product"])
                    detector = stamp["detector"]
                    cohort = "dataset_q" if group == 1006 else "wfi08_early" if detector == "WFI08" else "wfi09_additional"
                    visit = stamp["visit"]
                    if group == 1018 and (visit not in events or events[visit]["origin"] != "independent"):
                        raise ValueError(f"Unscoped additional pixel visit {visit}")
                    dataset = "dataset_q" if group == 1006 else "dataset_m"
                    rel = safe_path(stamp["path"])
                    put_pixel(out, pixels, (cached / rel).read_bytes(), f"cutouts/{dataset}/{stamp['product']}",
                              f"Sealed {name}, target crop {rel}", visit=visit, product=stamp["product"],
                              program_id=group, detector=detector, filter=stamp["filter"], utc=stamp["utc"],
                              cohort=cohort, parent_cloud=row.get("cloud"), parent_etag=row.get("etag"),
                              expected_sha256=stamp["sha256"])
        if group == 1018 and 438 + len(seen) != len(events):
            raise ValueError("Dataset M scene and pixel visit counts differ")


def release_lead(out, ev, source, staged, pixels):
    key = str(source)
    events = archived_scene(out, ev, source)
    for group, name in (("scene", "two_lead_results.json"), ("scene", "mode_diagnostics.json"),
                        ("audit", "catalog_luminosity.json")):
        full = ev.json(group, name)
        subset = full[key]
        if group == "audit":
            subset = dict(subset, assumed_lmc_distance_modulus=full["assumed_lmc_distance_modulus"])
        out.json(f"data/derived/{name}", subset, f"Source {source} in sealed {group}/{name}")
    leakage = [row for row in read_csv(ev.get("scene", "neighbor_leakage.csv")) if int(row["source"]) == source]
    table(out, "data/derived/neighbor_leakage.csv", leakage, "Source-scoped sealed neighbor audit")
    control = ev.json("audit", "field_control_summary.json")
    out.json("data/derived/field_control_summary.json", {k: v for k, v in control.items() if k.startswith(key)},
             "Field-control summary for this source; controls are not primary detections")
    if source == 184508:
        for name in ("phase_transfer_freeze.json", "phase_transfer_results.json"):
            ev.copy("audit", name, f"data/derived/{name}")
    if source == 212287:
        for group in ("strict", "wing", "calibration"):
            names = ("wfi08_transfer_freeze.json", "wfi08_transfer_results.json") if group != "calibration" else (
                "wfi08_transfer_freeze.json", "wfi08_calibration_results.json")
            for name in names:
                ev.copy(group, name, f"data/derived/{group}/{name}")
            names = ("wfi08_mask_replay.csv", "wfi08_visit_photometry.csv") if group != "calibration" else (
                "wfi08_calibration_visits.csv", "wfi08_calibration_holdout.csv",
                "wfi08_calibration_stars.csv", "wfi08_calibration_scene_geometry.csv")
            for name in names:
                subdir = "timeseries" if "visit" in name else "derived"
                table(out, f"data/{subdir}/{group}/{name}", read_csv(ev.get(group, name)), f"Sealed WFI08 {group}")
    lead_catalogs(out, ev, source)
    exposures = [r for r in ev.json("phase", "lead_q_apertures.json") if r["source"] == source]
    table(out, "data/multiband/exposures.csv", [paired_ab_error(row) for row in exposures],
          "Target records from sealed Dataset Q apertures")
    lead_pixels(out, ev, source, staged, pixels, events)


def read_ledger(ev, group, ids, source):
    path = (ev.snapshot(group, "progress.sqlite3") if group in {"audit1272", "deposit-run"}
            else ev.get(group, "progress.sqlite3"))
    with sqlite3.connect(path.as_uri() + "?mode=ro&immutable=1", uri=True) as db:
        db.row_factory = sqlite3.Row
        if db.execute("PRAGMA integrity_check").fetchone()[0] != "ok":
            raise ValueError(f"Damaged ledger for {group}")
        runs = [dict(row, archive=group) for row in db.execute("SELECT * FROM runs ORDER BY id") if row["id"] in ids]
        events = []
        for row in db.execute("SELECT * FROM events ORDER BY id"):
            if row["run_id"] not in ids:
                continue
            original = row["details"]
            details = json.loads(original)
            if isinstance(details, dict) and str(details.get("source")) not in ("None", str(source)):
                continue
            # Preserve source-specific details; keep shared event identity and upstream payload digest.
            direct = str(details.get("source")) == str(source) if isinstance(details, dict) else False
            events.append(dict(row, archive=group, details=details if direct else LEDGER_REDACTION,
                               details_sha256=sha256(original.encode()).hexdigest()))
    if {row["id"] for row in runs} != set(ids):
        raise ValueError(f"Ledger is missing expected runs for {group}")
    return runs, events


def write_ledger(out, ev, source):
    selection = {"deposit-run": (1, 2, 3), "audit1272": (1, 2, 3, 4, 5, 6), "aperture1272": (2, 6)} if source == 1272 else {
        "phase": (1, 4, 5, 6), "scene": (1, 2, 3, 4),
        "audit": (1, 2, 3) if source == 184508 else (2, 3)}
    if source == 212287:
        selection.update(strict=(1,), wing=(1,), calibration=(1,))
    runs, events = [], []
    for group, ids in selection.items():
        r, e = read_ledger(ev, group, ids, source)
        runs.extend(r)
        events.extend(e)
    table(out, "provenance/sqlite_runs.csv", runs, "Filtered source-run metadata from sealed SQLite archives")
    out.json("provenance/sqlite_events.json", events, "Scoped SQLite events and upstream payload hashes")
    name = "provenance/source_runs.sqlite3"
    with sqlite3.connect(out.root / name) as db:
        db.execute("PRAGMA foreign_keys=ON")
        db.execute("""CREATE TABLE runs(
            archive TEXT, id INTEGER, job TEXT, status TEXT, started_at TEXT, finished_at TEXT,
            PRIMARY KEY(archive,id))""")
        db.execute("""CREATE TABLE events(
            archive TEXT, id INTEGER, run_id INTEGER, stage TEXT, status TEXT, recorded_at TEXT,
            details_json TEXT, details_sha256 TEXT, PRIMARY KEY(archive,id),
            FOREIGN KEY(archive,run_id) REFERENCES runs(archive,id))""")
        db.executemany("INSERT INTO runs VALUES(?,?,?,?,?,?)", [
            tuple(row[k] for k in ("archive", "id", "job", "status", "started_at", "finished_at"))
            for row in runs])
        db.executemany("INSERT INTO events VALUES(?,?,?,?,?,?,?,?)", [
            (*[row[k] for k in ("archive", "id", "run_id", "stage", "status", "recorded_at")],
             json.dumps(row["details"], allow_nan=False), row["details_sha256"]) for row in events])
        if db.execute("PRAGMA integrity_check").fetchone()[0] != "ok" or db.execute("PRAGMA foreign_key_check").fetchone():
            raise ValueError("Packaged provenance ledger failed integrity checks")
    out.sources[name] = "Source-scoped SQLite records and event payload hashes"
    return selection


def write_metadata(out, ev, source, selection):
    slug, label = SOURCES[source]
    path = f"{slug}/files/"
    science = ev.json("discovery", path + "measurements.json")["photometry"]
    out.json("provenance/build.json", {"source": label, "ra_deg": science["sky"][0], "dec_deg": science["sky"][1],
             "frame": "ICRS", "version": "1.0.0",
             "archive_paths": {k: ARCHIVES[k] for k in sorted({archive for archive, _ in ev.checked})},
             "ledger_run_ids": selection, "archive_analysis_image": SCIENCE_IMAGE, "release_build_image": BUILD_IMAGE},
             "Release metadata")
    ev.copy("discovery", path + "measurements.json", "data/derived/published_measurements.json")
    ev.copy("discovery", path + "finder.png", "cutouts/finder.png")
    card = f"card_{label.replace('-', '_')}.png"
    ev.copy("discovery", path + card, "cutouts/diagnostic_card.png")
    if source != 1272:
        ev.copy("discovery", path + "light_curves.csv", "data/timeseries/published_relative_f146.csv")
    bands = [{k: row.get(k) for k in BAND_FIELDS} for row in map(paired_ab_error, science["bands"].values())]
    table(out, "data/multiband/bands.csv", bands, "Published target-only Dataset Q band assessments", BAND_FIELDS)
    title = f"Roman {label} — LMC commissioning light curves, multiband photometry, and validation data"
    article = f"https://aeterna-data-ai-ml-research.github.io/roman-lmc-variables/site/discoveries/{slug}/"
    out.json("zenodo_metadata.json", {
        "title": title, "upload_type": "dataset", "version": "1.0.0", "language": "eng",
        "description": (f"Source-specific Roman WFI commissioning release for {label}. Includes Dataset M (PID 1018) "
                        "F146 light curves, Dataset Q (PID 1006) band assessments, native-pixel provenance, "
                        "archived validation and catalog evidence, and offline reproduction scripts."),
        "creators": [{"name": "Zavdi, Moran", "affiliation": "Independent Researcher, Tel Aviv, Israel",
                      "orcid": "0009-0006-0494-9741"}],
        "license": "cc-by-4.0", "access_right": "open",
        "keywords": [label, "Roman Space Telescope", "Large Magellanic Cloud", "variable stars", "photometry", "time series analysis"],
        "related_identifiers": [{"identifier": article, "scheme": "url", "relation": "isSupplementTo"},
                                {"identifier": "https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets",
                                 "scheme": "url", "relation": "isDerivedFrom"}],
    }, "Zenodo draft deposit metadata")
    repository = "https://github.com/Aeterna-Data-AI-ML-Research/roman-lmc-variables"
    bundle = f"zenodo_{slug.replace('-', '_')}_v1"
    citation = (
        'cff-version: 1.2.0\nmessage: "Please cite this dataset and the Roman commissioning observations."\n'
        f'title: "{title}"\ntype: dataset\n'
        'authors:\n  - family-names: Zavdi\n    given-names: Moran\n'
        '    affiliation: "Independent Researcher, Tel Aviv, Israel"\n'
        '    orcid: "https://orcid.org/0009-0006-0494-9741"\n'
        f'version: "1.0.0"\nlicense: CC-BY-4.0\nurl: "{repository}/tree/main/docs/dataset/{bundle}"\n'
    )
    out.write("CITATION.cff", citation.encode(), "Release citation metadata")
    return science


def finish(out):
    out.finalize()
    for path in out.root.rglob("._*"):
        if path.is_file():
            path.unlink()


def build(root, stage, inputs, source):
    slug, label = SOURCES[source]
    name = f"zenodo_{slug.replace('-', '_')}_v1"
    full = Release(stage / name)
    full.root.mkdir()
    ev = Evidence(root, full)
    pixels = []
    if source == 1272:
        release_1272(full, ev, pixels)
    else:
        release_lead(full, ev, source, inputs, pixels)
    selection = write_ledger(full, ev, source)
    science = write_metadata(full, ev, source, selection)
    ev.write_provenance()
    native_paths = {row["bundle_path"] for row in pixels}
    table(full, "cutouts/manifest.csv", pixels, "Verified native product map", PIXEL_FIELDS)
    template = root / f"docs/dataset/{name}/README.md"
    full.copy("README.md", template, "Versioned release documentation")
    full.copy("scripts/LICENSE", root / "LICENSE", "Repository Apache-2.0 license")
    previous = root / "docs/dataset/zenodo_wfi01_820_v1/scripts"
    full.copy("scripts/verify_release.py", previous / "verify_release.py", "Existing Roman fixity and ZIP verifier")
    source_scripts = root / "scripts"
    full.copy("scripts/reproduce.py", source_scripts / "reproduce_wfi09_discovery_release.py", "Offline numerical replay")
    full.copy("scripts/table_schema.py", source_scripts / "wfi09_release_table_schema.py", "Release table schema")
    from wfi09_release_table_schema import schema_rows
    schema = list(schema_rows(full.root))
    table(full, "data_dictionary.csv", schema, "Units and interpretations for every release CSV column")
    full.json("provenance/profile.json", {"profile": "full", "native_measurements": len(pixels),
              "sqlite_database": True, "periods_hours": science["periods_hours"]}, "Release profile")

    compact = Release(stage / "repository" / name)
    compact.root.mkdir(parents=True)
    omit = native_paths | {"provenance/source_runs.sqlite3", "provenance/profile.json"}
    for path, origin in sorted(full.sources.items()):
        if path not in omit:
            compact.copy(path, full.root / path, origin)
    compact.json("provenance/profile.json", {"profile": "repository", "native_measurements": 0,
                 "sqlite_database": False, "periods_hours": science["periods_hours"]}, "Release profile")
    finish(compact)
    finish(full)
    make_zip(full.root, stage / f"{name}.zip")
    print(f"{label}: {len(pixels)} verified native visits and multiband stamps; {len(full.sources)} files", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--stage", type=Path, required=True)
    parser.add_argument("--pixel-inputs", type=Path, required=True)
    parser.add_argument("sources", type=int, nargs="+", choices=sorted(SOURCES))
    args = parser.parse_args()
    for source in args.sources:
        build(args.workspace, args.stage, args.pixel_inputs, source)
