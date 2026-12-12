"""Extract source-only native arrays from the sealed 438-visit WFI09 packs."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from build_wfi01_820_release import sha


def main(root, output):
    archive = root / "outputs/roman-lmc-holdout/20261211T044638Z"
    archive_hashes = dict(line.split("  ", 1)[::-1] for line in (archive / "SHA256SUMS").read_text().splitlines())
    for name in ("holdout_freeze.json", "holdout_acquisition.json"):
        if sha(archive / name) != archive_hashes[name]:
            raise ValueError(f"Holdout archive checksum mismatch for {name}")
    freeze = json.loads((archive / "holdout_freeze.json").read_text())
    acquisition = json.loads((archive / "holdout_acquisition.json").read_text())
    if acquisition["freeze_sha256"] != archive_hashes["holdout_freeze.json"]:
        raise ValueError("Acquisition points to another freeze")

    sources = (184508, 212287)
    indices = {row["source"]: i for i, row in enumerate(freeze["stars"])}
    keys = ("data", "err", "dq", "origins")
    arrays = {source: {key: [] for key in keys} for source in sources}
    table, headers, offsets = [], [], [0]
    for plan, acquired in zip(freeze["visits"], acquisition["results"], strict=True):
        visit = plan["visit"]
        packs = root / "tmp/roman-lmc-holdout/20261211T044638Z/micro-stamps"
        header = root / "tmp/roman-lmc-discovery/repeat-audit/micro-headers" / f"{visit}.asdf"
        pack = packs / f"{visit}.npz"
        if acquired["visit"] != visit or acquired["status"] != "verified" or sha(pack) != acquired["sha256"]:
            raise ValueError(f"Invalid native pack {visit}")
        if sha(header) != plan["header_sha256"]:
            raise ValueError(f"Invalid parent header prefix {visit}")
        prefix = header.read_bytes()
        headers.append(np.frombuffer(prefix, dtype=np.uint8))
        offsets.append(offsets[-1] + len(prefix))
        with np.load(pack, allow_pickle=False) as original:
            for key in keys:
                array = original[key]
                for source in sources:
                    arrays[source][key].append(array[indices[source]].copy())
        table.append(dict(row_index=len(table), visit=visit, utc=plan["utc"], product=plan["product"],
                          detector="WFI09", filter="F146", parent_cloud=plan["cloud"], parent_etag=plan["etag"],
                          source_pack_sha256=acquired["sha256"], header_sha256=plan["header_sha256"]))
    if len(table) != 438 or len({row["visit"] for row in table}) != 438:
        raise ValueError("Expected 438 distinct original visits")

    first = arrays[sources[0]]["data"][0]
    if first.ndim != 2 or first.shape[0] != first.shape[1]:
        raise ValueError("Expected a square native stamp")
    for row in table:
        row.update(width_px=first.shape[1], height_px=first.shape[0])
    with (output / "original_pixels.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(table[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(table)
    for source, payload in arrays.items():
        destination = output / f"{source}_original_pixels.npz"
        np.savez_compressed(destination, **{key: np.stack(value) for key, value in payload.items()},
                            visit=np.asarray([row["visit"] for row in table]),
                            header_bytes=np.concatenate(headers), header_offsets=np.asarray(offsets, dtype=np.int64))
        print(f"{source}: {len(table)} exact native {first.shape[1]} px stamps and parent WCS prefixes", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    main(args.workspace, args.output)
