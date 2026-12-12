"""Check SHA-256, full file inventory, and ZIP parity without unpacking."""
import argparse
import csv
import hashlib
from pathlib import Path, PurePosixPath
import zipfile


def sha(path):
    with path.open("rb") as stream:
        digest = hashlib.sha256()
        for block in iter(lambda:stream.read(1024*1024),b""):
            digest.update(block)
    return digest.hexdigest()


def safe(name):
    path = PurePosixPath(name)
    return bool(path.parts) and not path.is_absolute() and not any(
        x.startswith(".") or x == "__pycache__" for x in path.parts
    ) and path.suffix.lower() not in (".tmp",".part",".log",".pyc")


def verify(root, archive_path):
    checks = dict(line.split("  ",1)[::-1] for line in (root/"SHA256SUMS").read_text().splitlines())
    contents = set()
    for path in root.rglob("*"):
        name = path.relative_to(root).as_posix()
        if path.is_symlink() or not safe(name):
            raise ValueError(f"Unexpected release path {name}")
        if path.is_file():
            contents.add(name)
    if set(checks)|{"SHA256SUMS"} != contents or "SHA256SUMS" in checks:
        raise ValueError("Directory and checksum inventory differ")
    for name, digest in checks.items():
        if sha(root/name) != digest:
            raise ValueError(f"SHA-256 mismatch: {name}")
    with (root/"FILE_INVENTORY.csv").open(newline="") as stream:
        records = list(csv.DictReader(stream))
    if {r["path"] for r in records} != contents-{"SHA256SUMS","FILE_INVENTORY.csv"}:
        raise ValueError("File inventory does not match release payload")
    for row in records:
        if row["sha256"] != checks[row["path"]] or int(row["bytes"]) != (root/row["path"]).stat().st_size:
            raise ValueError(f"Inventory mismatch: {row['path']}")
    if archive_path:
        with zipfile.ZipFile(archive_path) as archive:
            entries = archive.namelist()
            if len(set(entries)) != len(entries) or set(entries) != {f"{root.name}/{name}" for name in contents}:
                raise ValueError("ZIP inventory does not match the verified directory")
            for name in contents:
                digest = hashlib.sha256(archive.read(f"{root.name}/{name}")).hexdigest()
                if digest != (checks[name] if name in checks else sha(root/name)):
                    raise ValueError(f"ZIP SHA-256 mismatch: {name}")
        digest = sha(archive_path)
        sidecar = archive_path.with_suffix(".zip.sha256")
        if sidecar.exists() and sidecar.read_text().strip() != f"{digest}  {archive_path.name}":
            raise ValueError("ZIP sidecar mismatch")
        print(f"ZIP SHA-256 {digest}")
    print(f"Verified {len(checks)} checksummed files; {len(contents)} files total.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--zip", type=Path)
    args = parser.parse_args()
    verify(args.root,args.zip)
