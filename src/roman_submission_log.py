"""Record confirmed manual submissions for the Roman 1272 release."""
import argparse
from contextlib import closing
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import sqlite3

SERVICES = ('zenodo', 'rnaas', 'nexus')
DEFAULT_DB = Path(__file__).resolve().parents[1] / 'outputs/roman-1272-release/submissions.sqlite3'
SCHEMA = """
CREATE TABLE IF NOT EXISTS submissions (
    service TEXT NOT NULL CHECK (service IN ('zenodo', 'rnaas', 'nexus')),
    reference TEXT NOT NULL CHECK (length(trim(reference)) > 0),
    submitted_at_utc TEXT NOT NULL,
    receipt_url TEXT,
    artifact_name TEXT,
    artifact_sha256 TEXT,
    recorded_at_utc TEXT NOT NULL DEFAULT (strftime('%Y-%m-%dT%H:%M:%fZ', 'now')),
    PRIMARY KEY (service, reference)
);
"""


def timestamp(value):
    try:
        result = datetime.fromisoformat(value)
        if result.utcoffset() is None:
            raise ValueError('Time zone is required')
    except ValueError as error:
        raise argparse.ArgumentTypeError('Use ISO 8601 with a UTC offset or Z') from error
    return result.astimezone(timezone.utc).isoformat().replace('+00:00', 'Z')


def record(db, args):
    reference = args.reference.strip()
    if not reference:
        raise ValueError('A real receipt, DOI or submission reference is required')
    name = checksum = None
    if args.artifact:
        name = args.artifact.name
        with args.artifact.open('rb') as stream:
            checksum = hashlib.file_digest(stream, 'sha256').hexdigest()
    values = args.service, reference, args.submitted_at, args.receipt_url, name, checksum
    # Reserve the write lock before checking for duplicate receipts so two
    # identical invocations can safely be retried.
    db.execute('BEGIN IMMEDIATE')
    existing = db.execute(
        'SELECT submitted_at_utc,receipt_url,artifact_name,artifact_sha256 '
        'FROM submissions WHERE service=? AND reference=?', values[:2]).fetchone()
    if existing is None:
        db.execute(
            'INSERT INTO submissions (service,reference,submitted_at_utc,receipt_url,artifact_name,artifact_sha256) '
            'VALUES (?,?,?,?,?,?)', values)
    elif tuple(existing) != values[2:]:
        raise ValueError('This receipt already exists with different information')
    return dict(action='recorded' if existing is None else 'already_recorded',
                service=args.service, reference=reference, submitted_at_utc=args.submitted_at,
                artifact_sha256=checksum)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--db', type=Path, default=DEFAULT_DB)
    stages = parser.add_subparsers(dest='stage', required=True)
    stages.add_parser('init', help='Initialize the register')
    stages.add_parser('list', help='List confirmed submission receipts')
    entry = stages.add_parser('record', help='Enter a receipt from a completed manual submission')
    entry.add_argument('service', choices=SERVICES)
    entry.add_argument('--reference', required=True)
    entry.add_argument('--submitted-at', required=True, type=timestamp)
    entry.add_argument('--receipt-url')
    entry.add_argument('--artifact', type=Path)
    args = parser.parse_args()
    try:
        args.db.parent.mkdir(parents=True, exist_ok=True)
        with closing(sqlite3.connect(args.db, timeout=30)) as db:
            db.row_factory = sqlite3.Row
            db.executescript(SCHEMA)
            with db:
                if args.stage == 'record':
                    result = record(db, args)
                else:
                    result = [dict(row) for row in db.execute(
                        'SELECT * FROM submissions ORDER BY submitted_at_utc,service,reference')]
    except (ValueError, OSError, sqlite3.Error) as error:
        parser.exit(1, f'{error}\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
