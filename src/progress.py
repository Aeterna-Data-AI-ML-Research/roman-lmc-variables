"""Store a durable history of pilot runs and their checkpoints in SQLite."""

import json
import sqlite3
import time
from contextlib import closing, contextmanager


SCHEMA = """
CREATE TABLE IF NOT EXISTS runs (
    id INTEGER PRIMARY KEY,
    job TEXT NOT NULL,
    status TEXT NOT NULL CHECK (status IN ('running', 'succeeded', 'failed')),
    started_at TEXT NOT NULL DEFAULT (strftime('%Y-%m-%dT%H:%M:%fZ', 'now')),
    finished_at TEXT
);
CREATE TABLE IF NOT EXISTS events (
    id INTEGER PRIMARY KEY,
    run_id INTEGER NOT NULL REFERENCES runs(id),
    stage TEXT NOT NULL,
    status TEXT NOT NULL CHECK (status IN ('started', 'succeeded', 'failed')),
    recorded_at TEXT NOT NULL DEFAULT (strftime('%Y-%m-%dT%H:%M:%fZ', 'now')),
    details TEXT NOT NULL
);
CREATE INDEX IF NOT EXISTS events_by_run ON events (run_id, id);
"""


@contextmanager
def checkpoint_transaction(path):
    # Reopen for each checkpoint so a Docker bind mount can refresh file handles
    # between long-running measurements on an external disk.
    for attempt in range(4):
        try:
            connection = sqlite3.connect(path, timeout=30)
            break
        except sqlite3.OperationalError as exc:
            if attempt == 3 or exc.sqlite_errorcode != sqlite3.SQLITE_CANTOPEN or not path.exists():
                raise
            # A newly written SQLite file can be briefly unavailable through the Docker bind mount.
            time.sleep(0.25 * 2**attempt)
    with closing(connection) as database:
        database.execute('PRAGMA foreign_keys = ON')
        with database:
            yield database


@contextmanager
def progress_run(path, job):
    """Yield a checkpoint writer; a failed checkpoint makes the run fail."""
    if path is None:
        yield lambda *args, **details: None
        return

    path.parent.mkdir(parents=True, exist_ok=True)
    with checkpoint_transaction(path) as database:
        database.executescript(SCHEMA)
        run_id = database.execute('INSERT INTO runs (job, status) VALUES (?, ?)',
                                  (job, 'running')).lastrowid
    failed = False

    def record(stage, status, **details):
        nonlocal failed
        failed |= status == 'failed'
        with checkpoint_transaction(path) as database:
            database.execute('INSERT INTO events (run_id, stage, status, details) '
                             'VALUES (?, ?, ?, ?)',
                             (run_id, stage, status, json.dumps(details, allow_nan=False)))

    def finish():
        with checkpoint_transaction(path) as database:
            database.execute("UPDATE runs SET status = ?, "
                             "finished_at = strftime('%Y-%m-%dT%H:%M:%fZ', 'now') WHERE id = ?",
                             ('failed' if failed else 'succeeded', run_id))

    try:
        yield record
    except BaseException as exc:
        try:
            record('exception', 'failed', error_type=type(exc).__name__)
            finish()
        except sqlite3.Error as logging_error:
            exc.add_note(f'SQLite could not record the failure: {logging_error}')
        raise
    else:
        finish()
