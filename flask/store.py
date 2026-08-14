"""Annotation storage.

One SQLite database for every plan and every annotator, rather than a csv per
user per plan. That layout could not answer "how has this variant been called
across plans", had no schema to speak of, and left every reader to remember to
de-duplicate repeated answers. Here the primary key does that: an annotator
changing their mind updates their row instead of appending another one.
"""

import os
import sqlite3
import threading
from contextlib import contextmanager
from datetime import datetime

from svdata import get_logger

logger = get_logger()

CHOICES = ("HOMREF", "HET", "HOMALT", "UNK")

SCHEMA = """
CREATE TABLE IF NOT EXISTS annotations (
    plan_id     TEXT NOT NULL,
    user_id     TEXT NOT NULL,
    variant_id  TEXT NOT NULL,
    sample_id   TEXT NOT NULL,
    choice      TEXT NOT NULL CHECK (choice IN ('HOMREF','HET','HOMALT','UNK')),
    created_at  TEXT NOT NULL,
    updated_at  TEXT NOT NULL,
    PRIMARY KEY (plan_id, user_id, variant_id, sample_id)
);
CREATE INDEX IF NOT EXISTS idx_variant ON annotations (variant_id, sample_id);
CREATE INDEX IF NOT EXISTS idx_user ON annotations (plan_id, user_id);
"""

# One connection per thread: sqlite3 connections are not shareable across
# threads, and the app serves requests from a pool of them.
_local = threading.local()
_db_path = None
_timeout = 30.0


def configure(path, timeout=30.0):
    """Point the store at a database file and make sure it is set up."""
    global _db_path, _timeout
    _db_path = os.path.abspath(path)
    _timeout = timeout
    os.makedirs(os.path.dirname(_db_path) or ".", exist_ok=True)
    init_db()
    return _db_path


def path():
    return _db_path


@contextmanager
def connection():
    if _db_path is None:
        raise RuntimeError("store.configure(path) has not been called")

    conn = getattr(_local, "conn", None)
    # Reconnect when the configured path changes: a cached connection would keep
    # reading and writing the database it was opened against.
    if conn is not None and getattr(_local, "path", None) != _db_path:
        conn.close()
        conn = None

    if conn is None:
        # timeout: wait rather than fail if another process holds the write lock.
        conn = sqlite3.connect(_db_path, timeout=_timeout, isolation_level=None)
        conn.row_factory = sqlite3.Row
        conn.execute("PRAGMA journal_mode=WAL")  # readers don't block writers
        conn.execute("PRAGMA synchronous=NORMAL")
        conn.execute("PRAGMA foreign_keys=ON")
        _local.conn = conn
        _local.path = _db_path
    yield conn


def init_db():
    with connection() as conn:
        conn.executescript(SCHEMA)


def _now():
    return datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def record(plan_id, user_id, variant_id, sample_id, choice):
    """Store one answer, replacing this annotator's previous one for the row."""
    for name, value in (("plan_id", plan_id), ("user_id", user_id),
                        ("variant_id", variant_id), ("sample_id", sample_id)):
        if not value or not str(value).strip():
            raise ValueError(f"{name} must not be empty")
    if choice not in CHOICES:
        raise ValueError(f"invalid choice {choice!r}, expected one of {CHOICES}")

    now = _now()
    with connection() as conn:
        conn.execute(
            """
            INSERT INTO annotations
                (plan_id, user_id, variant_id, sample_id, choice, created_at, updated_at)
            VALUES (?, ?, ?, ?, ?, ?, ?)
            ON CONFLICT (plan_id, user_id, variant_id, sample_id) DO UPDATE SET
                choice = excluded.choice,
                updated_at = excluded.updated_at
            """,
            (plan_id, user_id, variant_id, sample_id, choice, now, now),
        )


def answers_for(plan_id, user_id):
    """composite_id -> row, for one annotator working one plan."""
    with connection() as conn:
        rows = conn.execute(
            "SELECT * FROM annotations WHERE plan_id = ? AND user_id = ?",
            (plan_id, user_id),
        ).fetchall()
    return {f"{r['variant_id']}__{r['sample_id']}": dict(r) for r in rows}


def count_for(plan_id, user_id):
    with connection() as conn:
        return conn.execute(
            "SELECT COUNT(*) FROM annotations WHERE plan_id = ? AND user_id = ?",
            (plan_id, user_id),
        ).fetchone()[0]


def history_of(variant_id, sample_id):
    """Every answer ever given for one variant x sample, across plans and users."""
    with connection() as conn:
        rows = conn.execute(
            """SELECT * FROM annotations WHERE variant_id = ? AND sample_id = ?
               ORDER BY updated_at""",
            (variant_id, sample_id),
        ).fetchall()
    return [dict(r) for r in rows]


def all_answers(plan_id=None, user_id=None):
    """Answers, optionally narrowed to a plan and/or an annotator."""
    query = "SELECT * FROM annotations"
    clauses, params = [], []
    if plan_id:
        clauses.append("plan_id = ?")
        params.append(plan_id)
    if user_id:
        clauses.append("user_id = ?")
        params.append(user_id)
    if clauses:
        query += " WHERE " + " AND ".join(clauses)
    query += " ORDER BY plan_id, user_id, variant_id, sample_id"

    with connection() as conn:
        return [dict(r) for r in conn.execute(query, params).fetchall()]


def users_in(plan_id):
    with connection() as conn:
        rows = conn.execute(
            "SELECT DISTINCT user_id FROM annotations WHERE plan_id = ? ORDER BY user_id",
            (plan_id,),
        ).fetchall()
    return [r["user_id"] for r in rows]


def forget(plan_id, user_id):
    """Drop one annotator's answers for one plan. For resets and tests."""
    with connection() as conn:
        cursor = conn.execute(
            "DELETE FROM annotations WHERE plan_id = ? AND user_id = ?",
            (plan_id, user_id),
        )
    return cursor.rowcount


def close():
    """Drop this thread's connection; mainly for tests."""
    conn = getattr(_local, "conn", None)
    if conn is not None:
        conn.close()
        _local.conn = None
