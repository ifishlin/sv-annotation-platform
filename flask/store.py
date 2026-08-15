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

CREATE TABLE IF NOT EXISTS users (
    user_id      TEXT PRIMARY KEY,
    display_name TEXT,
    status       TEXT NOT NULL DEFAULT 'active'
                 CHECK (status IN ('active','disabled')),
    created_at   TEXT NOT NULL,
    note         TEXT
);
"""

# Genotype calls only; UNK is an admission that the row could not be judged, so
# it does not belong in an agreement rate.
DECIDED = ("HOMREF", "HET", "HOMALT")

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


def normalise_user(user_id):
    """Ids are case-insensitive: Chris and chris are one person."""
    return str(user_id or "").strip().lower()


# ── users ────────────────────────────────────────────────────────────────────

def upsert_user(user_id, display_name=None):
    """Register a login. Sign-in is open, so this is how the roster fills up."""
    key = normalise_user(user_id)
    if not key:
        raise ValueError("user_id must not be empty")
    with connection() as conn:
        conn.execute(
            """INSERT INTO users (user_id, display_name, status, created_at)
               VALUES (?, ?, 'active', ?)
               ON CONFLICT (user_id) DO NOTHING""",
            (key, display_name or user_id, _now()),
        )
    return key


def get_user(user_id):
    with connection() as conn:
        row = conn.execute("SELECT * FROM users WHERE user_id = ?",
                           (normalise_user(user_id),)).fetchone()
    return dict(row) if row else None


def set_status(user_id, status):
    if status not in ("active", "disabled"):
        raise ValueError(f"invalid status {status!r}")
    with connection() as conn:
        cursor = conn.execute("UPDATE users SET status = ? WHERE user_id = ?",
                              (status, normalise_user(user_id)))
    return cursor.rowcount


def is_active(user_id):
    """Unknown users are allowed: the roster is built by people signing in."""
    user = get_user(user_id)
    return user is None or user["status"] == "active"


def all_users():
    """Every annotator, with how much they have done."""
    with connection() as conn:
        rows = conn.execute("""
            SELECT u.user_id, u.display_name, u.status, u.created_at, u.note,
                   COUNT(a.user_id)          AS annotations,
                   COUNT(DISTINCT a.plan_id) AS plans,
                   MAX(a.updated_at)         AS last_seen
            FROM users u
            LEFT JOIN annotations a ON a.user_id = u.user_id
            GROUP BY u.user_id
            ORDER BY annotations DESC, u.user_id
        """).fetchall()
    return [dict(r) for r in rows]


def purge_user(user_id):
    """Delete one annotator's answers everywhere. Deliberately separate from
    disabling them, which is reversible."""
    with connection() as conn:
        cursor = conn.execute("DELETE FROM annotations WHERE user_id = ?",
                              (normalise_user(user_id),))
    return cursor.rowcount


def migrate_user_case():
    """Fold pre-existing mixed-case ids into their lowercase form.

    Where both spellings answered the same row, the later answer wins — the same
    rule a single annotator changing their mind would get.
    """
    with connection() as conn:
        rows = [dict(r) for r in conn.execute("SELECT * FROM annotations")]
        moved = merged = 0
        for row in rows:
            key = normalise_user(row["user_id"])
            if key == row["user_id"]:
                continue
            existing = conn.execute(
                """SELECT updated_at FROM annotations
                   WHERE plan_id=? AND user_id=? AND variant_id=? AND sample_id=?""",
                (row["plan_id"], key, row["variant_id"], row["sample_id"]),
            ).fetchone()
            if existing and existing["updated_at"] >= row["updated_at"]:
                conn.execute(
                    """DELETE FROM annotations
                       WHERE plan_id=? AND user_id=? AND variant_id=? AND sample_id=?""",
                    (row["plan_id"], row["user_id"], row["variant_id"], row["sample_id"]))
                merged += 1
                continue
            if existing:
                conn.execute(
                    """DELETE FROM annotations
                       WHERE plan_id=? AND user_id=? AND variant_id=? AND sample_id=?""",
                    (row["plan_id"], key, row["variant_id"], row["sample_id"]))
                merged += 1
            conn.execute(
                """UPDATE annotations SET user_id=?
                   WHERE plan_id=? AND user_id=? AND variant_id=? AND sample_id=?""",
                (key, row["plan_id"], row["user_id"], row["variant_id"], row["sample_id"]))
            moved += 1

        for user in {normalise_user(r["user_id"]) for r in rows}:
            conn.execute(
                """INSERT INTO users (user_id, display_name, status, created_at)
                   VALUES (?, ?, 'active', ?) ON CONFLICT (user_id) DO NOTHING""",
                (user, user, _now()))
    logger.info(f"user ids normalised: {moved} rows moved, {merged} duplicates merged")
    return {"moved": moved, "merged": merged}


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


# ── aggregates ───────────────────────────────────────────────────────────────

def plan_totals():
    """Per plan: how much has been answered and by how many people."""
    with connection() as conn:
        rows = conn.execute("""
            SELECT plan_id,
                   COUNT(*)                                AS answers,
                   COUNT(DISTINCT variant_id || '__' || sample_id) AS rows_touched,
                   COUNT(DISTINCT user_id)                 AS annotators,
                   MIN(created_at)                         AS first_seen,
                   MAX(updated_at)                         AS last_seen
            FROM annotations GROUP BY plan_id ORDER BY plan_id
        """).fetchall()
    return [dict(r) for r in rows]


def choice_distribution(plan_id=None, user_id=None):
    query = "SELECT choice, COUNT(*) AS n FROM annotations"
    clauses, params = [], []
    if plan_id:
        clauses.append("plan_id = ?")
        params.append(plan_id)
    if user_id:
        clauses.append("user_id = ?")
        params.append(normalise_user(user_id))
    if clauses:
        query += " WHERE " + " AND ".join(clauses)
    with connection() as conn:
        rows = conn.execute(query + " GROUP BY choice", params).fetchall()
    return {r["choice"]: r["n"] for r in rows}


def contribution(plan_id):
    """Who did how much of one plan."""
    with connection() as conn:
        rows = conn.execute("""
            SELECT a.user_id, u.display_name, u.status,
                   COUNT(*)          AS answers,
                   MIN(a.created_at) AS started,
                   MAX(a.updated_at) AS finished
            FROM annotations a
            LEFT JOIN users u ON u.user_id = a.user_id
            WHERE a.plan_id = ?
            GROUP BY a.user_id ORDER BY answers DESC
        """, (plan_id,)).fetchall()
    out = []
    for row in rows:
        entry = dict(row)
        entry["choices"] = choice_distribution(plan_id, row["user_id"])
        out.append(entry)
    return out


def user_totals(user_id):
    """One annotator's work, plan by plan."""
    with connection() as conn:
        rows = conn.execute("""
            SELECT plan_id, COUNT(*) AS answers,
                   MIN(created_at) AS started, MAX(updated_at) AS finished
            FROM annotations WHERE user_id = ?
            GROUP BY plan_id ORDER BY plan_id
        """, (normalise_user(user_id),)).fetchall()
    return [dict(r) for r in rows]


def _answers_by_row(plan_id):
    """(variant, sample) -> {user: choice} for one plan."""
    grouped = {}
    for row in all_answers(plan_id=plan_id):
        key = (row["variant_id"], row["sample_id"])
        grouped.setdefault(key, {})[row["user_id"]] = row["choice"]
    return grouped


def _kappa(pairs):
    """Cohen's kappa over (choice_a, choice_b) pairs.

    Raw agreement flatters a task whose answers are mostly HOMREF — two people
    guessing would still agree most of the time. Kappa subtracts what chance
    alone would produce.
    """
    if not pairs:
        return None
    total = len(pairs)
    observed = sum(1 for a, b in pairs if a == b) / total
    expected = 0.0
    for category in DECIDED:
        expected += (sum(1 for a, _ in pairs if a == category) / total) * \
                    (sum(1 for _, b in pairs if b == category) / total)
    if expected >= 1.0:  # everyone gave the same single answer
        return 1.0 if observed == 1.0 else 0.0
    return (observed - expected) / (1 - expected)


def overlap_stats(plan_id):
    """How often annotators who saw the same row said the same thing.

    Rows where anyone answered UNK are set aside: one person judging and another
    declining to is not a disagreement, and counting mutual UNK as agreement
    would let a plan nobody could read score 100%.
    """
    grouped = _answers_by_row(plan_id)
    shared = {key: answers for key, answers in grouped.items() if len(answers) > 1}

    compared = agreed = with_unk = all_unk = 0
    pairs = []
    for answers in shared.values():
        values = list(answers.values())
        if any(v == "UNK" for v in values):
            with_unk += 1
            if all(v == "UNK" for v in values):
                all_unk += 1
            continue
        compared += 1
        agreed += int(len(set(values)) == 1)
        users = sorted(answers)
        for i, first in enumerate(users):
            for second in users[i + 1:]:
                pairs.append((answers[first], answers[second]))

    return {
        "rows_with_answers": len(grouped),
        "shared_rows": len(shared),
        "compared": compared,
        "agreed": agreed,
        "rate": (agreed / compared) if compared else None,
        "with_unk": with_unk,
        "all_unk": all_unk,
        "kappa": _kappa(pairs),
        "annotators": len({u for a in grouped.values() for u in a}),
    }


def disagreements(plan_id):
    """Rows where annotators who both judged came to different answers."""
    out = []
    for (variant_id, sample_id), answers in sorted(_answers_by_row(plan_id).items()):
        values = [v for v in answers.values()]
        if len(answers) > 1 and not any(v == "UNK" for v in values) \
                and len(set(values)) > 1:
            out.append({"variant_id": variant_id, "sample_id": sample_id,
                        "answers": answers})
    return out


def pairwise_agreement(plan_id):
    """Agreement between every pair of annotators on the rows both judged."""
    grouped = _answers_by_row(plan_id)
    users = sorted({u for answers in grouped.values() for u in answers})
    result = {}
    for i, first in enumerate(users):
        for second in users[i + 1:]:
            pairs = [(a[first], a[second]) for a in grouped.values()
                     if first in a and second in a
                     and a[first] != "UNK" and a[second] != "UNK"]
            if not pairs:
                continue
            agreed = sum(1 for x, y in pairs if x == y)
            result[(first, second)] = {
                "compared": len(pairs),
                "agreed": agreed,
                "rate": agreed / len(pairs),
                "kappa": _kappa(pairs),
            }
    return users, result
