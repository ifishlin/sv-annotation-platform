"""Import annotations from the per-user csv files into the database.

The csv files were append-only, so a row answered more than once appears more
than once; only the last entry counts. Originals are left in place — this reads
them, it never rewrites or removes them.

Safe to re-run: the database primary key means a second pass updates the same
rows rather than duplicating them.
"""

import argparse
import csv
import logging
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "flask"))

import store  # noqa: E402
from config import Config  # noqa: E402
from svdata import get_logger  # noqa: E402

logger = get_logger()
logger.setLevel(logging.INFO)

REQUIRED = {"variant_id", "sample_id", "choice"}


def latest_per_row(csv_path):
    """De-duplicated answers from one work.csv, keyed by (variant, sample)."""
    answers, skipped = {}, 0
    with open(csv_path, newline="") as f:
        reader = csv.DictReader(f)
        if not reader.fieldnames or not REQUIRED <= set(reader.fieldnames):
            logger.warning(f"{csv_path}: unexpected columns {reader.fieldnames}, skipping file")
            return {}, 0
        for row in reader:
            if not all(row.get(c) for c in REQUIRED):
                skipped += 1
                continue
            if row["choice"] not in store.CHOICES:
                logger.warning(f"{csv_path}: unknown choice {row['choice']!r}, skipping row")
                skipped += 1
                continue
            answers[(row["variant_id"], row["sample_id"])] = row
    return answers, skipped


def migrate(plan_root, db_path, dry_run=False):
    store.configure(db_path)
    # `current` is a symlink to one of the plan directories; following it would
    # import every one of its files a second time under the plan id "current".
    files = sorted(path for path in Path(plan_root).glob("*/annotations/*/work.csv")
                   if not path.parents[2].is_symlink())
    logger.info(f"found {len(files)} annotation files under {plan_root}")

    imported = skipped_rows = 0
    for csv_path in files:
        # plans/<plan_id>/annotations/<user_id>/work.csv
        user_id = csv_path.parent.name
        plan_id = csv_path.parents[2].name
        answers, skipped = latest_per_row(csv_path)
        skipped_rows += skipped

        for (variant_id, sample_id), row in answers.items():
            if not dry_run:
                store.record(plan_id, user_id, variant_id, sample_id, row["choice"])
            imported += 1
        logger.info(f"  {plan_id}/{user_id}: {len(answers)} rows"
                    + (f" ({skipped} skipped)" if skipped else ""))

    logger.info(f"{'would import' if dry_run else 'imported'} {imported} rows"
                + (f", skipped {skipped_rows} bad rows" if skipped_rows else ""))
    return {"files": len(files), "imported": imported, "skipped": skipped_rows}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan-root", default=Config.PLAN_ROOT)
    parser.add_argument("--db", default=Config.ANNOTATION_DB)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args(argv)

    migrate(args.plan_root, args.db, args.dry_run)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
