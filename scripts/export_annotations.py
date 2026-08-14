"""Export annotations for analysis.

The database holds one row per annotator per (plan, variant, sample), so nothing
here needs de-duplicating. Optionally joins the plan's evidence columns back on,
which is what a model or a threshold-rule comparison actually consumes.
"""

import argparse
import logging
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "flask"))

import store  # noqa: E402
from build_plan import PLAN_FILE, read_plan  # noqa: E402
from config import Config  # noqa: E402
from svdata import get_logger  # noqa: E402

logger = get_logger()
logger.setLevel(logging.INFO)

COLUMNS = ["plan_id", "user_id", "variant_id", "sample_id", "choice",
           "created_at", "updated_at"]


def frame(db_path, plan_id=None, user_id=None, with_evidence=False,
          plan_root=None):
    store.configure(db_path)
    rows = store.all_answers(plan_id=plan_id, user_id=user_id)
    df = pd.DataFrame(rows, columns=COLUMNS)

    if with_evidence and not df.empty:
        root = Path(plan_root or Config.PLAN_ROOT)
        parts = []
        for pid, group in df.groupby("plan_id"):
            plan_csv = root / pid / PLAN_FILE
            if not plan_csv.exists():
                logger.warning(f"no plan.csv for {pid}; leaving its rows unjoined")
                parts.append(group)
                continue
            plan = read_plan(plan_csv)
            parts.append(group.merge(plan, on=["variant_id", "sample_id"], how="left"))
        df = pd.concat(parts, ignore_index=True)
    return df


def export(db_path, out_path, plan_id=None, user_id=None, with_evidence=False,
           plan_root=None):
    df = frame(db_path, plan_id, user_id, with_evidence, plan_root)
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_path, index=False, float_format="%.17g")
    logger.info(f"wrote {len(df)} rows to {out_path}")
    return len(df)


def agreement(db_path, plan_id):
    """How often annotators who saw the same row gave the same answer."""
    df = frame(db_path, plan_id=plan_id)
    if df.empty:
        return {"compared": 0, "agreed": 0, "rate": None, "annotators": 0}

    grouped = df.groupby(["variant_id", "sample_id"]).choice
    multi = grouped.count()[lambda s: s > 1].index
    compared = len(multi)
    agreed = sum(1 for key in multi if grouped.nunique()[key] == 1)
    return {
        "compared": compared,
        "agreed": agreed,
        "rate": (agreed / compared) if compared else None,
        "annotators": df.user_id.nunique(),
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--db", default=Config.ANNOTATION_DB)
    parser.add_argument("--out", default="annotations_export.csv")
    parser.add_argument("--plan", default=None, help="limit to one plan id")
    parser.add_argument("--user", default=None, help="limit to one annotator")
    parser.add_argument("--with-evidence", action="store_true",
                        help="join the plan's evidence columns back on")
    parser.add_argument("--agreement", action="store_true",
                        help="report inter-annotator agreement instead of exporting")
    args = parser.parse_args(argv)

    if args.agreement:
        if not args.plan:
            logger.error("--agreement needs --plan")
            return 1
        result = agreement(args.db, args.plan)
        rate = f"{result['rate']:.1%}" if result["rate"] is not None else "n/a"
        logger.info(f"{args.plan}: {result['annotators']} annotators, "
                    f"{result['compared']} rows seen by more than one, "
                    f"{result['agreed']} agreed ({rate})")
        return 0

    export(args.db, args.out, args.plan, args.user, args.with_evidence)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
