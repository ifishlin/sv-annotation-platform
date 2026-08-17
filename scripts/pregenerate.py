"""Render every image a plan will need, before anyone logs in.

Generating a samplot image and an igv report takes ~15s of random reads against
a 50GB BAM. Doing that inside a request means the annotator stares at a blank
page; doing it here means every page is a file read.

Slicing per-sample BAMs first was measured and dropped: the plan spreads samples
across families, so each sample is used for only a few regions and the slice
costs about as much as it saves — and samplot estimates its insert-size
distribution from the reads it can see, so a sliced BAM produced a visibly
different plot.

Safe to re-run: finished rows are skipped, so an interrupted run resumes, and a
row that fails is reported rather than aborting the rest.
"""

import argparse
import logging
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "flask"))

from build_plan import (  # noqa: E402
    PLAN_FILE, VDS_FILE, activate, current_plan, previous_plans, read_plan,
)
from config import Config  # noqa: E402
from svdata import get_logger  # noqa: E402
from svdata import VariantDataset  # noqa: E402
from utils import (  # noqa: E402
    expected_outputs, generate_variant, infer_mate_locus, load_mate_loci,
    mate_key, mate_locus, samplot_extent, save_mate_loci,
)

logger = get_logger()
logger.setLevel(logging.INFO)

REPORTS_DIR = "reports"


def make_app(plan_dir, vds):
    """Minimal stand-in for the Flask app.

    generate_variant() reads its paths and binaries off app.config and the contig
    list off app.vds, so passing this keeps the offline run and the request path
    on exactly the same commands.
    """
    config = {key: getattr(Config, key) for key in dir(Config) if key.isupper()}
    config["VARS_REPORT_DIR"] = str(Path(plan_dir) / REPORTS_DIR)
    return SimpleNamespace(config=config, vds=vds)



def decide_mate_loci(plan, vds, app, reports):
    """Work out, once per variant, where its far breakpoint is.

    Callers often describe an event by one end: cue writes an inversion as a
    single base and says nothing about where it finishes, and drawn from that
    alone the plot is a window of ordinary coverage, because every pair that
    evidences the event has its other read far outside it. The alignments know,
    and this asks them.

    It asks about the variant, not about each sample, and every sample of that
    variant is then drawn the same way. Deciding per sample framed carriers in
    split view and everybody else in a single window, which told the annotator
    the answer before they had looked at anything.

    Every sample of the variant is pooled into the one search, so the answer
    cannot depend on which was asked first and does not need any one of them to
    carry enough reads alone. Nothing here consults the genotype: the carriers
    are where the evidence is, and pooling finds it without having to know which
    they are.
    """
    loci = load_mate_loci(reports)
    for variant_id, rows in plan.groupby("variant_id", sort=False):
        features = vds.features_df.loc[variant_id]
        key = mate_key(features)
        if key in loci:
            continue

        start, end = int(features["start"]), int(features["end"])
        _, _, window = samplot_extent(features.get("svtype"), start, end,
                                      features.get("svlen"))
        if mate_locus(features) or end - start > 2 * window:
            loci[key] = None            # the record says where the far end is
            continue

        if str(features.get("svtype", "")) == "INS":
            # An insertion has one breakpoint. What was inserted is not in the
            # reference at that position, so there is no far end to find — and
            # looking anyway finds one: inserted sequence is often a transposon,
            # whose reads map to its relatives elsewhere in the genome. One
            # insertion here pointed at chromosome 7, which is where that
            # sequence lives, not where this variant ends.
            loci[key] = None
            continue

        bams = [f"{app.config['BAM_DIR']}/{row.sample_id}/{row.sample_id}.bam"
                for row in rows.itertuples()]
        try:
            found = infer_mate_locus(bams, features["contig"], start)
        except Exception as error:
            logger.warning(f"could not look for the far breakpoint of "
                           f"{variant_id}: {error}")
            found = None
        if found:
            logger.info(f"{variant_id}: far breakpoint at {found[0]}:{found[1]}, "
                        f"pooled over {len(bams)} samples")
        loci[key] = list(found) if found else None

    save_mate_loci(reports, loci)
    named = sum(1 for v in loci.values() if v)
    logger.info(f"far breakpoints: {named} found from the alignments, "
                f"{len(loci) - named} taken from the record or not needed")
    return loci


def pending_rows(plan, plan_dir):
    """Plan rows whose image or report is still missing."""
    reports = Path(plan_dir) / REPORTS_DIR
    todo = []
    for row in plan.itertuples():
        outputs = expected_outputs(reports, row.variant_id, row.sample_id,
                                   row._asdict(), Config.SAMPLOT_MAX_SPAN)
        if not all(Path(path).exists() for path in outputs):
            todo.append(row)
    return todo


def pregenerate(plan_dir, workers, limit=None, dry_run=False):
    plan_dir = Path(plan_dir).resolve()
    for required in (PLAN_FILE, VDS_FILE):
        if not (plan_dir / required).exists():
            raise SystemExit(f"{plan_dir} has no {required} — was it built with "
                             f"--no-subset, or is this the right plan directory?")

    plan = read_plan(plan_dir / PLAN_FILE)
    vds = VariantDataset.load(plan_dir / VDS_FILE)
    app = make_app(plan_dir, vds)
    decide_mate_loci(plan, vds, app, str(plan_dir / REPORTS_DIR))

    todo = pending_rows(plan, plan_dir)
    if limit:
        todo = todo[:limit]
    logger.info(f"{len(plan)} rows in plan, {len(todo)} still to generate")
    if dry_run or not todo:
        return {"total": len(plan), "generated": 0, "failed": 0,
                "skipped": len(plan) - len(todo), "seconds": 0.0}

    started = time.time()
    done = failed = 0
    failures = []

    def build(row):
        features = vds.features_df.loc[row.variant_id]
        generate_variant(row.variant_id, row.sample_id, features,
                         app.config["VARS_REPORT_DIR"], app)
        return row

    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = {pool.submit(build, row): row for row in todo}
        for future in as_completed(futures):
            row = futures[future]
            try:
                future.result()
                done += 1
            except Exception as error:  # one bad row must not sink the batch
                failed += 1
                failures.append((row.variant_id, row.sample_id, str(error)))
                logger.error(f"{row.variant_id}__{row.sample_id} failed: {error}")

            if (done + failed) % 10 == 0 or (done + failed) == len(todo):
                elapsed = time.time() - started
                rate = elapsed / (done + failed)
                left = (len(todo) - done - failed) * rate
                logger.info(f"  {done + failed}/{len(todo)} "
                            f"({elapsed / 60:.1f} min elapsed, ~{left / 60:.1f} min left)")

    elapsed = time.time() - started
    # A row can also fail by producing nothing, so confirm against the files.
    still_missing = pending_rows(plan, plan_dir)
    logger.info(f"generated {done}, failed {failed}, still missing {len(still_missing)}, "
                f"took {elapsed / 60:.1f} min")
    for variant_id, sample_id, error in failures[:10]:
        logger.error(f"  {variant_id}__{sample_id}: {error}")

    return {"total": len(plan), "generated": done, "failed": failed,
            "missing": len(still_missing), "seconds": elapsed}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    # Defaults to the newest plan, not `current`: build_plan.py leaves `current`
    # alone precisely because the new plan has no images yet.
    parser.add_argument("--plan-dir", default=None,
                        help="plan to generate for (default: the most recent one)")
    parser.add_argument("--workers", type=int, default=Config.MAX_THREADS)
    parser.add_argument("--limit", type=int, default=None,
                        help="only generate this many rows (for a quick check)")
    parser.add_argument("--dry-run", action="store_true",
                        help="report what is missing without generating")
    parser.add_argument("--no-activate", action="store_true",
                        help="leave 'current' where it is even once this plan is ready")
    args = parser.parse_args(argv)

    if args.plan_dir is None:
        plans = previous_plans(Config.PLAN_ROOT)
        if not plans:
            logger.error(f"no plans under {Config.PLAN_ROOT}; run build_plan.py first")
            return 1
        args.plan_dir = str(plans[-1])
        logger.info(f"generating for the most recent plan: {plans[-1].name}")

    result = pregenerate(args.plan_dir, args.workers, args.limit, args.dry_run)
    if result.get("missing"):
        logger.error(f"{result['missing']} rows still missing; not activating")
        return 1

    # Only now is the plan safe to serve: every row has its image and report.
    plan_dir = Path(args.plan_dir).resolve()
    if args.dry_run or args.limit or args.no_activate:
        return 0
    if current_plan(Config.PLAN_ROOT) != plan_dir:
        activate(Config.PLAN_ROOT, plan_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
