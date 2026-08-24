"""Draw the annotation plan for the next period.

A plan pins down exactly which (variant, sample) pairs everyone annotates, so
the samplot images and igv reports can be generated before anyone logs in, and
two annotators can be compared on the same rows.

Variants are drawn in two layers:

* a uniform layer, which is what makes the plan usable for estimating how often
  the existing threshold rules are right — an unbiased sample is the only thing
  a rate can be computed from, so those rows are marked ``is_random``;
* a quota layer topping up the scarce SV types (INV/DUP/BND), which a uniform
  draw yields too few of to say anything per type.

Samples are then drawn per variant, mixing carriers with non-carrier controls
and shuffling them, so the annotator cannot tell which is which from position.

Only the ``features`` table of the source dataset is read in full. Genotype rows
are laid out variant-major (variant *i* occupies rows ``[264i, 264(i+1))``), so
the plan reads a few hundred slices rather than all 31M rows.
"""

import argparse
import json
import logging
import math
import os
import sys
from datetime import date, datetime, timedelta
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "flask"))

from config import Config  # noqa: E402
from svdata import get_logger  # noqa: E402

logger = get_logger()
logger.setLevel(logging.INFO)

ROOT_GROUP = "VariantDataset"
PLAN_FILE = "plan.csv"
META_FILE = "plan.json"
VDS_FILE = "vds.hdf5"
SUMMARY_FILE = "summary.txt"
CURRENT_LINK = "current"

# Columns copied from the genotype records into the plan.
EVIDENCE_COLUMNS = ["ref", "alt", "is_phased", "pe", "sr", "dhfc",
                    "cue", "manta", "delly", "smoove"]


def _decode(value):
    return value.decode() if isinstance(value, bytes) else str(value)


def family_of(sample_id):
    """Family identifier for a sample.

    The cohort is 74 families rather than unrelated individuals (ids look like
    R_<family>_<individual>_<role>), and relatives give near-duplicate answers,
    so the plan spreads a variant's samples across families where it can.
    """
    parts = sample_id.split("_")
    # Keep the prefix so the value stays a string: a bare "0270" comes back from
    # csv as the integer 270.
    return f"{parts[0]}_{parts[1]}" if len(parts) > 2 else sample_id


def samples_with_alignments(bam_dir):
    """Samples that have both a BAM and its index; others cannot be plotted."""
    found = set()
    if not os.path.isdir(bam_dir):
        logger.warning(f"BAM_DIR does not exist: {bam_dir}")
        return found

    for sample_id in os.listdir(bam_dir):
        bam = os.path.join(bam_dir, sample_id, f"{sample_id}.bam")
        if os.path.exists(bam) and os.path.exists(f"{bam}.bai"):
            found.add(sample_id)
    return found


class VariantSource:
    """Read-only view over a VariantDataset hdf5 file.

    Deliberately not VariantDataset.load(): the full cohort file holds 31M
    genotype rows (~16GB once materialised) and a plan only needs a few hundred
    of them.
    """

    def __init__(self, path):
        self.path = str(path)
        self._f = h5py.File(self.path, "r")
        group = self._f[ROOT_GROUP]
        self.variant_ids = [_decode(x) for x in group["features/axis1"][:]]
        self.index_of = {v: i for i, v in enumerate(self.variant_ids)}
        self.samples = [_decode(x) for x in group["genotypes/samples"][: self._stride(group)]]
        self.n_samples = len(self.samples)
        self.features = pd.read_hdf(self.path, key=f"{ROOT_GROUP}/features")

    @staticmethod
    def _stride(group):
        n_variants = group["features/axis1"].shape[0]
        total = group["genotypes/id"].shape[0]
        assert total % n_variants == 0, "genotype rows are not a multiple of variants"
        return total // n_variants

    def close(self):
        self._f.close()

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.close()

    def genotypes(self, variant_id):
        """Evidence rows for one variant, one row per sample."""
        i = self.index_of[variant_id]
        lo, hi = self.n_samples * i, self.n_samples * (i + 1)
        records = self._f[f"{ROOT_GROUP}/genotypes/records"]
        data = {c: records[c][lo:hi] for c in EVIDENCE_COLUMNS if c in records}
        data["sample_id"] = self.samples
        return pd.DataFrame(data)


# Where a plan may draw from. The unplaced scaffolds and the decoy are there to
# absorb reads that belong nowhere, so a variant called on one is not something
# anybody can judge by eye — there is no gene track and the alignments are mostly
# misplaced. igv-reports cannot even draw them: hg19.2bit calls GL000224.1
# "chrUn_gl000224", so asking for the reference sequence by the callset's name
# returns nothing and the report dies. Excluding them at the sampling step is the
# honest version of that — the alternative is renaming contigs to produce a
# picture of a locus nobody should be annotating.
PRIMARY_CONTIGS = {str(n) for n in range(1, 23)} | {"X", "Y"}


def select_variants(features, size, random_fraction, rare_types, min_per_rare,
                    rng, exclude=()):
    """Pick the variants for a plan: a uniform layer plus a rare-type quota."""
    on_primary = features.contig.astype(str).isin(PRIMARY_CONTIGS)
    if not on_primary.all():
        logger.info(f"skipping {int((~on_primary).sum())} variants on "
                    f"{features.contig.astype(str)[~on_primary].nunique()} "
                    f"non-primary contigs")
        features = features[on_primary]
    pool = features[~features.index.isin(set(exclude))]
    if pool.empty:
        # Every variant has been used recently. Better to repeat variants than to
        # hand annotators nothing at all.
        logger.warning("exclusions leave no variants; drawing from the full set")
        pool = features
    if len(pool) < size:
        logger.warning(f"only {len(pool)} variants available for a plan of {size}")
        size = len(pool)

    n_random = min(int(round(size * random_fraction)), len(pool))
    random_ids = list(rng.choice(pool.index.to_numpy(), size=n_random, replace=False))
    chosen = {v: True for v in random_ids}

    # Top up the scarce types, counting whatever the uniform layer already got.
    for svtype in rare_types:
        have = sum(1 for v in chosen if pool.at[v, "svtype"] == svtype)
        want = min_per_rare - have
        if want <= 0:
            continue
        candidates = pool[(pool.svtype == svtype) & (~pool.index.isin(chosen))].index
        if len(candidates) < want:
            logger.warning(
                f"{svtype}: only {len(candidates)} more available, wanted {want}"
            )
            want = len(candidates)
        for v in rng.choice(candidates.to_numpy(), size=want, replace=False):
            chosen[v] = False

    # Any quota left unspent goes back to the uniform layer, so a plan is always
    # PLAN_SIZE variants and the unbiased share never silently shrinks.
    remaining = size - len(chosen)
    if remaining > 0:
        rest = pool[~pool.index.isin(chosen)].index.to_numpy()
        for v in rng.choice(rest, size=min(remaining, len(rest)), replace=False):
            chosen[v] = True

    order = {v: i for i, v in enumerate(pool.index)}
    return dict(sorted(chosen.items(), key=lambda kv: order[kv[0]]))


def role_of(sample_id):
    """S, M or I — the last field of the id.

    Measured against the genotypes rather than taken on trust: within a family
    S and M share the fewest alleles of any pair, and every I shares with both,
    which is the pattern of two parents and their children.
    """
    parts = sample_id.split("_")
    return parts[-1] if len(parts) > 2 else ""


def carrier_family_count(n_families, fraction):
    """How many of a variant's families should be ones that carry it.

    Rounded up — asking for 70% of 9 families means 7, not 6 — but a control
    family is always kept back, because a variant nobody in the picture carries
    is the only thing that shows what the locus looks like when it is quiet.
    Asking for 100% is taken at face value.
    """
    carriers = math.ceil(n_families * fraction)
    # With a single family there is nothing to hold back: keeping the control
    # would leave the variant with nobody carrying it in the whole picture.
    if fraction < 1 and n_families > 1 and carriers >= n_families:
        carriers = n_families - 1
    return max(0, min(carriers, n_families))


def select_families(genotypes, usable, n_families, carrier_fraction, rng):
    """Pick whole trios to annotate for one variant.

    A row on its own says whether a sample looks like it carries the variant. A
    trio says something the row cannot: a variant present in the child and in
    neither parent was either new in that child or never there at all, and the
    second is far more common. So the unit of sampling is a family — a child
    with its mother and father — rather than an unrelated individual.
    """
    rows = genotypes[genotypes.sample_id.isin(usable)]
    if rows.empty:
        return rows

    rows = rows.assign(family_id=rows.sample_id.map(family_of),
                       role=rows.sample_id.map(role_of))

    complete = {}
    for family_id, members in rows.groupby("family_id"):
        parents = {role: members[members.role == role] for role in ("S", "M")}
        children = members[members.role == "I"]
        if children.empty or any(frame.empty for frame in parents.values()):
            continue  # not a whole trio here; nothing to say about inheritance
        # The child is drawn here, before the family is called a carrier or a
        # control, so that the label describes the three rows that will actually
        # be shown. Choosing it afterwards let a family count as carrying on the
        # strength of a sibling who never appeared, and the trio came out empty.
        child = children.iloc[int(rng.integers(len(children)))]
        complete[family_id] = (parents["S"].iloc[0], parents["M"].iloc[0], child)

    if not complete:
        return rows.iloc[0:0]

    def carries(entry):
        return bool(any(member.alt > 0 for member in entry))

    carrier_ids = [f for f, entry in complete.items() if carries(entry)]
    control_ids = [f for f, entry in complete.items() if not carries(entry)]

    n_families = min(n_families, len(complete))
    want_carriers = carrier_family_count(n_families, carrier_fraction)
    take_c = min(want_carriers, len(carrier_ids))

    if not take_c:
        # Nobody in a whole trio carries it — the carriers, if any, are in
        # families that cannot supply one, or are siblings who were not drawn.
        # One family is enough to show what the locus looks like; four would be
        # twelve screens of nothing.
        take_n = min(1, len(control_ids))
    elif take_c < want_carriers:
        # Most variants in the cohort are carried by one or two families, so
        # asking for three and padding the rest with controls produced twelve
        # screens of which nine were quiet: 83% of a plan showed nothing. Where
        # the carriers run out, the controls stop at the same number instead of
        # filling the quota, and the variant is drawn from fewer families.
        take_n = min(take_c, len(control_ids))
    else:
        take_n = min(n_families - take_c, len(control_ids))
        # Whichever pool runs dry, the other covers for it: a variant carried by
        # almost every family has no controls to offer, and one carried by
        # nobody has no carriers.
        if (short := n_families - take_c - take_n) > 0:
            take_c = min(take_c + short, len(carrier_ids))
        if (short := n_families - take_c - take_n) > 0:
            take_n = min(take_n + short, len(control_ids))

    def draw(ids, count):
        if count <= 0 or not ids:
            return []
        return list(rng.choice(np.array(ids, dtype=object), size=count, replace=False))

    picked = draw(carrier_ids, take_c) + draw(control_ids, take_n)
    rng.shuffle(picked)

    frames = []
    for family_id in picked:
        father, mother, child = complete[family_id]
        # Always child, mother, father — the roles are written in the sample ids
        # anyway, so shuffling them hid nothing and only made the order of the
        # three screens unpredictable. The child was drawn at random above:
        # preferring one who carries the variant put the carriers in known
        # positions once the order was fixed, which is a pattern an annotator
        # would learn within a plan.
        frames.append(pd.DataFrame([child, mother, father]))

    # Families stay together and in one order, so the three screens of a trio
    # are consecutive; only the order of the families themselves is random.
    return pd.concat(frames)


def build_plan(source, usable, cfg, rng, exclude=()):
    """Assemble the plan table."""
    chosen = select_variants(
        source.features, cfg["size"], cfg["random_fraction"], cfg["rare_svtypes"],
        cfg["min_per_rare"], rng, exclude=exclude,
    )

    frames = []
    for variant_id, is_random in chosen.items():
        picked = select_families(
            source.genotypes(variant_id), usable,
            cfg["families_per_variant"], cfg["carrier_fraction"], rng,
        )
        if picked.empty:
            logger.warning(f"{variant_id}: no usable samples, dropped from plan")
            continue
        feature = source.features.loc[variant_id]
        frames.append(picked.assign(
            variant_id=variant_id,
            svtype=feature.svtype,
            # The breakend notation, kept apart from the genotype's `alt` flag.
            variant_alt=feature.alt,
            contig=feature.contig,
            start=int(feature.start),
            end=int(feature.end),
            svlen=int(feature.svlen),
            is_random=is_random,
        ))

    if not frames:
        raise RuntimeError("no variants could be planned")

    plan = pd.concat(frames, ignore_index=True)
    lead = ["variant_id", "sample_id", "svtype", "is_random", "family_id", "role",
            "contig", "start", "end", "svlen", "variant_alt"]
    return plan[lead + [c for c in plan.columns if c not in lead]]


def write_subset(source, variant_ids, out_path):
    """Write a VariantDataset holding just this plan's variants."""
    idx = [source.index_of[v] for v in variant_ids]
    stride = source.n_samples
    group = source._f[ROOT_GROUP]

    def gather(dataset):
        return np.concatenate([dataset[stride * i: stride * (i + 1)] for i in idx])

    records = group["genotypes/records"]
    gathered = {c: gather(records[c]) for c in records}
    gt_id, gt_samples = gather(group["genotypes/id"]), gather(group["genotypes/samples"])
    header = group["header"][:]
    root_attrs, gt_attrs = dict(group.attrs), dict(group["genotypes"].attrs)

    with h5py.File(out_path, "w") as out:
        out_group = out.create_group(ROOT_GROUP)
        out_group.attrs.update(root_attrs)
        hdr = out_group.create_dataset("header", shape=header.shape,
                                       dtype=h5py.string_dtype())
        hdr[:] = header
        gt = out_group.create_group("genotypes")
        gt.attrs.update(gt_attrs)
        gt.create_dataset("id", shape=gt_id.shape, dtype=h5py.string_dtype(), data=gt_id)
        gt.create_dataset("samples", shape=gt_samples.shape,
                          dtype=h5py.string_dtype(), data=gt_samples)
        for name, values in gathered.items():
            gt.create_dataset(f"records/{name}", shape=values.shape,
                              dtype=values.dtype, data=values)

    # features go through pandas: the hdf5 block layout differs between files and
    # copying blocks by hand mixes up the dtypes.
    source.features.loc[list(variant_ids)].to_hdf(
        out_path, mode="a", key=f"{ROOT_GROUP}/features"
    )


def summarise(plan, features, settings):
    """Human-readable account of what was drawn and how it compares to the source."""
    per_variant = plan.drop_duplicates("variant_id")
    carriers = plan.groupby("variant_id").alt.apply(lambda s: (s > 0).sum())
    families = plan.groupby("variant_id").family_id.nunique()
    # A family counts as carrying if anybody in its trio does.
    families_carrying = (plan.assign(has=plan.alt > 0)
                         .groupby(["variant_id", "family_id"]).has.any()
                         .groupby("variant_id").sum())
    source_mix = features.svtype.value_counts(normalize=True)

    lines = [
        "Annotation plan",
        "=" * 60,
        f"generated at        {settings['generated_at']}",
        f"plan id             {settings['plan_id']}",
        f"start date          {settings['start_date']}  "
        f"(runs {settings['interval_days']} days, rollover={settings['rollover']})",
        f"source dataset      {settings['source_vds']}",
        f"seed                {settings['seed'] if settings['seed'] is not None else 'none (not reproducible)'}",
        "",
        "Settings",
        "-" * 60,
        f"variants requested  {settings['size']}",
        f"random fraction     {settings['random_fraction']}",
        f"rare svtypes        {', '.join(settings['rare_svtypes'])} "
        f"(at least {settings['min_per_rare']} each)",
        f"families per variant {settings['families_per_variant']} "
        f"({settings['carrier_families']} of them carrying, the rest controls; "
        f"{settings['carrier_fraction']:.0%} requested, rounded up)",
        f"rows per variant    three per family — a child with its mother and "
        f"father — and fewer families where the cohort cannot supply the "
        f"carrying ones asked for",
        f"excluded variants   {settings['excluded']} (used by the last "
        f"{settings['exclude_previous']} plans)",
        "",
        "Result",
        "-" * 60,
        f"variants            {plan.variant_id.nunique()}",
        f"rows to annotate    {len(plan)}",
        f"unbiased layer      {int(per_variant.is_random.sum())} variants "
        f"({int(per_variant.is_random.sum()) / max(1, len(per_variant)):.0%}) "
        "— use only these to estimate an overall rate",
        f"quota layer         {int((~per_variant.is_random).sum())} variants",
        f"distinct samples    {plan.sample_id.nunique()}",
        f"distinct families   {plan.family_id.nunique()}",
        "",
        "SV types (plan vs source)",
        "-" * 60,
    ]

    counts = per_variant.svtype.value_counts()
    for svtype in counts.index:
        share = counts[svtype] / len(per_variant)
        lines.append(f"{svtype:<6} {counts[svtype]:>4}  {share:>6.1%}   "
                     f"source {source_mix.get(svtype, 0):>6.1%}")

    lines += [
        "",
        "SV length",
        "-" * 60,
    ]
    bins = pd.cut(per_variant.svlen, [-2, 0, 50, 500, 5000, 50000, 10**9],
                  labels=["<=0 (BND)", "1-50", "51-500", "501-5k", "5k-50k", ">50k"])
    for label, count in bins.value_counts().sort_index().items():
        lines.append(f"{str(label):<12} {count:>4}")

    lines += [
        "",
        "Per variant",
        "-" * 60,
        f"carriers            min {carriers.min()}, median {int(carriers.median())}, "
        f"max {carriers.max()}",
        f"families             min {families.min()}, median {int(families.median())}, "
        f"max {families.max()}",
        f"families carrying    min {families_carrying.min()}, "
        f"median {int(families_carrying.median())}, max {families_carrying.max()}",
        f"variants with fewer carrying families than asked for  "
        f"{int((families_carrying < settings['carrier_families']).sum())}",
        "",
        "The three rows of a family are consecutive and always in the order",
        "child, mother, father. The families themselves are in random order, so",
        "position does not reveal which of them carries the variant.",
        "",
    ]
    return "\n".join(lines)


def read_plan(path):
    """Load a plan.csv.

    float_precision="round_trip" because the default parser is off by an ulp on
    values like dhfc, which is enough to make the plan disagree with the dataset
    it was drawn from.
    """
    return pd.read_csv(path, float_precision="round_trip")


def new_plan_dir(plan_root, today, now=None):
    """A directory named for the moment the plan was drawn.

    Drawing twice in a day is normal while tuning parameters, and the second run
    must not overwrite the first: its images and answers are still referenced by
    anything already archived against it. The time tag keeps them apart and says
    which is which at a glance.
    """
    now = now or datetime.now()
    base = Path(plan_root) / f"{today.isoformat()}T{now:%H%M%S}"
    while base.exists():  # same second, vanishingly unlikely
        now += timedelta(seconds=1)
        base = Path(plan_root) / f"{today.isoformat()}T{now:%H%M%S}"
    return base


def raises_not_ready(plan_root, plan_dir):
    """Does activating this plan get refused for want of images? For tests."""
    try:
        activate(plan_root, plan_dir)
    except RuntimeError:
        return True
    return False


def previous_plans(plan_root):
    """Existing plan directories, oldest first."""
    root = Path(plan_root)
    if not root.is_dir():
        return []
    # `current` is a symlink into this directory; counting it would double every
    # plan and make the scheduler think it had already run.
    return sorted(d for d in root.iterdir()
                  if d.is_dir() and not d.is_symlink() and (d / PLAN_FILE).exists())


def plan_readiness(plan_dir):
    """Is every image this plan needs on disk?

    Recomputed rather than stored: deleting a plan's images to reclaim space has
    to take it out of service, and a flag written at generation time would go on
    claiming otherwise.
    """
    plan_dir = Path(plan_dir)
    plan_file = plan_dir / PLAN_FILE
    if not plan_file.exists():
        return {"ready": False, "missing": 0, "total": 0, "reason": "no plan.csv"}

    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "flask"))
    from utils import expected_outputs  # noqa: PLC0415 — avoids a circular import

    plan = read_plan(plan_file)
    reports = plan_dir / "reports"
    missing = 0
    for row in plan.itertuples():
        outputs = expected_outputs(reports, row.variant_id, row.sample_id,
                                   row._asdict())
        missing += sum(1 for path in outputs if not Path(path).exists())
    total = len(plan)
    return {"ready": missing == 0, "missing": missing, "total": total,
            "reason": "" if missing == 0 else f"{missing} files missing"}


def activate(plan_root, plan_dir, force=False):
    """Point `current` at a plan. The app reads this on startup.

    Refuses a plan whose images are incomplete: serving one means annotators wait
    ~15s per page while it renders, which is the thing pregeneration exists to
    avoid.
    """
    state = plan_readiness(plan_dir)
    if not state["ready"] and not force:
        raise RuntimeError(
            f"{Path(plan_dir).name} is not ready ({state['reason']}); "
            "run scripts/pregenerate.py first")

    link = Path(plan_root) / CURRENT_LINK
    if link.is_symlink() or link.exists():
        link.unlink()
    link.symlink_to(Path(plan_dir).name)
    logger.info(f"activated {Path(plan_dir).name}; restart the app to pick it up")


def current_plan(plan_root):
    link = Path(plan_root) / CURRENT_LINK
    return link.resolve() if link.exists() else None


def plan_is_due(plan_root, interval_days, today, rollover):
    """Whether a new plan should be drawn now.

    Measured against the most recently *drawn* plan rather than the active one:
    a plan is activated only after its images exist, so keying the schedule off
    `current` would leave the clock stuck on the last activated plan and redraw
    every single day.
    """
    drawn = previous_plans(plan_root)
    if not drawn:
        return True, "no plan yet"
    if rollover == "manual":
        return False, "rollover is manual"

    latest = drawn[-1]
    meta = json.loads((latest / META_FILE).read_text())
    started = date.fromisoformat(meta["start_date"])
    due = started + timedelta(days=interval_days)
    if today < due:
        return False, f"latest plan ({latest.name}) runs until {due}"

    # "complete" waits on the plan people are actually annotating, which is the
    # active one, not necessarily the last one drawn.
    serving = current_plan(plan_root) or latest
    if rollover == "complete" and not plan_complete(serving):
        return False, f"{serving.name} is past due but unfinished"
    return True, f"latest plan expired on {due}"


def plan_complete(plan_dir):
    """True when every row of the plan has been annotated by someone."""
    plan = read_plan(plan_dir / PLAN_FILE)
    annotations = plan_dir / "annotations"
    if not annotations.is_dir():
        return False

    done = set()
    for work in annotations.glob("*/work.csv"):
        frame = read_plan(work)
        done |= set(zip(frame.variant_id, frame.sample_id))
    return done >= set(zip(plan.variant_id, plan.sample_id))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vds", default=Config.FULL_VDS_PATH)
    parser.add_argument("--bam-dir", default=Config.BAM_DIR)
    parser.add_argument("--plan-root", default=Config.PLAN_ROOT)
    parser.add_argument("--size", type=int, default=Config.PLAN_SIZE)
    parser.add_argument("--random-fraction", type=float,
                        default=Config.PLAN_RANDOM_FRACTION)
    parser.add_argument("--min-per-rare", type=int, default=Config.PLAN_MIN_PER_RARE)
    parser.add_argument("--families-per-variant", type=int,
                        default=Config.FAMILIES_PER_VARIANT,
                        help="trios per variant; each contributes three rows")
    parser.add_argument("--carrier-fraction", type=float,
                        default=Config.CARRIER_FAMILY_FRACTION,
                        help="share of them that should carry it, rounded up")
    parser.add_argument("--interval-days", type=int, default=Config.PLAN_INTERVAL_DAYS)
    parser.add_argument("--rollover", default=Config.PLAN_ROLLOVER,
                        choices=["expire", "complete", "manual"])
    parser.add_argument("--exclude-previous", type=int,
                        default=Config.PLAN_EXCLUDE_PREVIOUS)
    parser.add_argument("--seed", type=int, default=Config.PLAN_SEED)
    parser.add_argument("--date", default=None,
                        help="treat this ISO date as today (for scheduling tests)")
    parser.add_argument("--force", action="store_true",
                        help="draw a plan even if the current one is still running")
    parser.add_argument("--no-subset", action="store_true",
                        help="skip writing the per-plan hdf5 subset")
    parser.add_argument("--activate", action="store_true",
                        help="point 'current' at the new plan straight away, "
                             "before its images exist")
    args = parser.parse_args(argv)

    today = date.fromisoformat(args.date) if args.date else date.today()
    plan_root = Path(args.plan_root)
    plan_root.mkdir(parents=True, exist_ok=True)

    due, reason = plan_is_due(plan_root, args.interval_days, today, args.rollover)
    if not due and not args.force:
        logger.info(f"no new plan needed: {reason}")
        return 0
    logger.info(f"drawing a new plan: {reason if due else 'forced'}")

    out_dir = new_plan_dir(plan_root, today)
    out_dir.mkdir(parents=True)

    exclude = set()
    if args.exclude_previous:
        for previous in previous_plans(plan_root)[-args.exclude_previous:]:
            exclude |= set(read_plan(previous / PLAN_FILE).variant_id)
        logger.info(f"excluding {len(exclude)} variants used by recent plans")

    rng = np.random.default_rng(args.seed)
    usable = samples_with_alignments(args.bam_dir)
    logger.info(f"{len(usable)} samples have an indexed BAM")

    with VariantSource(args.vds) as source:
        logger.info(f"source holds {len(source.variant_ids)} variants "
                    f"x {source.n_samples} samples")
        plan = build_plan(source, usable, {
            "size": args.size,
            "random_fraction": args.random_fraction,
            "rare_svtypes": Config.PLAN_RARE_SVTYPES,
            "min_per_rare": args.min_per_rare,
            "families_per_variant": args.families_per_variant,
            "carrier_fraction": args.carrier_fraction,
        }, rng, exclude=exclude)

        # %.17g so the evidence values survive the csv round trip exactly.
        plan.to_csv(out_dir / PLAN_FILE, index=False, float_format="%.17g")
        if not args.no_subset:
            write_subset(source, list(dict.fromkeys(plan.variant_id)),
                         out_dir / VDS_FILE)
        features = source.features  # kept for the summary, written below

    settings = {
        "plan_id": out_dir.name,
        "generated_at": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
        "start_date": today.isoformat(),
        "interval_days": args.interval_days,
        "rollover": args.rollover,
        "source_vds": args.vds,
        "size": int(plan.variant_id.nunique()),
        "requested_size": args.size,
        "rows": int(len(plan)),
        "families_per_variant": args.families_per_variant,
        "carrier_fraction": args.carrier_fraction,
        "carrier_families": carrier_family_count(args.families_per_variant,
                                                 args.carrier_fraction),
        "random_fraction": args.random_fraction,
        "rare_svtypes": Config.PLAN_RARE_SVTYPES,
        "min_per_rare": args.min_per_rare,
        "exclude_previous": args.exclude_previous,
        "excluded": len(exclude),
        "seed": args.seed,
    }
    (out_dir / META_FILE).write_text(json.dumps(settings, indent=2))
    (out_dir / SUMMARY_FILE).write_text(summarise(plan, features, settings))

    logger.info(f"plan written to {out_dir}: {plan.variant_id.nunique()} variants, "
                f"{len(plan)} rows, {int(plan.is_random.sum())} of them unbiased")

    # Drawing a plan must not switch the app over to it: its images do not exist
    # yet, and a restart in between would drop annotators onto an empty plan with
    # every page waiting on generation. pregenerate.py activates it once the
    # images are actually there.
    if args.activate or current_plan(plan_root) is None:
        # Bootstrapping: with no plan at all the app cannot start, so the first
        # one is served even though its images are still to come.
        activate(plan_root, out_dir, force=True)
    else:
        logger.info(f"'{CURRENT_LINK}' still points at "
                    f"{current_plan(plan_root).name}; run scripts/pregenerate.py "
                    f"--plan-dir {out_dir} to generate and activate it")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
