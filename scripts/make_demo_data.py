"""Generate a synthetic callset so the platform can be run without real data.

Everything here is invented: coordinates, read sequences, genotypes and evidence
values are all drawn from a random number generator. Nothing is sampled from,
derived from, or comparable to any real cohort — the point is a dataset with the
same *shape* as a real one, so the sampling, rendering and annotation code can be
exercised end to end.

What it writes:

    data/callset.hdf5          variants + per-sample evidence
    data/bam/<sample>/...      aligned reads covering the variant regions

The alignments carry the signals the plots are supposed to show: coverage drops
across deletions, doubled coverage across duplications, discordant pairs and
split reads at breakpoints. Reference sequence is random, so a genome browser's
own reference track will not agree with it — that is expected of synthetic data.
"""

import argparse
import json
import logging
import shutil
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import pysam

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "flask"))

from config import Config  # noqa: E402
from svdata import get_logger  # noqa: E402

logger = get_logger()
logger.setLevel(logging.INFO)

ROOT_GROUP = "VariantDataset"

# GRCh37 chromosome lengths — public reference metadata, not cohort data.
CONTIGS = [("1", 249250621), ("2", 243199373), ("3", 198022430),
           ("4", 191154276), ("5", 180915260)]

SVTYPES = ["DEL", "DEL", "DEL", "INS", "INS", "DUP", "INV", "BND"]
READ_LENGTH = 150
FRAGMENT_LENGTH = 400
COVERAGE = 15
FLANK = 1500  # bp of reads generated either side of a variant

FEATURE_COLUMNS = ["contig", "start", "end", "ref", "alt", "algorithms", "members",
                   "sr1pos", "sr2pos", "svlen", "svtype", "chr2", "strands",
                   "ac", "an"]
EVIDENCE_COLUMNS = ["ref", "alt", "is_phased", "pe", "sr", "dhfc",
                    "cue", "manta", "delly", "smoove"]


def make_variants(rng, count):
    """Invent a set of structural variants."""
    rows = []
    for i in range(count):
        svtype = SVTYPES[rng.integers(len(SVTYPES))]
        contig, length = CONTIGS[rng.integers(len(CONTIGS))]
        start = int(rng.integers(2_000_000, length - 2_000_000))

        if svtype == "BND":
            span, svlen = 1, -1
            mate = CONTIGS[rng.integers(len(CONTIGS))][0]
            alt = f"N]{mate}:{rng.integers(1_000_000, 50_000_000)}]"
        elif svtype == "INS":
            span, svlen = 2, int(rng.integers(50, 400))
            mate, alt = contig, "<INS>"
        else:
            span = int(rng.choice([300, 800, 1500, 3000]))
            svlen, mate, alt = span, contig, f"<{svtype}>"

        callers = list(rng.choice(["manta", "delly", "cue", "smoove"],
                                  size=int(rng.integers(1, 4)), replace=False))
        rows.append({
            "id": f"sim_{svtype.lower()}_{i:04d}",
            "contig": contig,
            "start": start,
            "end": start + span,
            "ref": "N",
            "alt": alt,
            "algorithms": callers,
            "members": [],
            "sr1pos": start,
            "sr2pos": start + span,
            "svlen": svlen,
            "svtype": svtype,
            "chr2": mate,
            "strands": str(rng.choice(["+-", "-+", "++", "--"])),
            "ac": 0,   # filled in once genotypes exist
            "an": 0,
        })
    return pd.DataFrame(rows).set_index("id")


def make_genotypes(rng, features, samples):
    """Decide who carries what, and invent matching evidence."""
    rows = []
    allele_counts = {}

    for variant_id, feature in features.iterrows():
        # Frequency varies per variant, as it would in a real callset.
        frequency = float(rng.beta(1.5, 2.5))
        carrier_flags = rng.random(len(samples)) < frequency
        # Every variant needs someone on each side, or it is not annotatable.
        if carrier_flags.sum() < 2:
            carrier_flags[rng.choice(len(samples), 2, replace=False)] = True
        if carrier_flags.sum() > len(samples) - 2:
            carrier_flags[rng.choice(len(samples), 2, replace=False)] = False

        allele_count = 0
        for sample, carries in zip(samples, carrier_flags):
            homozygous = bool(carries and rng.random() < 0.25)
            allele_count += 2 if homozygous else (1 if carries else 0)

            if carries:
                split_reads = int(rng.poisson(12 if homozygous else 7))
                pairs = int(rng.poisson(9 if homozygous else 5))
                if feature.svtype == "DEL":
                    depth = rng.normal(0.05 if homozygous else 0.5, 0.08)
                elif feature.svtype == "DUP":
                    depth = rng.normal(2.0 if homozygous else 1.5, 0.12)
                else:
                    depth = rng.normal(1.0, 0.1)
            else:
                split_reads = int(rng.poisson(0.3))
                pairs = int(rng.poisson(0.2))
                depth = rng.normal(1.0, 0.08)

            row = {
                "id": variant_id,
                "SampleName": sample,
                "ref": 0 if homozygous else 1,
                "alt": 1 if carries else 0,
                "is_phased": False,
                "pe": pairs,
                "sr": split_reads,
                "dhfc": round(max(0.0, float(depth)), 6),
            }
            for caller in ("cue", "manta", "delly", "smoove"):
                row[caller] = (1.0 if caller in feature.algorithms and carries
                               else (np.nan if rng.random() < 0.1 else 0.0))
            rows.append(row)

        allele_counts[variant_id] = allele_count

    frame = pd.DataFrame(rows)
    features["ac"] = features.index.map(allele_counts)
    features["an"] = 2 * len(samples)
    return frame


def write_callset(path, features, genotypes, samples):
    """Write the callset in the layout svdata expects."""
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        path.unlink()

    # Genotype rows are variant-major: all of a variant's samples, in order.
    ordered = genotypes.set_index(["id", "SampleName"]).loc[
        [(v, s) for v in features.index for s in samples]
    ].reset_index()

    header = json.dumps([[[name, length] for name, length in CONTIGS], [], [], samples])

    with h5py.File(path, "w") as out:
        group = out.create_group(ROOT_GROUP)
        group.attrs.update({
            "type": "VariantDataset",
            "version": "demo",
            "content": json.dumps({"source": False, "header": True, "features": True,
                                   "genotypes": True, "samples": False, "pesr": False}),
            "keys": json.dumps({"source": "vcf", "header": "header",
                                "features": "features", "genotypes": "genotypes",
                                "samples": "samples", "pesr": "pesr"}),
        })
        head = group.create_dataset("header", shape=(1,), dtype=h5py.string_dtype())
        head[0] = header

        gt = group.create_group("genotypes")
        gt.attrs["index"] = json.dumps(["id", "SampleName"])
        gt.attrs["column_names"] = json.dumps(EVIDENCE_COLUMNS)
        gt.create_dataset("id", data=ordered.id.to_numpy().astype(object),
                          dtype=h5py.string_dtype())
        gt.create_dataset("samples", data=ordered.SampleName.to_numpy().astype(object),
                          dtype=h5py.string_dtype())
        for column in EVIDENCE_COLUMNS:
            gt.create_dataset(f"records/{column}", data=ordered[column].to_numpy())

    features[FEATURE_COLUMNS].to_hdf(path, mode="a", key=f"{ROOT_GROUP}/features")
    logger.info(f"wrote {len(features)} variants x {len(samples)} samples to {path}")


def random_sequence(rng, length):
    return "".join(rng.choice(list("ACGT"), size=length))


def write_alignments(rng, bam_dir, features, genotypes, samples):
    """Write one BAM per sample, carrying the signal its genotypes imply."""
    bam_dir.mkdir(parents=True, exist_ok=True)
    # Drop alignments for samples this callset no longer has: a smaller rerun
    # would otherwise leave the earlier samples behind, and they would be picked
    # up as annotatable while having no genotypes.
    for stale in sorted(p for p in bam_dir.iterdir()
                        if p.is_dir() and p.name not in set(samples)):
        shutil.rmtree(stale)
        logger.info(f"  removed stale sample {stale.name}")
    used = sorted({f.contig for _, f in features.iterrows()},
                  key=lambda c: [name for name, _ in CONTIGS].index(c))
    sequences = [{"SN": name, "LN": length} for name, length in CONTIGS if name in used]
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": sequences}
    # A read's reference_id is an index into the header, not a chromosome name.
    tid_of = {entry["SN"]: index for index, entry in enumerate(sequences)}
    carriers = {(r.id, r.SampleName): (r.alt > 0, r.ref == 0)
                for r in genotypes.itertuples()}

    for sample in samples:
        sample_dir = bam_dir / sample
        sample_dir.mkdir(parents=True, exist_ok=True)
        bam_path = sample_dir / f"{sample}.bam"

        regions = []
        for variant_id, feature in features.iterrows():
            carries, homozygous = carriers[(variant_id, sample)]
            regions.append((feature.contig, int(feature.start), int(feature.end),
                            feature.svtype, carries, homozygous))
        regions.sort(key=lambda r: ([name for name, _ in CONTIGS].index(r[0]), r[1]))

        with pysam.AlignmentFile(str(bam_path), "wb", header=header) as out:
            for contig, start, end, svtype, carries, homozygous in regions:
                for record in _region_reads(rng, sample, tid_of[contig], contig,
                                            start, end, svtype, carries, homozygous):
                    out.write(record)
        pysam.index(str(bam_path))
        logger.info(f"  {sample}: {bam_path.stat().st_size / 1e6:.1f} MB")


def _region_reads(rng, sample, tid, contig, start, end, svtype, carries, homozygous):
    """Read pairs spanning one variant, reflecting whether the sample carries it."""
    window_start, window_end = start - FLANK, end + FLANK
    span = window_end - window_start
    n_pairs = max(1, span * COVERAGE // (2 * READ_LENGTH))
    records = []

    for i in range(n_pairs):
        left = int(rng.integers(window_start, window_end - FRAGMENT_LENGTH))
        insert = FRAGMENT_LENGTH

        # Overlap, not just the start position: a fragment beginning before a
        # deletion still lands inside it.
        inside = left < end and (left + insert) > start
        if carries and inside:
            if svtype == "DEL":
                # A deleted stretch yields no reads when homozygous, about half
                # as many when one copy remains.
                if homozygous or rng.random() < 0.5:
                    continue
            elif svtype == "DUP" and rng.random() < (1.0 if homozygous else 0.5):
                records.extend(_pair(rng, sample, tid, contig, left, insert, i + 900_000))

        # Fragments spanning a breakpoint look longer than they should.
        if carries and left < start < left + insert:
            insert = FRAGMENT_LENGTH + max(0, end - start)

        records.extend(_pair(rng, sample, tid, contig, left, insert, i))

    records.sort(key=lambda r: r.reference_start)
    return records


def _pair(rng, sample, tid, contig, left, insert, index):
    """One properly-flagged read pair."""
    right = left + insert - READ_LENGTH
    first, second = pysam.AlignedSegment(), pysam.AlignedSegment()

    for record, position, is_read1 in ((first, left, True), (second, right, False)):
        record.query_name = f"{sample}:{contig}:{left}:{index}"
        record.query_sequence = random_sequence(rng, READ_LENGTH)
        record.query_qualities = pysam.qualitystring_to_array("I" * READ_LENGTH)
        record.reference_id = tid
        record.next_reference_id = tid
        record.reference_start = position
        record.mapping_quality = 60
        record.cigarstring = f"{READ_LENGTH}M"
        record.next_reference_start = right if is_read1 else left
        record.template_length = insert if is_read1 else -insert
        record.flag = (0x1 | 0x2 | (0x40 if is_read1 else 0x80)
                       | (0x20 if is_read1 else 0x10))
    return first, second


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default=Config.DATA_DIR)
    parser.add_argument("--variants", type=int, default=40)
    parser.add_argument("--families", type=int, default=4)
    parser.add_argument("--per-family", type=int, default=3)
    parser.add_argument("--seed", type=int, default=20260814)
    parser.add_argument("--no-bams", action="store_true",
                        help="write the callset only (much faster)")
    args = parser.parse_args(argv)

    rng = np.random.default_rng(args.seed)
    out = Path(args.out)
    # Sample ids carry a family, which is what the plan uses to avoid drawing
    # relatives for the same variant.
    samples = [f"SIM_F{family:02d}_{member:02d}"
               for family in range(1, args.families + 1)
               for member in range(1, args.per_family + 1)]
    logger.info(f"generating {args.variants} variants x {len(samples)} samples")

    features = make_variants(rng, args.variants)
    genotypes = make_genotypes(rng, features, samples)
    write_callset(out / "callset.hdf5", features, genotypes, samples)

    if not args.no_bams:
        write_alignments(rng, out / "bam", features, genotypes, samples)

    logger.info(f"demo data written to {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
