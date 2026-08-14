"""Configuration.

Everything that points outside the repo comes from the environment, so the same
code runs against the bundled demo data or against a real callset:

    # demo data, as shipped
    python scripts/build_plan.py

    # a real cohort
    SV_DATA_DIR=/mnt/cohort python scripts/build_plan.py
"""

import os

BASE_DIR = os.path.dirname(__file__)
REPO_DIR = os.path.abspath(os.path.join(BASE_DIR, os.pardir))


def _path(env_var, *default_parts):
    return os.path.abspath(os.environ.get(env_var, os.path.join(*default_parts)))


class Config:
    SECRET_KEY = os.environ.get("SV_SECRET_KEY", "dev")

    # ── Data ─────────────────────────────────────────────────────────────────
    DATA_DIR = _path("SV_DATA_DIR", REPO_DIR, "data")
    # The callset to draw plans from; the demo one is written by
    # scripts/make_demo_data.py.
    FULL_VDS_PATH = _path("SV_VDS", DATA_DIR, "callset.hdf5")
    # One directory per sample, each holding <sample>.bam and <sample>.bam.bai.
    BAM_DIR = _path("SV_BAM_DIR", DATA_DIR, "bam")

    # ── External tools ───────────────────────────────────────────────────────
    # Looked up on PATH unless pointed somewhere specific.
    SAMPLOT_BIN = os.environ.get("SV_SAMPLOT_BIN", "samplot")
    IGVREPORT_BIN = os.environ.get("SV_IGVREPORT_BIN", "create_report")
    # igv.js genome id. Must match the build the callset was called against:
    # gene positions differ by megabases between hg19 and hg38.
    GENOME = os.environ.get("SV_GENOME", "hg19")
    # Optional gene track (UCSC refGene, bgzipped and tabix indexed). Reports are
    # generated without a gene track when this is unset.
    REFGENE = os.environ.get("SV_REFGENE", "")

    # ── Annotation plan ──────────────────────────────────────────────────────
    # A plan fixes which (variant, sample) pairs everyone annotates for the next
    # PLAN_INTERVAL_DAYS, so the images can be generated up front and every
    # annotator sees the same rows.
    PLAN_ROOT = _path("SV_PLAN_ROOT", REPO_DIR, "plans")
    PLAN_SIZE = int(os.environ.get("SV_PLAN_SIZE", 30))  # variants per plan
    PLAN_RANDOM_FRACTION = 0.7  # share drawn uniformly; the rest fills rare types
    PLAN_RARE_SVTYPES = ["INV", "DUP", "BND"]  # too scarce to appear by chance
    PLAN_MIN_PER_RARE = 3  # aim for at least this many of each rare type
    PLAN_INTERVAL_DAYS = 7  # how often to draw a new plan
    PLAN_ROLLOVER = "expire"  # expire | complete | manual
    PLAN_EXCLUDE_PREVIOUS = 3  # skip variants used by the last N plans (0 = off)
    PLAN_SEED = None  # set an int to make a plan reproducible
    SAMPLES_PER_VARIANT = 4  # how many samples to annotate per variant
    CARRIERS_PER_VARIANT = 3  # of those, how many should carry the variant

    # ── Answers ──────────────────────────────────────────────────────────────
    # One database for every plan and annotator, so answers can be compared
    # across plans instead of being locked inside one plan's directory.
    ANNOTATION_DB = _path("SV_ANNOTATION_DB", REPO_DIR, "annotations.db")

    # ── Rendering ────────────────────────────────────────────────────────────
    MAX_THREADS = int(os.environ.get("SV_MAX_THREADS", 4))
    FLANKING_SIZE = 1000  # bp of context samplot draws either side
    TEMP_DIR = _path("SV_TEMP_DIR", REPO_DIR, "temp")

    KEEP_COLS = ["id", "SampleName", "cue", "manta", "sr", "ref", "pe",
                 "smoove", "delly", "is_phased", "dhfc", "alt"]


class ProductionConfig(Config):
    SECRET_KEY = os.environ.get("SV_SECRET_KEY", "change-me")


class DevelopmentConfig(Config):
    DEBUG = True
