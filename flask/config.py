"""Configuration.

Everything that points outside the repo comes from the environment, so the same
code runs against the bundled demo data or against a real callset:

    # demo data, as shipped
    python scripts/build_plan.py

    # a real cohort
    SV_DATA_DIR=/mnt/cohort python scripts/build_plan.py
"""

import os
import shutil

BASE_DIR = os.path.dirname(__file__)
REPO_DIR = os.path.abspath(os.path.join(BASE_DIR, os.pardir))
UV_TOOL_BIN = os.path.expanduser("~/.local/bin")


def _path(env_var, *default_parts):
    return os.path.abspath(os.environ.get(env_var, os.path.join(*default_parts)))


def _tool(name, env_var):
    """Where to find samplot or create_report.

    Neither can be imported: samplot needs numpy<2 and an older matplotlib, so
    each gets an environment of its own and is run as a subprocess.
    `uv tool install` puts them in ~/.local/bin, which is preferred over a bare
    PATH lookup because a conda base environment can shadow them with a copy
    that no longer runs. Set the environment variable to override.
    """
    return (os.environ.get(env_var)
            or (os.path.join(UV_TOOL_BIN, name)
                if os.access(os.path.join(UV_TOOL_BIN, name), os.X_OK) else None)
            or shutil.which(name)
            or name)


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
    SAMPLOT_BIN = _tool("samplot", "SV_SAMPLOT_BIN")
    IGVREPORT_BIN = _tool("create_report", "SV_IGVREPORT_BIN")
    # The reference is named by file rather than by genome id. Passing --genome
    # hg19 makes igv-reports fetch igv.org's description of hg19 and add the
    # tracks it declares, and the RefSeq track it declares cannot be drawn: its
    # rows keep UCSC's "chr2" where the rest of the report says "2", so igv.js
    # shows an empty track and offers no way to decline it. Naming the reference
    # directly skips that. Either of these can be a local file — a machine with
    # hg19.2bit on disk renders without reaching the network at all.
    TWOBIT = os.environ.get("SV_TWOBIT",
                            "https://igv.org/genomes/data/hg19/hg19.2bit")
    IDEOGRAM = os.environ.get("SV_IDEOGRAM",
                              "https://igv.org/genomes/data/hg19/cytoBand.txt.gz")
    # The fallback: clear TWOBIT and igv-reports resolves the reference by id
    # again, empty track and all. Must match the build the callset was called
    # against — gene positions differ by megabases between hg19 and hg38.
    GENOME = os.environ.get("SV_GENOME", "hg19")
    # Gene models for igv-reports — the only gene track a report gets, now that
    # the reference is named by file. Built by scripts/make_refgene.py.
    REFGENE = _path("SV_REFGENE", REPO_DIR, "annotations", "refgene.hg19.txt.gz")
    # Gene models for samplot's transcript track — a different format, built by
    # scripts/make_samplot_gff3.py. See annotations/README.md.
    TRANSCRIPTS = _path("SV_TRANSCRIPTS", REPO_DIR, "annotations",
                        "samplot.grch37.gff3.gz")
    # igv-reports' own template loads igv.js from a CDN, which is the one thing
    # in a finished report that still needs the internet — everything else is
    # embedded. Ours points at flask/static/igv.min.js instead.
    IGV_TEMPLATE = os.path.join(BASE_DIR, "igv_template.html")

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
    # A variant is annotated family by family: one trio is a child with its
    # mother and father, and so three rows. Sampling whole trios is what makes
    # inheritance visible — a variant in the child and in neither parent is
    # either new in that child or not there at all, and the second is far more
    # common.
    FAMILIES_PER_VARIANT = 4
    # Share of them that should carry it, rounded up, with one control family
    # always kept back. Where the cohort cannot supply that many, the controls
    # match the carriers rather than filling the quota — see
    # build_plan.select_families.
    CARRIER_FAMILY_FRACTION = 0.7

    # ── Answers ──────────────────────────────────────────────────────────────
    # One database for every plan and annotator, so answers can be compared
    # across plans instead of being locked inside one plan's directory.
    ANNOTATION_DB = _path("SV_ANNOTATION_DB", REPO_DIR, "annotations.db")

    # ── Rendering ────────────────────────────────────────────────────────────
    MAX_THREADS = int(os.environ.get("SV_MAX_THREADS", 4))
    # Whether this machine may draw a missing image itself. True is right when it
    # holds the alignments the plan was rendered from — it fills a gap with the
    # same picture that was there. It is wrong when the rendering happened
    # somewhere else, where a gap gets filled from whatever alignments are here,
    # and nothing on screen says so. Set SV_RENDER_ON_DEMAND=0 on a machine that
    # only serves what another one rendered.
    RENDER_ON_DEMAND = os.environ.get("SV_RENDER_ON_DEMAND", "1") != "0"
    # Where rendering happens, when it does not happen here. Set these and both
    # the admin section and scripts/remote_plan.sh draw the plan on that machine
    # and copy the finished images back; leave them unset and everything is done
    # locally, which is right for one machine that holds its own alignments.
    RENDER_HOST = os.environ.get("SV_RENDER_HOST", "")
    RENDER_DIR = os.environ.get("SV_RENDER_DIR", "")
    RENDER_THREADS = int(os.environ.get("SV_RENDER_THREADS", 10))
    # How far an insert size must sit from the mean before samplot draws the
    # pair. The default of 4 stdevs shows almost nothing for insertions, whose
    # signal is a handful of shortened pairs and split reads.
    SAMPLOT_Z = int(os.environ.get("SV_SAMPLOT_Z", 2))
    # Above this, a variant is drawn as its two breakpoints rather than whole:
    # samplot reads every read in the interval it is given, so a 77 Mb deletion
    # means millions of them out of a 60 GB alignment, which never finishes.
    SAMPLOT_MAX_SPAN = int(os.environ.get("SV_SAMPLOT_MAX_SPAN", 1_000_000))
    # Overridden per plan by pregenerate.py; the app derives it from the plan
    # being served.
    VARS_REPORT_DIR = "variant_reports"


class ProductionConfig(Config):
    SECRET_KEY = os.environ.get("SV_SECRET_KEY", "change-me")


class DevelopmentConfig(Config):
    DEBUG = True
