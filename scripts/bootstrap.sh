#!/usr/bin/env bash
# Set up the annotation site on a machine that has none of it.
#
#   ./scripts/bootstrap.sh
#
# Installs the site, the two rendering tools and the gene track, then says what
# still has to be pointed at real data. Everything goes through uv; nothing
# needs root, and no conda or htslib is involved.
#
# Safe to re-run: each step checks whether it has already been done.

set -euo pipefail
cd "$(dirname "$0")/.."

say() { printf '\n\033[1m==> %s\033[0m\n' "$*"; }
# Where uv puts tool executables, and so where the config looks for them.
TOOL_BIN="${UV_TOOL_BIN_DIR:-$HOME/.local/bin}"
warn() { printf '\033[33m    %s\033[0m\n' "$*"; }

# ── uv ───────────────────────────────────────────────────────────────────────
if ! command -v uv >/dev/null; then
    say "Installing uv"
    curl -LsSf https://astral.sh/uv/install.sh | sh
    export PATH="$HOME/.local/bin:$PATH"
fi
say "uv $(uv --version | awk '{print $2}')"

# ── the site ─────────────────────────────────────────────────────────────────
say "Installing the site"
uv sync --group serve --group test

# ── the rendering tools ──────────────────────────────────────────────────────
# Each gets its own environment: samplot needs numpy<2 and an older matplotlib,
# and installing it beside the site drags the site's dependencies backwards.
if [ -x "$TOOL_BIN/create_report" ]; then
    say "igv-reports already installed"
else
    say "Installing igv-reports"
    uv tool install igv-reports
fi

if [ -x "$TOOL_BIN/samplot" ]; then
    say "samplot already installed ($("$TOOL_BIN/samplot" --version))"
else
    # The samplot on PyPI is an unrelated placeholder at 0.0.1, so it comes from
    # the repository. Without the numpy pin it installs and then fails at run
    # time with "numpy.core.multiarray failed to import".
    say "Installing samplot"
    uv tool install --python 3.10 --with "numpy<2" \
        git+https://github.com/ryanlayer/samplot
fi

# ── the gene tracks ──────────────────────────────────────────────────────────
# One per rendering tool: they read different formats, and neither can use what
# the other is given. Skipped by default because the demo data invents its own
# coordinates, where real gene models would sit nowhere near its variants. Worth
# building against a real cohort — SV_WITH_GENES=1, or run the scripts later.
if [ -f annotations/samplot.grch37.gff3.gz.tbi ] \
   && [ -f annotations/refgene.hg19.txt.gz.tbi ]; then
    say "Gene tracks already built"
elif [ "${SV_WITH_GENES:-0}" = "1" ]; then
    say "Building the gene tracks (downloads ~54 MB)"
    uv run --with pysam scripts/make_samplot_gff3.py \
        annotations/samplot.grch37.gff3.gz
    uv run --with pysam scripts/make_refgene.py annotations/refgene.hg19.txt.gz
else
    say "Skipping the gene tracks"
    warn "Demo variants are at invented coordinates, so gene models would not"
    warn "line up. For a real cohort: SV_WITH_GENES=1 ./scripts/bootstrap.sh"
fi

# ── what is left ─────────────────────────────────────────────────────────────
say "Checking the data"
missing=0
uv run scripts/check_data.py || missing=1

say "Done"
if [ "$missing" = 1 ]; then
    cat <<'EOF'
    The callset and the alignments are not in the repository. Point the config
    at them and re-run this script to check:

        export SV_DATA_DIR=/srv/sv_data     # the callset and <dir>/bam inside it
        export SV_VDS=/path/to/callset.hdf5 # or name them individually
        export SV_BAM_DIR=/path/to/bam      # <sample>/<sample>.bam plus .bai
EOF
else
    cat <<'EOF'
    Draw a plan and render it before anyone logs in:

        uv run scripts/build_plan.py
        uv run scripts/pregenerate.py     # activates it once every image exists

    Then serve it:

        SV_ADMIN_TOKEN=choose-something \
        uv run gunicorn --workers 1 --timeout 300 --bind 127.0.0.1:8000 wsgi:application

    deploy/sv-annotation.service does that as a systemd unit.

    Check nothing is broken with ./scripts/run_tests.sh — it runs against a
    server and a database of its own, so it never touches collected answers.
EOF
fi
