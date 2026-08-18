# Installation

From nothing to a running site. The only things expected to be on the machine
already are **git** and **curl** — uv brings its own Python, and neither conda
nor htslib is needed anywhere.

```bash
git clone https://github.com/ifishlin/sv-annotation-platform.git
cd sv-annotation-platform
./scripts/bootstrap.sh
```

That installs everything, generates the synthetic demo data, and tells you what
to run next. It is safe to re-run: each step checks whether it has already been
done. The rest of this file is what it does, for when a step needs doing by
hand.

## 1. uv

```bash
curl -LsSf https://astral.sh/uv/install.sh | sh
export PATH="$HOME/.local/bin:$PATH"      # add to ~/.bashrc as well
```

## 2. The application

```bash
uv sync --group serve --group test
```

Six packages and their dependencies: Flask, pandas, numpy, h5py, PyTables and
pysam — the last to read alignments, both to write the demo ones and to find a
breakpoint a caller left out. `--group serve` adds gunicorn and `--group test`
the test suites.

Run everything through `uv run`, which keeps the environment in step by itself:

```bash
uv run scripts/build_plan.py
uv run tests/test_app_plan.py
```

The system Python is never used, whatever version it is; uv downloads the one
this project asks for.

## 3. The two rendering tools

samplot draws the coverage image, igv-reports builds the browser beside it.
Neither can share an environment with the application — samplot needs numpy<2
and an older matplotlib — so each gets one of its own.

```bash
uv tool install igv-reports
uv tool install --python 3.10 --with "numpy<2" \
    git+https://github.com/ryanlayer/samplot
```

Two traps, both silent:

* the `samplot` on PyPI is an unrelated placeholder at version 0.0.1, so the
  real one has to come from its repository;
* without the `numpy<2` constraint it installs cleanly and then fails at run
  time with `numpy.core.multiarray failed to import`.

Both land in `~/.local/bin`, which is where the configuration looks first —
ahead of a plain PATH lookup, because a conda base environment can shadow them
with a copy that no longer runs. To use copies from elsewhere:

```bash
export SV_SAMPLOT_BIN=/path/to/samplot
export SV_IGVREPORT_BIN=/path/to/create_report
```

Check they answer:

```bash
~/.local/bin/samplot --version        # samplot 1.3.1
~/.local/bin/create_report --help | head -1
```

## 4. Data

The bundled demo data is generated, not shipped:

```bash
uv run scripts/make_demo_data.py    # synthetic callset + alignments
```

Everything in it comes from a random number generator — coordinates, read
sequences, genotypes, evidence values. Nothing is derived from any real cohort.
The alignments do carry the signals the plots are meant to show: coverage
halving across a heterozygous deletion, doubling across a duplication, pairs
spanning a breakpoint.

For a real callset, point the configuration at it instead:

```bash
export SV_VDS=/path/to/callset.hdf5   # variants and per-sample evidence
export SV_BAM_DIR=/path/to/bam        # <sample>/<sample>.bam plus .bai
export SV_GENOME=hg19                 # must match how it was called
uv run scripts/check_data.py          # says what it can and cannot find
```

`svdata/dataset.py` documents the HDF5 layout expected.

## 5. A plan, and its images

```bash
uv run scripts/build_plan.py       # choose the rows to annotate
uv run scripts/pregenerate.py      # render every image, then activate the plan
```

`pregenerate.py` refuses to activate a plan whose images are incomplete, so a
half-rendered plan is never put in front of an annotator.

## 6. Running the tests

```bash
./scripts/run_tests.sh
```

It starts a server with a database of its own, runs all five suites against it,
and deletes it afterwards, so collected answers are never touched.

## 7. Serving it

```bash
SV_ADMIN_TOKEN=choose-something \
uv run gunicorn --workers 1 --timeout 300 --bind 127.0.0.1:8000 wsgi:application
```

**One worker.** The plan and the callset are read once at startup and held in
the process, and the administration section's render job lives in module state;
a second worker would hold its own copy of both. Concurrency comes from
`SV_MAX_THREADS`, which bounds the renders — the only slow thing here.
`--timeout 300` because the default of 30 seconds kills a worker in the middle
of rendering one.

`deploy/sv-annotation.service` is the same thing as a systemd unit.

`python flask/app.py` still works and is what to use while developing: Flask's
development server, single threaded, its debugger only on with `SV_DEBUG=1`.

Sign in with any name. The plan is shared, so a second name sees the same rows —
that is what makes two annotators comparable.

## Optional: the gene tracks

Skipped by default, because the demo variants sit at invented coordinates where
real gene models would line up with nothing. Against a real cohort both are
worth having — one per tool, since neither can read the other's format:

```bash
# samplot: GENCODE GFF3, reshaped into what it can actually draw
uv run --with pysam scripts/make_samplot_gff3.py annotations/samplot.grch37.gff3.gz
# igv-reports: UCSC refGene, with the chr prefix stripped
uv run --with pysam scripts/make_refgene.py annotations/refgene.hg19.txt.gz
```

`SV_WITH_GENES=1 ./scripts/bootstrap.sh` does that as part of the install.
`annotations/README.md` covers both tracks, including the UCSC refGene table
igv-reports takes when no hosted genome id is set.

## Every setting

| Variable | Default | What it does |
|---|---|---|
| `SV_DATA_DIR` | `./data` | Where the callset and alignments live |
| `SV_VDS` | `$SV_DATA_DIR/callset.hdf5` | The callset to draw plans from |
| `SV_BAM_DIR` | `$SV_DATA_DIR/bam` | One directory per sample |
| `SV_TWOBIT` | igv.org's `hg19.2bit` | Reference sequence; a local path renders without the network |
| `SV_IDEOGRAM` | igv.org's `cytoBand.txt.gz` | Chromosome ideogram |
| `SV_GENOME` | `hg19` | Fallback genome id, used only if `SV_TWOBIT` is cleared |
| `SV_REFGENE` | `annotations/refgene.hg19.txt.gz` | Gene track for the browser panel |
| `SV_TRANSCRIPTS` | `annotations/samplot.grch37.gff3.gz` | Gene track for samplot |
| `SV_SAMPLOT_BIN` | `~/.local/bin/samplot` | samplot executable |
| `SV_IGVREPORT_BIN` | `~/.local/bin/create_report` | igv-reports executable |
| `SV_PLAN_ROOT` | `./plans` | Where plans are written |
| `SV_PLAN_SIZE` | `30` | Variants per plan |
| `SV_ANNOTATION_DB` | `./annotations.db` | Collected answers |
| `SV_MAX_THREADS` | `4` | Concurrent renders |
| `SV_SAMPLOT_Z` | `2` | Stdevs from the mean before an insert size counts as odd |
| `SV_SECRET_KEY` | `dev` | Flask session key — change it if exposed |
| `SV_ADMIN_TOKEN` | *(unset)* | Enables `/admin`; unset means it 404s |
| `SV_DEBUG` | *(unset)* | `1` turns on Flask's debugger in the dev server |
| `SV_RENDER_ON_DEMAND` | `1` | `0` refuses to draw a missing image; for a machine that only serves |
| `SV_RENDER_HOST` | *(unset)* | Draw and render plans on this host instead, over ssh |
| `SV_RENDER_DIR` | *(unset)* | The checkout to use on that host |
| `SV_RENDER_THREADS` | `10` | Concurrent renders there |

## Rendering somewhere else

One machine holding the alignments and drawing its own plots is the simple case,
and the default. Where the alignments are too large to sit beside the site —
13.5 TB of them, in the cohort this was built for — the two jobs can be split:

```bash
export SV_RENDER_HOST=me@rendering-host      # where the alignments are
export SV_RENDER_DIR=/path/to/checkout       # this project, over there
export SV_RENDER_ON_DEMAND=0                 # and this machine must not draw

./scripts/remote_plan.sh --size 30
```

That draws the plan and renders it on the other host, copies the finished plan
back (~25 MB), checks every image arrived, points `current` at it and restarts.
The admin section's "new plan" runs the same script. It has to be initiated from
the serving side, which is also the side that verifies the copy.

`SV_RENDER_ON_DEMAND=0` matters more than it looks. Without it, a serving machine
that finds an image missing draws one from whatever alignments it has, which are
not the ones the plan was rendered from, and nothing about the resulting plot
says so.

## Working offline

A finished report embeds everything it draws — reference sequence, genes, reads
— as data URIs, but igv-reports' own template loads igv.js from a CDN, and
without it the browser panel does not appear at all. `flask/igv_template.html`
points at `flask/static/igv.min.js` instead, so reports work on a machine with
no route out. If igv-reports or igv.js is upgraded, re-copy that template from
`igv_reports/templates/variant_template.html` and re-apply the one-line change.

## Troubleshooting

**`no plan at plans/current/plan.csv`**
Run `build_plan.py` then `pregenerate.py`.

**Pages take ~15 seconds each**
Rendering is happening on demand, which means `pregenerate.py` has not finished.
Re-run it; it skips what is already there.

**`FileNotFoundError` naming samplot or create_report**
The executable is not where the configuration says. Check with
`uv tool list`.

**The IGV panel disagrees with the reference sequence**
Expected with the demo data: its reads are random sequence, while igv.js loads
the real genome. Real alignments do not have this problem.
