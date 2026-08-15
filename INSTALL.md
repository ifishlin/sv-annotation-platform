# Installation

The platform is a Flask app plus a few scripts. It shells out to two external
tools to render each variant, and those are the only awkward part of the setup:
they are bioinformatics tools with their own dependencies, and one of them still
wants an older Python than the app does.

- **Python 3.12+** for the app, scripts and tests
- **[samplot](https://github.com/ryanlayer/samplot)** — draws the coverage /
  read-pair image for a region
- **[igv-reports](https://github.com/igvteam/igv-reports)** — builds the
  self-contained IGV page embedded beside it
- **samtools** (optional) — only if you want to inspect the alignments yourself

Everything else is pure Python.

---

## 1. The application

```bash
git clone <this repo>
cd sv-annotation-platform

python3 -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

## 2. The rendering tools

They are kept out of `requirements.txt` on purpose. samplot pins an older
matplotlib and, at the time of writing, is happiest on Python 3.10; installing it
into the same environment as the app tends to drag the app's dependencies
backwards. Give each one its own environment and point the app at the
executables.

### With conda (recommended)

```bash
conda create -n samplot_env -c bioconda -c conda-forge python=3.10 samplot -y
conda create -n igv_env     -c bioconda -c conda-forge python=3.11 igv-reports -y
```

### With pip and separate virtualenvs

```bash
python3.10 -m venv ~/.venvs/samplot && ~/.venvs/samplot/bin/pip install samplot
python3 -m venv ~/.venvs/igv        && ~/.venvs/igv/bin/pip install igv-reports
```

### Point the app at them

If both are already on your `PATH`, nothing to do — the defaults are `samplot`
and `create_report`. Otherwise:

```bash
export SV_SAMPLOT_BIN="$HOME/miniconda3/envs/samplot_env/bin/samplot"
export SV_IGVREPORT_BIN="$HOME/miniconda3/envs/igv_env/bin/create_report"
```

Check they answer:

```bash
"$SV_SAMPLOT_BIN" --version        # samplot 1.3.0
"$SV_IGVREPORT_BIN" --help | head -1
```

## 3. Run it

```bash
python scripts/make_demo_data.py   # synthetic callset + alignments (~30s, 33 MB)
python scripts/build_plan.py       # draw the rows to annotate (~1s)
python scripts/pregenerate.py      # render every image up front (~6 min)
python flask/app.py                # http://127.0.0.1:5000

# with the admin section
SV_ADMIN_TOKEN=choose-something python flask/app.py   # /admin
```

Sign in with any name. The plan is shared, so a second name sees the same rows —
that is what makes two annotators comparable.

## 4. Run the tests

```bash
python tests/test_store.py                 # storage: schema, upserts, concurrency
python tests/test_build_plan.py            # sampling and scheduling
python tests/test_plan_randomness.py       # ten plans, checked for bias
python tests/test_app_plan.py              # the app, over HTTP (start it first)
```

---

## Optional: a gene track

Reports render without gene annotations unless you supply a UCSC refGene table.
It must match the build your data was called against — gene positions differ by
megabases between hg19 and hg38.

```bash
curl -O https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/refGene.txt.gz
gunzip -c refGene.txt.gz | sort -k3,3 -k5,5n | bgzip > refGene.hg19.txt.gz
tabix -s 3 -b 5 -e 6 -0 refGene.hg19.txt.gz

export SV_REFGENE="$PWD/refGene.hg19.txt.gz"
```

`bgzip` and `tabix` come with samtools/htslib.

---

## Using your own data

Nothing about the platform is specific to the bundled demo. Point it at a real
callset and the same code runs:

```bash
export SV_VDS=/path/to/callset.hdf5      # variants + per-sample evidence
export SV_BAM_DIR=/path/to/bam           # <sample>/<sample>.bam plus .bai
export SV_GENOME=hg19                    # must match how it was called
python scripts/build_plan.py
```

`svdata/dataset.py` documents the HDF5 layout it expects.

### Every setting

| Variable | Default | What it does |
|---|---|---|
| `SV_DATA_DIR` | `./data` | Where the demo data lives |
| `SV_VDS` | `$SV_DATA_DIR/callset.hdf5` | The callset to draw plans from |
| `SV_BAM_DIR` | `$SV_DATA_DIR/bam` | One directory per sample |
| `SV_SAMPLOT_BIN` | `samplot` | samplot executable |
| `SV_IGVREPORT_BIN` | `create_report` | igv-reports executable |
| `SV_GENOME` | `hg19` | igv.js genome id |
| `SV_REFGENE` | *(unset)* | Optional gene track |
| `SV_PLAN_ROOT` | `./plans` | Where plans are written |
| `SV_PLAN_SIZE` | `30` | Variants per plan |
| `SV_ANNOTATION_DB` | `./annotations.db` | Collected answers |
| `SV_MAX_THREADS` | `4` | Concurrent renders |
| `SV_SECRET_KEY` | `dev` | Flask session key — change it if exposed |
| `SV_ADMIN_TOKEN` | *(unset)* | Enables `/admin`; unset means it 404s |

---

## Troubleshooting

**`no plan at plans/current/plan.csv`**
Run `scripts/build_plan.py` then `scripts/pregenerate.py`. The plan is only
activated once all of its images exist, so a half-rendered plan is never served.

**Pages take ~15 seconds each**
Rendering is happening on demand, which means `pregenerate.py` has not finished.
Re-run it; it skips what is already there.

**`FileNotFoundError` naming your samplot or create_report path**
The executable is not where `SV_SAMPLOT_BIN` / `SV_IGVREPORT_BIN` say it is.

**igv-reports fails on a track**
A `SV_REFGENE` that does not exist. Unset it to render without genes.

**The IGV panel disagrees with the reference sequence**
Expected with the demo data: its reads are random sequence, while igv.js loads
the real genome. Real alignments do not have this problem.
