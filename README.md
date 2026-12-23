# SV Annotation Platform

A web application for having experts hand-label structural variants, built to
produce ground truth for a genotype classifier.

Automated SV callers disagree with each other and get genotypes wrong. The
project this was built for classified each variant×sample as HomRef / Het /
HomAlt using a set of hand-picked evidence thresholds — but nobody knew how often
those thresholds were right, because there was no external truth to check them
against. This platform collects that truth: it puts a coverage plot and a genome
browser in front of an expert, records their call, and keeps enough structure
around the process that the resulting labels can actually be used.

Bundled with synthetic data, so it runs end to end without access to any cohort.

```bash
./scripts/bootstrap.sh             # uv, the two rendering tools, demo data
uv run scripts/build_plan.py       # choose what to annotate
uv run scripts/pregenerate.py      # render every image up front
uv run flask/app.py                # http://127.0.0.1:5000
```

Nothing has to be installed first beyond git and curl: uv brings its own Python,
and the two rendering tools get environments of their own.

Full setup, including the two external rendering tools, is in
[INSTALL.md](INSTALL.md).

---

## What the annotator sees

One variant in one sample per screen: a samplot image showing coverage and read
pairs across the region, an embedded IGV browser over the same locus, the
variant's attributes, and four buttons. Keyboard `1`–`4` to answer, arrows to
move. Answers are written the moment they are made.

How the platform decides which stretch of the genome each plot covers — and why
that decision is harder than it sounds — is in
[docs/breakpoints.md](docs/breakpoints.md), and in the site's own `/info` page.

## How the work is chosen

Sampling is the part that decides whether the collected labels are worth
anything, so it happens up front rather than per login.

**Variants are drawn in two layers.** A uniform layer is the only thing an
overall accuracy rate can honestly be computed from, so those rows are marked
`is_random` and the analysis can use them alone. A quota layer then tops up the
scarce SV types — INV, DUP and BND together are under a fifth of a typical
callset, and a uniform draw yields too few of each to say anything per type.

**Samples are drawn per variant**, mixing carriers with non-carrier controls.
Cohorts of this kind are often families rather than unrelated individuals, and
relatives give near-duplicate answers, so a variant's samples are spread across
families wherever the carrier pool allows. The rows are then shuffled: if
carriers were always listed first, position alone would give the answer away.

Everyone annotates the same plan. That is what makes two annotators comparable —
`scripts/export_annotations.py --agreement` reports how often they agreed.

## How it stays fast

Rendering one row means samplot and igv-reports each doing random reads against a
50 GB alignment: about 15 seconds, sometimes far worse under load. Doing that
inside a request meant a blank page for 42 seconds.

`scripts/pregenerate.py` renders a whole plan before anyone logs in, and only
then activates it — a plan whose images are still missing is never served. Pages
became file reads: **20 of them in 0.3 s**.

Generation itself was also serialised. It had been spawning a thread pool per
request, each walking the whole batch, so 15 page views produced 255 render
calls and 37 concurrent processes fighting over one disk. Checking for the output
file first could not prevent that: the file only appears ~29 s later, so every
request arriving in that window saw "missing" and started again. One pool plus an
in-flight registry keyed by variant×sample fixed it — **302 s → 108 s** to walk a
batch, worst page 112 s → 13 s, peak processes 59 → 4.

Slicing per-sample BAMs was measured and rejected: ~3% faster, and samplot
re-estimates its insert-size distribution from the reads it can see, so a sliced
BAM produced a visibly different plot. Not worth changing what an annotator sees
to save 3%.

## Administration

Set `SV_ADMIN_TOKEN` and `/admin` appears; leave it unset and the whole section
404s rather than announcing itself.

It exists because the questions an organiser asks are not the ones the annotation
page answers. How far through is each plan, and who did which part of it. How
often do two people looking at the same row say the same thing — reported as
agreement on rows both actually judged, with rows anyone marked UNK set aside and
counted separately, plus Cohen's kappa, because a task whose answers are mostly
HOMREF flatters raw agreement. Which rows they disagreed on. Who has been signing
in, and blocking anyone who should not be.

It also shows one annotator's answers against every row of any plan still on
disk, unblinded — the annotator's own progress page can only show the plan being
served, and hides the evidence, which is right for the person answering and
wrong for the person checking.

Plans are managed there too: draw one from a form, watch its images render, and
serve it — but only once every image exists, since a half-rendered plan puts the
15-second wait back in front of the annotator. Activating restarts the server in
place because the plan is read at startup: `execv` under the development server,
a HUP to the master under gunicorn, where re-execing a worker would leave a
second master behind. Deleting comes in two forms: images only, which reclaims
99% of the space while keeping the record of what was asked, and a full delete
that also drops the plan's answers, since answers to questions nobody can
reconstruct are numbers without meaning.

Exports join the answers to the evidence they were judged against, for the whole
database or one plan or one person.

## Where answers go

One SQLite database for every plan and annotator:

```sql
PRIMARY KEY (plan_id, user_id, variant_id, sample_id)
```

The earlier layout — a CSV per user per plan — could not answer "how has this
variant been called across plans", had no schema, and left every reader to
remember that repeated answers needed de-duplicating. The primary key does that
now, and two tabs no longer overwrite each other.

`scripts/migrate_csv_to_db.py` imports the old files if you have any.

## Layout

```
flask/          the application
scripts/        plan building, pre-rendering, export, demo data, install
svdata/         reading callsets from HDF5
deploy/         a systemd unit
tests/          203 checks across five suites
data/           synthetic callset and alignments
```

## Tests

```bash
./scripts/run_tests.sh              # all five suites
./scripts/run_tests.sh test_admin   # one of them
```

| Suite | | |
|---|---|---|
| `test_store` | 45 | schema, upserts, concurrency, migration |
| `test_build_plan` | 45 | sampling, subsetting, scheduling |
| `test_plan_randomness` | 15 | ten plans, checked for bias |
| `test_app_plan` | 41 | the app, over HTTP |
| `test_admin` | 57 | access, plans, users, agreement, export |

Two of them drive the site over HTTP, and the answers they submit are written by
whichever server they reach — so the script starts one with a database of its
own and deletes it afterwards. Run against the server actually in use, they
leave three test accounts sitting in `annotations.db` next to the annotators.

The randomness suite is the interesting one: it draws ten plans and checks the
uniform layer against the source distribution with a chi-square, confirms
carriers do not settle into a fixed position, and verifies that a variant drawn
twice does not pull the same samples both times. Two real bugs surfaced only
there — a family-spread rule that failed once in three hundred variants, and an
ordering choice that reused a family when a free one was available.

## The synthetic data

`scripts/make_demo_data.py` invents everything: coordinates, read sequences,
genotypes and evidence values all come from a random number generator. Nothing is
sampled from or derived from any real cohort. The alignments do carry the signals
the plots are meant to show — coverage halving across a heterozygous deletion,
doubling across a duplication, pairs spanning a breakpoint — because otherwise
there would be nothing to look at.

Its reference sequence is random, so IGV's own reference track will not agree
with it. Real alignments do not have that problem.

---

Built against a research cohort whose data is not public. The platform is
general: point `SV_VDS` and `SV_BAM_DIR` at your own callset and the same code
runs.

## License

MIT. See [LICENSE](LICENSE).
