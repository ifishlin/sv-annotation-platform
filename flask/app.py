import logging
import os
import sys

import pandas as pd
from flask import (Flask, abort, redirect, render_template, request, send_file,
                   session, url_for)

# The repo root has to be importable before anything that reaches for svdata.
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

import store  # noqa: E402
from admin import admin as admin_blueprint  # noqa: E402
from config import DevelopmentConfig  # noqa: E402
from svdata import VariantDataset, get_logger  # noqa: E402
from utils import (  # noqa: E402
    describe_alt, ensure_variant, expected_outputs, for_display, mate_locus,
    panels, prefetch_batch, report_paths,
)

logger = get_logger()
logger.setLevel(logging.INFO)

app = Flask(__name__)
app.config.from_object(DevelopmentConfig)

# Everything hangs off the plan for the current period: the variants to annotate,
# the dataset they came from, the images generated for them ahead of time, and
# the answers collected against them. Keeping them together means a plan can be
# archived or reproduced as a unit.
PLAN_DIR = os.path.realpath(os.path.join(app.config['PLAN_ROOT'], "current"))
PLAN_ID = os.path.basename(PLAN_DIR)
PLAN_PATH = os.path.join(PLAN_DIR, "plan.csv")
VARS_REPORT_DIR = os.path.join(PLAN_DIR, "reports")

if not os.path.exists(PLAN_PATH):
    raise SystemExit(
        f"no plan at {PLAN_PATH} — run scripts/build_plan.py and scripts/pregenerate.py"
    )

os.makedirs(f"{VARS_REPORT_DIR}/igv", exist_ok=True)
os.makedirs(f"{VARS_REPORT_DIR}/samplot", exist_ok=True)

app.register_blueprint(admin_blueprint)
# Breakend notation is unreadable at a glance wherever it is shown.
app.jinja_env.filters["alt_label"] = describe_alt

store.configure(app.config['ANNOTATION_DB'])
logger.info(f"annotations stored in {store.path()}")

logger.info(f"START VDS LOADING (plan {os.path.basename(PLAN_DIR)})")
vds = VariantDataset.load(os.path.join(PLAN_DIR, "vds.hdf5"))
app.vds = vds
# float_precision: the default csv parser is off by an ulp on values like dhfc.
PLAN = pd.read_csv(PLAN_PATH, float_precision="round_trip")
PLAN["composite_id"] = PLAN.variant_id + "__" + PLAN.sample_id
logger.info(f"END VDS LOADING; plan holds {len(PLAN)} rows "
            f"over {PLAN.variant_id.nunique()} variants")


def annotated_rows(user_id):
    """composite_id -> this user's answers for the plan being served."""
    return store.answers_for(PLAN_ID, user_id)


def annotated_keys(user_id):
    return {key: row["choice"] for key, row in annotated_rows(user_id).items()}


def first_unanswered(user_id):
    """Index in the plan of the first row this user has not answered."""
    done = annotated_keys(user_id)
    for position, composite_id in enumerate(PLAN.composite_id):
        if composite_id not in done:
            return position
    return None  # the whole plan is done


def plan_row(position):
    row = PLAN.iloc[position]
    return row["variant_id"], row["sample_id"]


# What GATK GatherSVEvidence counted for this sample at this variant, and what
# duphold measured there. Variant-level facts come from the dataset's features;
# these three are per (variant, sample) and so live in the plan row.
# Each entry carries how to render it: counts are counts, and a fold change of
# 0.52 means something a "0.52000000001" would only obscure. numpy's integers do
# not answer to Jinja's `integer` test, so the choice is made here rather than in
# the template, where every count came out as "1.00".
EVIDENCE_FIELDS = [
    ("sr", "Split reads", "Reads clipped at a breakpoint (GatherSVEvidence)",
     lambda v: f"{int(v)}"),
    ("pe", "Discordant pairs",
     "Read pairs spanning the breakpoints (GatherSVEvidence)",
     lambda v: f"{int(v)}"),
    ("dhfc", "Depth fold change",
     "Read depth over the variant against its flanks (duphold)",
     lambda v: f"{float(v):.2f}"),
]


def row_evidence(position):
    """The numeric evidence for one plan row, in display order.

    Returned as a list rather than a dict so the template does not decide the
    order, and with the value left as None where the column is absent: an older
    plan drawn before a column existed must still render.
    """
    row = PLAN.iloc[position]
    out = []
    for column, label, note, render in EVIDENCE_FIELDS:
        value = row[column] if column in PLAN.columns else None
        shown = None if value is None or pd.isna(value) else render(value)
        out.append({"label": label, "note": note, "value": shown})
    return out

def split_composite_id(composite_id):
    variant_id, sample_id = composite_id.split("__")
    return variant_id, sample_id

@app.route("/report/<string:composite_id>")
@app.route("/report/<string:composite_id>/<string:side>")
def serve_report(composite_id, side=""):
    variant_id, sample_id = split_composite_id(composite_id)
    _, report_path = report_paths(VARS_REPORT_DIR, variant_id, sample_id, side)
    if os.path.exists(report_path):
        return send_file(report_path)
    abort(404)

@app.route("/samplot/<string:composite_id>")
@app.route("/samplot/<string:composite_id>/<string:side>")
def serve_samplot(composite_id, side=""):
    variant_id, sample_id = split_composite_id(composite_id)
    samplot_path, _ = report_paths(VARS_REPORT_DIR, variant_id, sample_id, side)
    if os.path.exists(samplot_path):
        return send_file(samplot_path)
    abort(404)

@app.route("/", methods=["GET", "POST"])
def index():
    logger.info("IN INDEX")
    if request.method == "POST":
        # get user_id from index form
        typed = request.form.get("user_id", "").strip()
        # Ids are case-insensitive: Chris and chris were becoming two people with
        # separate progress.
        user_id = store.normalise_user(typed)
        if not user_id:
            return render_template("index.html")

        if not store.is_active(user_id):
            return render_template("index.html",
                                   error="This account has been disabled.")

        if session.get("user_id") != user_id:
            session.clear()
            session["user_id"] = user_id
        store.upsert_user(user_id, typed)

        return redirect(url_for("start_batch"))

    return render_template("index.html")


@app.route("/batch")
def start_batch():
    """Jump to the first row this user has not answered.

    Kept as a route because it is where "resume" lands; the plan itself is no
    longer sliced into batches — every image is rendered before anyone logs in,
    so there is nothing to protect the annotator from.
    """
    if "user_id" not in session:
        return redirect(url_for("index"))

    user_id = session["user_id"]
    position = first_unanswered(user_id)
    if position is None:
        return render_template("no_data.html",
                               message="Every row in this plan has been annotated. "
                                       "Thank you!")
    return redirect(url_for("validate", variant_num=position))


@app.route("/validate/<int:variant_num>")
def validate(variant_num):  # noqa: PLR0915
    logger.info("IN RATE")
    if "user_id" not in session:
        return redirect(url_for("index"))

    user_id = session["user_id"]
    if not 0 <= variant_num < len(PLAN):
        variant_num = 0

    variant_id, sample_id = plan_row(variant_num)
    composite_id = f"{variant_id}__{sample_id}"
    features_dict = vds.features_df.loc[variant_id]

    # Same entry point the prefetcher uses, so if this row is already being
    # generated we wait on that work instead of starting a second copy of it.
    missing = [path for path in expected_outputs(
        VARS_REPORT_DIR, variant_id, sample_id, features_dict,
        app.config["SAMPLOT_MAX_SPAN"]) if not os.path.exists(path)]
    if missing and not app.config["RENDER_ON_DEMAND"]:
        # Drawing it here would use whatever alignments this machine happens to
        # hold, which are not the ones the plan was rendered from.
        logger.error(f"{composite_id} is missing {len(missing)} file(s) and this "
                     f"machine does not render: {os.path.basename(missing[0])}")
        return render_template("missing.html", composite_id=composite_id,
                               variant_num=variant_num, missing=len(missing),
                               plan_id=PLAN_ID, user_id=user_id,
                               plan_total=len(PLAN)), 503
    if missing:
        pending = ensure_variant(variant_id, sample_id, features_dict,
                                 VARS_REPORT_DIR, app)
        if pending is not None:
            logger.info(f"waiting for {composite_id} to be generated")
            pending.result()

    answered = annotated_rows(user_id)
    previous = answered.get(composite_id)
    prev_choice = previous["choice"] if previous else None
    prev_time = previous["updated_at"] if previous else None

    plan_done = sum(1 for k in PLAN.composite_id if k in answered)

    # Template variables:
    # user_id (str): ID of the current user
    # variant_num (int): ID of the variant being rated
    # report_url (str): URL to the HTML report for the variant
    # features (dict): Dictionary of variant features (currently empty)
    # samplot_filename (str): Filename of the samplot image for the variant
    return render_template(
        "validate.html",
        user_id=user_id,
        variant_num=variant_num,
        variant_id=variant_id,
        sample_id=sample_id,
        features=features_dict,
        evidence=row_evidence(variant_num),
        # The caller recorded one base: duphold and the evidence counts were
        # measured over that interval, not over the event, so the numbers beside
        # the picture describe a span that is not the one being drawn.
        evidence_is_narrow=int(features_dict["end"]) - int(features_dict["start"]) <= 1,
        composite_id=composite_id,
        mate=mate_locus(features_dict),
        # Usually one panel; two for a breakend, and two for a variant too long
        # to draw whole. The first is the one shown without a heading.
        panels=panels(features_dict, app.config["SAMPLOT_MAX_SPAN"]),
        prev_choice=prev_choice,
        prev_time=prev_time,
        plan_done=plan_done,
        plan_total=len(PLAN)
    )

@app.route("/submit", methods=["POST"])
def submit():
    logger.info("IN SUBMIT")
    user_id = session["user_id"]
    variant_num = int(request.form["variant_num"])
    variant_id = str(request.form["variant_id"])
    sample_id = str(request.form["sample_id"])
    choice = request.form["choice"]

    logger.info(f"answer: {user_id} {variant_id}__{sample_id} = {choice}")
    store.record(PLAN_ID, user_id, variant_id, sample_id, choice)

    next_id = variant_num + 1
    if next_id < len(PLAN):
        return redirect(url_for("validate", variant_num=next_id))
    # Batch finished: hand out the next slice of the plan.
    return redirect(url_for("start_batch"))


@app.route("/info")
def info():
    """What decides the stretch of genome a plot covers.

    Linked from the sign-in page and from every annotation screen: an annotator
    who cannot tell why one variant is drawn as two panels and another as one
    has no way to know whether an empty-looking plot means no evidence or a
    badly framed window.
    """
    return render_template("info.html")


@app.route("/logout")
def logout():
    logger.info("IN LOGOUT")
    session.clear()
    return redirect(url_for("index"))

@app.route("/resume")
def resume():
    """Jump back to the first unanswered row."""
    return redirect(url_for("start_batch"))

@app.errorhandler(404)
def page_not_found(e):
    return redirect(url_for("index"))

# Evidence tells an annotator which samples carry the variant, which is the very
# thing they are being asked to judge. The blinded view drops it; the full view
# stays reachable by URL for whoever is checking the data.
BLIND_DROP_COLS = ["ref", "alt", "is_phased", "pe", "sr", "dhfc",
                   "cue", "manta", "delly", "smoove", "is_random", "family_id",
                   # The sample id ends in _I, _M or _S, so the column repeated
                   # what was already on the row beside it.
                   "role"]


@app.route("/progress/<user_id>")
def show_progress(user_id):
    """Which rows this user has answered, without showing the evidence."""
    return _plan_table(user_id, blind=True)


@app.route("/work/<user_id>")
def show_work(user_id):
    """Every row of the plan with this user's answers alongside.

    Not linked from the UI: it shows the evidence columns.
    """
    return _plan_table(user_id, blind=False)


def _plan_table(user_id, blind):
    df = PLAN.drop(columns=["composite_id"])
    if blind:
        df = df.drop(columns=[c for c in BLIND_DROP_COLS if c in df])

    answers = store.answers_for(PLAN_ID, user_id)
    if answers:
        answered = pd.DataFrame(answers.values())[
            ["variant_id", "sample_id", "choice", "updated_at"]
        ].rename(columns={"updated_at": "timestamp"})
        df = df.merge(answered, on=["variant_id", "sample_id"], how="left")
    else:
        df = df.assign(choice="", timestamp="")

    df = for_display(df)
    annotated = int((df.choice != "").sum()) if "choice" in df else 0

    # Alternate a shade every time the variant changes, so the four rows of one
    # variant read as a block instead of four unrelated lines.
    bands, previous, band = [], None, 0
    for variant_id in df.variant_id:
        if variant_id != previous:
            previous, band = variant_id, 1 - band
        bands.append(band)

    return render_template("view.html",
                           bands=bands,
                           title=f"{'Progress' if blind else 'Full data'} — "
                                 f"{user_id} — plan {os.path.basename(PLAN_DIR)}",
                           user_id=user_id,
                           header=list(df.columns),
                           rows=list(df.itertuples(index=False, name=None)),
                           annotated=annotated)

if __name__ == "__main__":
    # Off unless asked for: the debugger offers a shell to anyone who can reach
    # a traceback. Use `gunicorn wsgi:application` to serve this for real.
    app.run(debug=os.environ.get("SV_DEBUG") == "1")

