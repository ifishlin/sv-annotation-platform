import csv
import glob
import logging
import os
import pickle
import re
import shutil
import sys
from datetime import datetime
import threading

import pandas as pd
from flask import Flask, abort, redirect, render_template, request, send_file, session, url_for, Response

# The repo root has to be importable before anything that reaches for svdata.
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

import store  # noqa: E402
from admin import admin as admin_blueprint  # noqa: E402
from config import DevelopmentConfig  # noqa: E402
from svdata import VariantDataset, get_logger  # noqa: E402
from utils import (  # noqa: E402
    available_samples, ensure_variant, mate_locus, prefetch_batch, report_paths,
)

logger = get_logger()
logger.setLevel(logging.INFO)

app = Flask(__name__)
app.config.from_object(DevelopmentConfig)
FIELDNAMES = ["user_id", "variant_id", "sample_id", "choice", "timestamp"]
TEMP_DIR = app.config['TEMP_DIR']
KEEP_COLS = app.config['KEEP_COLS']

# Everything hangs off the plan for the current period: the variants to annotate,
# the dataset they came from, the images generated for them ahead of time, and
# the answers collected against them. Keeping them together means a plan can be
# archived or reproduced as a unit.
PLAN_DIR = os.path.realpath(os.path.join(app.config['PLAN_ROOT'], "current"))
PLAN_ID = os.path.basename(PLAN_DIR)
PLAN_PATH = os.path.join(PLAN_DIR, "plan.csv")
VARS_REPORT_DIR = os.path.join(PLAN_DIR, "reports")
WORK_DIR = os.path.join(PLAN_DIR, "annotations")
ARCHIVE_DIR = os.path.join(PLAN_DIR, "archive")

if not os.path.exists(PLAN_PATH):
    raise SystemExit(
        f"no plan at {PLAN_PATH} — run scripts/build_plan.py and scripts/pregenerate.py"
    )

os.makedirs(TEMP_DIR, exist_ok=True)
os.makedirs(f"{VARS_REPORT_DIR}/igv", exist_ok=True)
os.makedirs(f"{VARS_REPORT_DIR}/samplot", exist_ok=True)
os.makedirs(WORK_DIR, exist_ok=True)
os.makedirs(ARCHIVE_DIR, exist_ok=True)

app.register_blueprint(admin_blueprint)

BAM_SAMPLES = available_samples(app.config['BAM_DIR'])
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

        os.makedirs(f"{WORK_DIR}/{user_id}", exist_ok=True)
        # Answers live in the database; this directory only holds per-plan scratch.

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
    # A session outlives both a restart and a change of plan, so this may be the
    # first time this user is seen under the current plan.
    os.makedirs(os.path.join(WORK_DIR, user_id), exist_ok=True)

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
    pending = ensure_variant(variant_id, sample_id, features_dict, VARS_REPORT_DIR, app)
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
        composite_id=composite_id,
        mate=mate_locus(features_dict),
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

def for_display(df):
    """Round and flatten a frame so the table reads at a glance."""
    out = df.copy()
    if "is_random" in out:
        # Which sampling layer the row came from; must be readable, and must not
        # be flattened by the generic boolean pass below.
        out["is_random"] = out["is_random"].map(
            lambda v: "random" if bool(v) else "quota")
    for column in out.columns:
        if pd.api.types.is_bool_dtype(out[column]):
            out[column] = out[column].map({True: "yes", False: ""})
        elif pd.api.types.is_float_dtype(out[column]):
            # Callers are 0/1 flags; only dhfc carries meaningful decimals.
            out[column] = out[column].map(
                lambda v: "" if pd.isna(v) else
                (f"{v:.0f}" if float(v).is_integer() else f"{v:.3f}")
            )
    return out.fillna("")


# Evidence tells an annotator which samples carry the variant, which is the very
# thing they are being asked to judge. The blinded view drops it; the full view
# stays reachable by URL for whoever is checking the data.
BLIND_DROP_COLS = ["ref", "alt", "is_phased", "pe", "sr", "dhfc",
                   "cue", "manta", "delly", "smoove", "is_random", "family_id"]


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

def find_variant_work_pairs(user_id):
    """{timestamp: (variant_pkl_path, work_csv_path)}"""
    variant_dir = os.path.join(ARCHIVE_DIR, user_id)   
    work_dir    = os.path.join(ARCHIVE_DIR, user_id)

    pairs = {}

    for pkl_path in glob.glob(os.path.join(variant_dir, "variants_*.pkl")):
        fname = os.path.basename(pkl_path)
        m = re.match(r"variants_(.+)\.pkl$", fname)
        if not m:
            continue
        ts = m.group(1)  # ex 2025-12-27T23-59-01 or 20251227_235901

        csv_path = os.path.join(work_dir, f"work_{ts}.csv")
        if os.path.exists(csv_path):
            pairs[ts] = (pkl_path, csv_path)

    return pairs

@app.route("/archive/<user_id>")
def show_archive(user_id):

    # # magic account cuba shows all users
    # if user_id == "cuba":
    #     user_list = [
    #         d for d in os.listdir(ARCHIVE_DIR)
    #         if os.path.isdir(os.path.join(ARCHIVE_DIR, d))
    #     ]
    # else:
    #     user_list = [user_id]

    # all_user_df = []

    # for user in user_list:
    #     pairs = find_variant_work_pairs(user)
    #     if not pairs:
    #         continue  

    #     all_batches = []

    #     for ts, (pkl_path, work_path) in pairs.items():
    #         df = pd.read_pickle(pkl_path).reset_index(drop=True)
    #         df_work = pd.read_csv(work_path)

    #         merged = df.merge(
    #             df_work[["variant_id", "sample_id", "choice"]],
    #             left_on=["id", "SampleName"],
    #             right_on=["variant_id", "sample_id"],
    #             how="inner"
    #         )

    #         merged["choice"] = merged["choice"].fillna("")
    #         merged["batch_ts"] = ts
    #         merged["user_id"] = user  

    #         print(merged)

    #         all_batches.append(merged)

    #     if all_batches:
    #         user_df = pd.concat(all_batches, ignore_index=True)

    #         user_df = user_df.sort_values("batch_ts").drop_duplicates(
    #             subset=["id", "SampleName"],
    #             keep="last"
    #         )

    #         all_user_df.append(user_df)

    # if not all_user_df:
    #     return render_template("no_data.html")

    # # merge all batches
    # big_df = pd.concat(all_user_df, ignore_index=True)
    # keep_cols = KEEP_COLS + ["choice", "batch_ts"]
    # big_df = big_df[keep_cols].fillna("")

    big_df = get_archive_df(user_id)

    # prepare for rendering
    header = list(big_df.columns)
    rows = list(big_df.itertuples(index=False, name=None))

    return render_template("view.html",
                           title=f"Archive - {user_id}",
                           user_id=user_id,
                           header=header,
                           rows=rows)



def get_archive_df(user_id):
    # magic account cuba shows all users
    if user_id == "cuba":
        user_list = [
            d for d in os.listdir(ARCHIVE_DIR)
            if os.path.isdir(os.path.join(ARCHIVE_DIR, d))
        ]
    else:
        user_list = [user_id]

    all_user_df = []

    for user in user_list:
        pairs = find_variant_work_pairs(user)
        if not pairs:
            continue  

        all_batches = []

        for ts, (pkl_path, work_path) in pairs.items():
            df = pd.read_pickle(pkl_path).reset_index(drop=True)
            df_work = pd.read_csv(work_path)

            merged = df.merge(
                df_work[["variant_id", "sample_id", "choice"]],
                left_on=["id", "SampleName"],
                right_on=["variant_id", "sample_id"],
                how="inner"
            )

            merged["choice"] = merged["choice"].fillna("")
            merged["batch_ts"] = ts
            merged["user_id"] = user

            all_batches.append(merged)

        if all_batches:
            user_df = pd.concat(all_batches, ignore_index=True)
            user_df = user_df.sort_values("batch_ts").drop_duplicates(
                subset=["id", "SampleName"],
                keep="last"
            )
            all_user_df.append(user_df)

    if not all_user_df:
        return None

    # merge all batches
    big_df = pd.concat(all_user_df, ignore_index=True)
    keep_cols = ["user_id"] + KEEP_COLS + ["choice", "batch_ts"]
    big_df = big_df[keep_cols].fillna("")

    return big_df


@app.route("/archive/<user_id>/download")
def download_archive(user_id):
    big_df = get_archive_df(user_id)
    if big_df is None:
        return render_template("no_data.html")

    csv_data = big_df.to_csv(index=False)

    return Response(
        csv_data,
        mimetype="text/csv",
        headers={
            "Content-Disposition": f'attachment; filename="archive_{user_id}.csv"'
        },
    )

if __name__ == "__main__":
    print("Flask Start")
    app.run(debug=True)

