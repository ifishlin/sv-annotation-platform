"""Administration: plans, annotators, statistics, export.

Kept apart from the annotation app because it answers a different question. The
annotation app serves one plan to one person; this one looks across every plan
and everyone, and can change what is being served.

Guarded by SV_ADMIN_TOKEN. Without it the whole section 404s rather than 403s —
an unconfigured admin area should not advertise that it exists.
"""

import functools
import io
import json
import os
import subprocess
import sys
import threading
from datetime import datetime
from pathlib import Path

import pandas as pd
from flask import (Blueprint, Response, abort, current_app, redirect,
                   render_template, request, session, url_for)

import store
from svdata import get_logger

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))

from build_plan import (  # noqa: E402
    META_FILE, PLAN_FILE, SUMMARY_FILE, activate, current_plan,
    plan_readiness, previous_plans, read_plan,
)

logger = get_logger()
admin = Blueprint("admin", __name__, url_prefix="/admin")

# One generation job at a time: two would fight over the same disk and the
# progress display could only describe one of them.
_job_lock = threading.Lock()
_job = None


def token():
    return os.environ.get("SV_ADMIN_TOKEN", "")


def requires_admin(view):
    @functools.wraps(view)
    def wrapper(*args, **kwargs):
        if not token():
            abort(404)  # not configured; do not reveal the section exists
        if not session.get("is_admin"):
            return redirect(url_for("admin.login", next=request.path))
        return view(*args, **kwargs)
    return wrapper


# ── plans on disk ────────────────────────────────────────────────────────────

def plan_root():
    return Path(current_app.config["PLAN_ROOT"])


def plan_summary(plan_dir):
    """What the plan list needs to know about one plan."""
    plan_dir = Path(plan_dir)
    meta = {}
    if (plan_dir / META_FILE).exists():
        meta = json.loads((plan_dir / META_FILE).read_text())

    state = plan_readiness(plan_dir)
    active = current_plan(plan_root())
    return {
        "plan_id": plan_dir.name,
        "exists": plan_dir.exists(),
        "variants": meta.get("size"),
        "rows": meta.get("rows", state["total"]),
        "start_date": meta.get("start_date", ""),
        "interval_days": meta.get("interval_days"),
        "ready": state["ready"],
        "missing": state["missing"],
        "is_current": active is not None and active.name == plan_dir.name,
    }


def known_plans():
    """Every plan on disk, plus any the database knows of but disk does not.

    A plan whose directory was removed still has answers attached to it, and
    hiding it would quietly drop them out of the totals.
    """
    on_disk = {d.name: plan_summary(d) for d in previous_plans(plan_root())}
    totals = {t["plan_id"]: t for t in store.plan_totals()}

    for plan_id in totals:
        if plan_id not in on_disk:
            on_disk[plan_id] = {
                "plan_id": plan_id, "exists": False, "variants": None,
                "rows": None, "start_date": "", "interval_days": None,
                "ready": False, "missing": None, "is_current": False,
            }

    for plan_id, entry in on_disk.items():
        entry.update({
            "answers": totals.get(plan_id, {}).get("answers", 0),
            "rows_touched": totals.get(plan_id, {}).get("rows_touched", 0),
            "annotators": totals.get(plan_id, {}).get("annotators", 0),
            "last_seen": totals.get(plan_id, {}).get("last_seen", ""),
        })
        if entry["rows"]:
            entry["progress"] = entry["rows_touched"] / entry["rows"]
        else:
            entry["progress"] = None
    return sorted(on_disk.values(), key=lambda e: e["plan_id"], reverse=True)


# ── generation job ───────────────────────────────────────────────────────────

def job_state():
    return dict(_job) if _job else None


def _run_job(plan_dir, workers):
    """Render a plan's images in the background, reporting progress."""
    global _job
    from pregenerate import pending_rows, pregenerate  # noqa: PLC0415

    try:
        plan = read_plan(Path(plan_dir) / PLAN_FILE)
        _job.update({"total": len(plan), "done": len(plan) - len(pending_rows(plan, plan_dir))})

        watcher = threading.Event()

        def poll():
            while not watcher.wait(5):
                try:
                    remaining = len(pending_rows(plan, plan_dir))
                    _job["done"] = len(plan) - remaining
                except Exception:  # a half-written directory should not kill the job
                    pass

        threading.Thread(target=poll, daemon=True).start()
        result = pregenerate(plan_dir, workers)
        watcher.set()
        _job.update({"done": _job["total"] - result.get("missing", 0),
                     "finished": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
                     "status": "done" if not result.get("missing") else "incomplete"})
    except Exception as error:
        logger.error(f"generation job failed: {error}")
        _job.update({"status": "failed", "error": str(error),
                     "finished": datetime.now().strftime("%Y-%m-%d %H:%M:%S")})
    finally:
        _job_lock.release()


def start_job(plan_dir, workers):
    """Begin rendering, unless something is already rendering."""
    global _job
    if not _job_lock.acquire(blocking=False):
        return False
    _job = {"plan_id": Path(plan_dir).name, "status": "running", "done": 0,
            "total": None, "started": datetime.now().strftime("%Y-%m-%d %H:%M:%S")}
    threading.Thread(target=_run_job, args=(plan_dir, workers), daemon=True).start()
    return True


# ── routes ───────────────────────────────────────────────────────────────────

@admin.route("/login", methods=["GET", "POST"])
def login():
    if not token():
        abort(404)
    error = None
    if request.method == "POST":
        if request.form.get("token") == token():
            session["is_admin"] = True
            return redirect(request.args.get("next") or url_for("admin.overview"))
        error = "Incorrect token."
    return render_template("admin/login.html", error=error)


@admin.route("/logout")
def logout():
    session.pop("is_admin", None)
    return redirect(url_for("index"))


@admin.route("/")
@requires_admin
def overview():
    plans = known_plans()
    for entry in plans:
        entry["agreement"] = store.overlap_stats(entry["plan_id"])

    users = store.all_users()
    return render_template(
        "admin/overview.html",
        plans=plans,
        users=users,
        choices=store.choice_distribution(),
        total_answers=sum(p["answers"] for p in plans),
        active_users=sum(1 for u in users if u["status"] == "active"),
        job=job_state(),
    )


@admin.route("/plans")
@requires_admin
def plans():
    return render_template("admin/plans.html", plans=known_plans(), job=job_state())


@admin.route("/plans/<plan_id>")
@requires_admin
def plan_detail(plan_id):
    entry = next((p for p in known_plans() if p["plan_id"] == plan_id), None)
    if entry is None:
        abort(404)

    directory = plan_root() / plan_id
    summary = ""
    if (directory / SUMMARY_FILE).exists():
        summary = (directory / SUMMARY_FILE).read_text()

    users, pairs = store.pairwise_agreement(plan_id)
    return render_template(
        "admin/plan_detail.html",
        plan=entry,
        summary=summary,
        contribution=store.contribution(plan_id),
        agreement=store.overlap_stats(plan_id),
        pair_users=users,
        pairs=pairs,
        disagreements=store.disagreements(plan_id),
        job=job_state(),
    )


@admin.route("/plans/new", methods=["GET", "POST"])
@requires_admin
def new_plan():
    config = current_app.config
    if request.method == "POST":
        form = request.form
        command = [
            sys.executable, str(REPO_ROOT / "scripts" / "build_plan.py"),
            "--plan-root", str(plan_root()),
            "--size", form.get("size", str(config["PLAN_SIZE"])),
            "--samples-per-variant", form.get("samples", str(config["SAMPLES_PER_VARIANT"])),
            "--carriers-per-variant", form.get("carriers", str(config["CARRIERS_PER_VARIANT"])),
            "--min-per-rare", form.get("min_rare", str(config["PLAN_MIN_PER_RARE"])),
            "--exclude-previous", form.get("exclude", str(config["PLAN_EXCLUDE_PREVIOUS"])),
            "--vds", form.get("vds") or config["FULL_VDS_PATH"],
            "--force",
        ]
        if form.get("seed"):
            command += ["--seed", form["seed"]]

        result = subprocess.run(command, capture_output=True, text=True)
        if result.returncode != 0:
            return render_template("admin/new_plan.html", config=config,
                                   error=result.stderr[-2000:], job=job_state())
        newest = previous_plans(plan_root())[-1]
        return redirect(url_for("admin.plan_detail", plan_id=newest.name))

    return render_template("admin/new_plan.html", config=config, error=None,
                           job=job_state())


@admin.route("/plans/<plan_id>/generate", methods=["POST"])
@requires_admin
def generate(plan_id):
    directory = plan_root() / plan_id
    if not (directory / PLAN_FILE).exists():
        abort(404)
    if not start_job(directory, current_app.config["MAX_THREADS"]):
        logger.warning("a generation job is already running")
    return redirect(url_for("admin.plan_detail", plan_id=plan_id))


@admin.route("/job")
@requires_admin
def job_status():
    return json.dumps(job_state() or {}), 200, {"Content-Type": "application/json"}


@admin.route("/plans/<plan_id>/activate", methods=["POST"])
@requires_admin
def activate_plan(plan_id):
    directory = plan_root() / plan_id
    try:
        activate(plan_root(), directory)
    except RuntimeError as error:
        return render_template("admin/message.html", title="Cannot activate",
                               message=str(error),
                               back=url_for("admin.plan_detail", plan_id=plan_id))

    # The plan is read once at startup, so serving a different one means coming
    # back as a new process. execv replaces this one in place: same pid, same
    # socket, no supervisor needed to bring it back.
    def restart():
        logger.info(f"restarting to serve {plan_id}")
        os.execv(sys.executable, [sys.executable] + sys.argv)

    threading.Timer(1.0, restart).start()
    return render_template("admin/message.html", title="Activated",
                           message=f"Now serving {plan_id}. The server is "
                                   "restarting; this page will reload shortly.",
                           back=url_for("admin.plans"), reload_after=4)


@admin.route("/plans/<plan_id>/purge-reports", methods=["POST"])
@requires_admin
def purge_reports(plan_id):
    directory = plan_root() / plan_id
    active = current_plan(plan_root())
    if active is not None and active.name == plan_id:
        return render_template("admin/message.html", title="Cannot delete",
                               message="This plan is being served. Activate "
                                       "another one first.",
                               back=url_for("admin.plan_detail", plan_id=plan_id))

    reports = directory / "reports"
    freed = sum(f.stat().st_size for f in reports.rglob("*") if f.is_file()) \
        if reports.exists() else 0
    if reports.exists():
        import shutil  # noqa: PLC0415
        shutil.rmtree(reports)
    logger.info(f"removed reports for {plan_id}, freeing {freed / 1e6:.0f} MB")
    return render_template("admin/message.html", title="Images removed",
                           message=f"Freed {freed / 1e6:.0f} MB. The plan and its "
                                   "summary are kept; re-render to serve it again.",
                           back=url_for("admin.plan_detail", plan_id=plan_id))


@admin.route("/users")
@requires_admin
def users():
    return render_template("admin/users.html", users=store.all_users())


@admin.route("/users/<user_id>")
@requires_admin
def user_detail(user_id):
    user = store.get_user(user_id)
    if user is None:
        abort(404)
    return render_template(
        "admin/user_detail.html",
        user=user,
        totals=store.user_totals(user_id),
        choices=store.choice_distribution(user_id=user_id),
    )


@admin.route("/users/<user_id>/status", methods=["POST"])
@requires_admin
def set_user_status(user_id):
    store.set_status(user_id, request.form.get("status", "active"))
    return redirect(url_for("admin.users"))


@admin.route("/users/<user_id>/purge", methods=["POST"])
@requires_admin
def purge_user(user_id):
    # Typing the id is the confirmation: this cannot be undone.
    if request.form.get("confirm") != user_id:
        return render_template("admin/message.html", title="Not deleted",
                               message="The confirmation did not match the user id.",
                               back=url_for("admin.user_detail", user_id=user_id))
    removed = store.purge_user(user_id)
    return render_template("admin/message.html", title="Annotations deleted",
                           message=f"Removed {removed} annotations by {user_id}.",
                           back=url_for("admin.users"))


@admin.route("/export")
@requires_admin
def export():
    return render_template("admin/export.html", plans=known_plans(),
                           users=store.all_users())


@admin.route("/export.csv")
@requires_admin
def export_csv():
    plan_id = request.args.get("plan") or None
    user_id = request.args.get("user") or None
    rows = store.all_answers(plan_id=plan_id, user_id=user_id)
    frame = pd.DataFrame(rows, columns=["plan_id", "user_id", "variant_id",
                                        "sample_id", "choice", "created_at",
                                        "updated_at"])

    # Joined with the evidence the annotator was judging, so the export is
    # directly usable as training data.
    parts = []
    for pid, group in frame.groupby("plan_id") if not frame.empty else []:
        plan_file = plan_root() / pid / PLAN_FILE
        if plan_file.exists():
            parts.append(group.merge(read_plan(plan_file),
                                     on=["variant_id", "sample_id"], how="left"))
        else:
            parts.append(group)
    if parts:
        frame = pd.concat(parts, ignore_index=True)

    buffer = io.StringIO()
    frame.to_csv(buffer, index=False, float_format="%.17g")
    name = "annotations"
    if plan_id:
        name += f"_{plan_id}"
    if user_id:
        name += f"_{user_id}"
    return Response(buffer.getvalue(), mimetype="text/csv",
                    headers={"Content-Disposition": f"attachment; filename={name}.csv"})
