#!/usr/bin/env bash
# Draw a plan where the alignments are, and bring it back here to serve.
#
#   ./scripts/remote_plan.sh                 # a plan of the configured size
#   ./scripts/remote_plan.sh --size 20       # anything build_plan.py accepts
#
# The serving machine holds no real alignments — 261 of its 264 samples are
# stand-ins — so plans are drawn and rendered on the machine that does, and only
# the finished 25 MB is copied over. This has to run from here rather than
# there: the route is one-way, and the rendering host cannot reach this one.
#
# Nothing is served until every image exists. The images are checked here, after
# the copy, because that is the machine that will be serving them.

set -uo pipefail

HOST="${SV_RENDER_HOST:?set SV_RENDER_HOST, e.g. lin@172.30.1.125}"
REMOTE="${SV_RENDER_DIR:?set SV_RENDER_DIR, the checkout on that machine}"
THREADS="${SV_RENDER_THREADS:-10}"
PLAN_ROOT="${SV_PLAN_ROOT:-$PWD/plans}"
LOCK="${TMPDIR:-/tmp}/sv-remote-plan.lock"

say() { printf '\n\033[1m==> %s\033[0m\n' "$*"; }
fail() { printf '\033[31m%s\033[0m\n' "$*" >&2; exit 1; }

# One at a time: two runs would render into the same directories and fight over
# the plan they each think is newest.
if ! mkdir "$LOCK" 2>/dev/null; then
    fail "another run holds $LOCK — remove it if that is stale"
fi
trap 'rmdir "$LOCK" 2>/dev/null' EXIT

remote() {
    # login shell so the checkout's env.sh and uv are on PATH
    ssh -o BatchMode=yes "$HOST" "set -e; cd '$REMOTE'; source ./env.sh; cd app; $*"
}

say "Drawing a plan on ${HOST%@*}'s host"
remote "uv run scripts/build_plan.py --force $*" || fail "build_plan failed"

PLAN_ID=$(remote "ls -1 \$SV_PLAN_ROOT | grep -E '^[0-9]{4}-' | sort | tail -1") \
    || fail "could not tell which plan was just drawn"
[ -n "$PLAN_ID" ] || fail "no plan found on the rendering host"
say "Rendering $PLAN_ID with $THREADS threads"

remote "SV_MAX_THREADS=$THREADS uv run scripts/pregenerate.py \
        --plan-dir \$SV_PLAN_ROOT/$PLAN_ID --no-activate" \
    || fail "pregenerate failed on the rendering host"

say "Copying $PLAN_ID here"
mkdir -p "$PLAN_ROOT"
rsync -a --delete "$HOST:$REMOTE/state/plans/$PLAN_ID/" "$PLAN_ROOT/$PLAN_ID/" \
    || fail "copy failed"

say "Checking every image arrived"
uv run python - "$PLAN_ROOT/$PLAN_ID" <<'PY' || fail "the plan is incomplete; not serving it"
import sys
sys.path[:0] = ["scripts", "flask", "."]
from build_plan import plan_readiness
state = plan_readiness(sys.argv[1])
print(f"    {state['total']} rows, {state['missing']} missing")
sys.exit(0 if state["ready"] else 1)
PY

say "Serving $PLAN_ID"
ln -sfn "$PLAN_ID" "$PLAN_ROOT/current"

# The plan is read once at startup, so a running server is still holding the
# previous one. Signalling gunicorn's master brings its workers back, which
# re-reads the symlink; started from the admin section instead, that is done
# there and this finds nothing to signal.
# SV_NO_RESTART is set when the admin section is driving this: the restart would
# take down the worker running the job before it could record how the job went,
# so it signals the server itself once its bookkeeping is done.
if [ "${SV_NO_RESTART:-0}" = "1" ]; then
    say "Leaving the restart to the caller"
else
    master=$(pgrep -u "$USER" -f 'gunicorn.*wsgi:application' | head -1)
    if [ -n "$master" ]; then
        kill -HUP "$master" && say "Told the server (pid $master) to pick it up"
    else
        say "No server running here; it will pick this up when it starts"
    fi
fi

echo "$PLAN_ID"
