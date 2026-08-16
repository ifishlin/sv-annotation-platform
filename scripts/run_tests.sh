#!/usr/bin/env bash
# Run every suite against a server of its own.
#
#   ./scripts/run_tests.sh              # all five suites
#   ./scripts/run_tests.sh test_admin   # just one
#
# Two of the suites drive the site over HTTP, and the answers they submit are
# written by whichever server they reach. Run against the real one and its
# database ends up holding qa_main, qa_other and adminprobe alongside the
# annotators — which then has to be remembered and cleaned up before anything is
# exported. So this starts a server with a database of its own, on its own port,
# and deletes it afterwards. The real annotations.db is never opened; on a
# machine that has not collected any answers yet, it is not even created.
#
# The suites that do not need a server keep their own scratch under
# tests/.work/<suite>, which is left alone.

set -uo pipefail
cd "$(dirname "$0")/.."

PORT="${SV_TEST_PORT:-5199}"
TOKEN="test-token"
WORK="tests/.work/run"
DB="$PWD/$WORK/annotations.db"
LOG="$WORK/server.log"

say() { printf '\n\033[1m==> %s\033[0m\n' "$*"; }

rm -rf "$WORK"
mkdir -p "$WORK"

say "Starting a test server on port $PORT"
SV_ANNOTATION_DB="$DB" SV_ADMIN_TOKEN="$TOKEN" \
    uv run gunicorn --workers 1 --threads 8 --timeout 300 \
        --bind "127.0.0.1:$PORT" wsgi:application > "$LOG" 2>&1 &
server=$!

cleanup() {
    kill "$server" 2>/dev/null
    wait "$server" 2>/dev/null
    rm -rf "$WORK"
}
trap cleanup EXIT

# The plan and callset are read at startup, which takes a moment.
for _ in $(seq 60); do
    curl -sf -o /dev/null "http://127.0.0.1:$PORT/" && break
    sleep 1
done
if ! curl -sf -o /dev/null "http://127.0.0.1:$PORT/"; then
    echo "server did not come up; see $LOG" >&2
    cat "$LOG" >&2
    exit 1
fi

# The HTTP suites need to be pointed at it; the rest are pure functions. Both
# kinds get SV_ANNOTATION_DB so nothing writes to the real database even when a
# suite talks to store directly.
if [ "$#" -gt 0 ]; then
    SUITES=("$@")
else
    SUITES=(test_store test_build_plan test_plan_randomness test_app_plan test_admin)
fi

failed=0
for suite in "${SUITES[@]}"; do
    say "$suite"
    case "$suite" in
        test_app_plan)
            SV_ANNOTATION_DB="$DB" uv run "tests/$suite.py" \
                --base "http://127.0.0.1:$PORT" || failed=1 ;;
        test_admin)
            SV_ANNOTATION_DB="$DB" uv run "tests/$suite.py" \
                --base "http://127.0.0.1:$PORT" --token "$TOKEN" || failed=1 ;;
        *)
            SV_ANNOTATION_DB="$DB" uv run "tests/$suite.py" || failed=1 ;;
    esac
done

if [ "$failed" = 0 ]; then
    say "All suites passed"
else
    say "Something failed — scroll up"
fi
exit "$failed"
