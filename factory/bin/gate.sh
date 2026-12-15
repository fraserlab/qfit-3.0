#!/bin/bash
# The merge gate. Usage: gate.sh <worktree> <optimize|issue|docs>
#
# Always run the copy in the baseline worktree (run-job.sh exports its path as
# $FACTORY_GATE), never the copy on the branch under test.
#
#   docs      the branch may only touch the backlog and factory/reports/
#   issue     tests: nothing that passes on the base branch may fail
#   optimize  issue checks, plus: benchmark at least FACTORY_MIN_SPEEDUP faster
#             than the base branch and the benchmark's output model identical
#
# Writes the verdict to $FACTORY_GATE_OUT (default <worktree>/.factory/gate.json)
# and exits 0 only on a pass. The exit status, as seen by run-job.sh, is what
# authorizes a merge; the verdict file is a record, not a credential.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$HERE/common.sh"

WT="$(cd "${1:?usage: gate.sh <worktree> <optimize|issue|docs>}" && pwd)"
MODE="${2:?usage: gate.sh <worktree> <optimize|issue|docs>}"
case "$MODE" in optimize|issue|docs) ;; *) die "unknown mode '$MODE'";; esac

OUT="$WT/.factory"; WORK="$OUT/gate"
# The runner points FACTORY_GATE_OUT outside the worktree, where the agent has
# no business; the worktree copy it hands back is for reading only.
VERDICT="${FACTORY_GATE_OUT:-$OUT/gate.json}"
rm -rf "$WORK" "$VERDICT"; mkdir -p "$WORK"

git -C "$FACTORY_REPO" fetch -q "$FACTORY_REMOTE" || die "git fetch failed"
BASE_SHA="$(git -C "$FACTORY_REPO" rev-parse "$FACTORY_REMOTE/$FACTORY_BASE")"
HEAD_SHA="$(git -C "$WT" rev-parse HEAD)"

fail_early() {  # record a failure that needs no measurements
  "${FACTORY_ENV_PREFIX:-/usr}/bin/python" "$HERE/gate_check.py" --mode "$MODE" --head "$HEAD_SHA" \
    --base "$BASE_SHA" --dir "$WORK" --out "$VERDICT" --early-failure "$1"
  log "GATE FAIL: $1"; exit 1
}

require_env
[ -z "$(git -C "$WT" status --porcelain --untracked-files=all | grep -v '^?? \.factory/')" ] \
  || fail_early "worktree has uncommitted changes; commit them first"
[ "$(git -C "$WT" merge-base HEAD "$BASE_SHA")" = "$BASE_SHA" ] \
  || fail_early "branch is not on top of $FACTORY_REMOTE/$FACTORY_BASE ($BASE_SHA); rebase and re-run"
[ "$HEAD_SHA" != "$BASE_SHA" ] || fail_early "branch has no commits"

git -C "$WT" diff --name-only "$BASE_SHA" HEAD > "$WORK/changed.txt"

if [ "$MODE" = docs ]; then
  if grep -Evq "$FACTORY_DOC_PATHS_RE" "$WORK/changed.txt"; then
    fail_early "docs mode, but the branch changes files outside the backlog and factory/reports/"
  fi
else
  [ "$(git -C "$FACTORY_BASELINE" rev-parse HEAD 2>/dev/null)" = "$BASE_SHA" ] \
    || fail_early "baseline worktree is not at $FACTORY_REMOTE/$FACTORY_BASE; run 'run-job.sh refresh'"
  git -C "$FACTORY_BASELINE" diff --quiet HEAD \
    || fail_early "baseline worktree has modified files; it must match $FACTORY_REMOTE/$FACTORY_BASE exactly"

  # Base-branch build and test results are cached per commit.
  BC="$FACTORY_CACHE/base/$BASE_SHA"; mkdir -p "$BC"
  PYTEST=(python -m pytest tests -m "$FACTORY_PYTEST_MARK" -n "$FACTORY_PYTEST_WORKERS" -q -p no:cacheprovider)
  if [ ! -f "$BC/built" ]; then
    log "building base $BASE_SHA"; build_tree "$FACTORY_BASELINE" "$BC/site"; touch "$BC/built"
  fi
  if [ ! -f "$BC/junit.xml" ]; then
    log "testing base"
    in_tree "$FACTORY_BASELINE" "$BC/site" "${PYTEST[@]}" --junitxml "$BC/junit.tmp.xml" > "$BC/pytest.log" 2>&1
    mv "$BC/junit.tmp.xml" "$BC/junit.xml" || fail_early "base test run produced no results (see $BC/pytest.log)"
  fi
  cp "$BC/junit.xml" "$WORK/base-junit.xml"

  log "building branch $HEAD_SHA"; build_tree "$WT" "$OUT/site"
  log "testing branch"
  in_tree "$WT" "$OUT/site" "${PYTEST[@]}" --junitxml "$WORK/head-junit.xml" > "$WORK/head-pytest.log" 2>&1
  [ -f "$WORK/head-junit.xml" ] || fail_early "branch test run produced no results (see $WORK/head-pytest.log)"

  if [ "$MODE" = optimize ]; then
    BENCH=scripts/benchmarks/bench_qfit_protein.py
    for i in $(seq 1 "$FACTORY_BENCH_REPEATS"); do  # interleaved, so drift hits both sides
      log "benchmark $i/$FACTORY_BENCH_REPEATS: base"
      in_tree "$FACTORY_BASELINE" "$BC/site" python "$BENCH" --out "$WORK/bench-base-$i.json" \
        --save-model "$WORK/model-base-$i.pdb" > "$WORK/bench-base-$i.log" 2>&1
      log "benchmark $i/$FACTORY_BENCH_REPEATS: branch"
      in_tree "$WT" "$OUT/site" python "$BENCH" --out "$WORK/bench-head-$i.json" \
        --save-model "$WORK/model-head-$i.pdb" > "$WORK/bench-head-$i.log" 2>&1
    done
  fi
fi

"$FACTORY_ENV_PREFIX/bin/python" "$HERE/gate_check.py" --mode "$MODE" --head "$HEAD_SHA" --base "$BASE_SHA" \
  --dir "$WORK" --out "$VERDICT" --repeats "$FACTORY_BENCH_REPEATS" \
  --min-speedup "$FACTORY_MIN_SPEEDUP" --stage-slack "$FACTORY_STAGE_SLACK" --stage-slack-abs "$FACTORY_STAGE_SLACK_ABS"
rc=$?
[ $rc -eq 0 ] && log "GATE PASS ($MODE) $HEAD_SHA" || log "GATE FAIL ($MODE) $HEAD_SHA; see $VERDICT"
exit $rc
