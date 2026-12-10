#!/bin/bash
# Entry point for one factory run. Usage: run-job.sh <scout|optimize|issue|refresh>
#
#   scout     look for optimization opportunities, add them to the backlog
#   optimize  try the next open backlog item; merge it if the gate passes
#   issue     fix the oldest eligible GitHub issue; merge if the gate passes
#   refresh   only update the baseline worktree
#
# Does nothing (and starts no agent) when factory/PAUSED exists in the main
# checkout, when another run holds the lock, or when there is no work.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$HERE/common.sh"
JOB="${1:?usage: run-job.sh <scout|optimize|issue|refresh>}"
case "$JOB" in scout|optimize|issue|refresh) ;; *) die "unknown job '$JOB'";; esac

mkdir -p "$FACTORY_CACHE" "$FACTORY_LOGS"
[ -e "$FACTORY_REPO/factory/PAUSED" ] && { log "paused (factory/PAUSED exists)"; exit 0; }

# One run at a time. The lock is inherited by the re-exec below.
if [ -z "${FACTORY_LOCKED:-}" ]; then
  if ! mkdir "$FACTORY_LOCK" 2>/dev/null; then
    if kill -0 "$(cat "$FACTORY_LOCK/pid" 2>/dev/null)" 2>/dev/null; then
      log "another run is active; skipping"; exit 0
    fi
    log "removing stale lock"; rm -rf "$FACTORY_LOCK"; mkdir "$FACTORY_LOCK" || exit 0
  fi
  echo $$ > "$FACTORY_LOCK/pid"
  # Bring the baseline up to date, then continue with ITS copy of this script,
  # so a run never depends on the state of the main checkout's working tree.
  refresh_baseline
  export FACTORY_LOCKED=1 FACTORY_REPO
  exec "$FACTORY_BASELINE/factory/bin/run-job.sh" "$@"
fi
trap 'rm -rf "$FACTORY_LOCK"' EXIT
[ "$JOB" = refresh ] && { log "baseline at $(git -C "$FACTORY_BASELINE" rev-parse --short HEAD)"; exit 0; }

require_env
command -v claude >/dev/null || die "claude CLI not found"
gh auth status >/dev/null 2>&1 || die "gh is not logged in (run: gh auth login)"

BACKLOG="$FACTORY_BASELINE/factory/OPTIMIZATIONS.md"
ATTEMPTS="$FACTORY_CACHE/attempts"; mkdir -p "$ATTEMPTS"
MAX_ATTEMPTS="${FACTORY_MAX_ATTEMPTS:-2}"
ID=""; TIMEOUT_H=4

case "$JOB" in
  scout) ID="$(date +%Y%m%d)"; TIMEOUT_H=2 ;;
  optimize)
    # First backlog entry whose status is open and that has attempts left.
    while read -r cand; do
      n="$(cat "$ATTEMPTS/$cand" 2>/dev/null || echo 0)"
      [ "$n" -lt "$MAX_ATTEMPTS" ] && { ID="$cand"; break; }
    done < <(awk '/^```/ {fence=!fence} fence {next} /^## OPT-[0-9]+/ {id=$2; sub(":","",id)} /^- \*\*Status:\*\* open[[:space:]]*$/ {print id}' "$BACKLOG")
    [ -n "$ID" ] || { log "no open backlog item to try"; exit 0; } ;;
  issue)
    # Oldest open issue that I opened, carries `factory`, and is not claimed.
    ID="$(gh issue list --state open --author @me --label factory --limit 100 \
            --json number,labels,createdAt \
            --jq '[.[] | select([.labels[].name] | any(. == "factory:in-progress" or . == "factory:needs-human") | not)]
                  | sort_by(.createdAt) | .[0].number // empty')" || die "cannot list issues"
    [ -n "$ID" ] || { log "no eligible issue"; exit 0; } ;;
esac

STAMP="$(date +%Y%m%d-%H%M%S)"
NAME="$JOB-$ID-$STAMP"; BRANCH="factory/$NAME"; WT="$FACTORY_WORKTREES/$NAME"
RUNLOG="$FACTORY_LOGS/$NAME.log"
log "starting $JOB $ID in $WT (log: $RUNLOG)"
git -C "$FACTORY_REPO" worktree add -q -b "$BRANCH" "$WT" "$FACTORY_REMOTE/$FACTORY_BASE" || die "cannot create worktree"

case "$JOB" in
  optimize) echo $(( $(cat "$ATTEMPTS/$ID" 2>/dev/null || echo 0) + 1 )) > "$ATTEMPTS/$ID" ;;
  issue) gh issue edit "$ID" --add-label factory:in-progress >/dev/null || die "cannot claim issue #$ID" ;;
esac

export FACTORY_GATE="$FACTORY_BASELINE/factory/bin/gate.sh"
export FACTORY_MERGE="$FACTORY_BASELINE/factory/bin/merge.sh"
PROMPT="$(cat "$FACTORY_BASELINE/factory/prompts/_common.md" "$FACTORY_BASELINE/factory/prompts/$JOB.md")

## This run
- Job: $JOB
- Item: $ID
- Worktree (your working directory): $WT
- Branch: $BRANCH (already created from $FACTORY_REMOTE/$FACTORY_BASE)
- GitHub repository: $GH_REPO (already selected for gh through GH_REPO)
- Gate: $FACTORY_GATE
- Merge: $FACTORY_MERGE
- Python environment: $FACTORY_ENV_PREFIX"

( cd "$WT" && exec claude -p "$PROMPT" --settings "$FACTORY_BASELINE/factory/settings.json" \
    --permission-mode auto --permission-prompts none ) > "$RUNLOG" 2>&1 &
pid=$!
# Watchdog. It must not keep our stdout open, and its sleep must die with it.
( trap 'kill $s 2>/dev/null; exit 0' TERM
  sleep $(( TIMEOUT_H * 3600 )) & s=$!; wait $s
  log "timeout after ${TIMEOUT_H}h; stopping agent"; kill -TERM $pid ) >/dev/null 2>>"$RUNLOG" &
watchdog=$!
wait $pid; rc=$?
kill $watchdog 2>/dev/null; wait $watchdog 2>/dev/null
log "agent exited with status $rc"
[ -f "$WT/.factory/gate.json" ] && cp "$WT/.factory/gate.json" "$FACTORY_LOGS/$NAME.gate.json"

# An issue the agent neither closed nor handed over must not be retried forever.
if [ "$JOB" = issue ]; then
  state="$(gh issue view "$ID" --json state,labels --jq '.state + " " + ([.labels[].name]|join(","))')"
  case "$state" in
    CLOSED*) gh issue edit "$ID" --remove-label factory:in-progress >/dev/null ;;
    *needs-human*) gh issue edit "$ID" --remove-label factory:in-progress >/dev/null ;;
    *) gh issue edit "$ID" --remove-label factory:in-progress --add-label factory:needs-human >/dev/null
       gh issue comment "$ID" --body "The factory run for this issue ended without a merged fix (exit status $rc). It will not be retried until the \`factory:needs-human\` label is removed." >/dev/null ;;
  esac
fi

git -C "$FACTORY_REPO" worktree remove --force "$WT" 2>/dev/null
git -C "$FACTORY_REPO" worktree prune
git -C "$FACTORY_REPO" branch -q -D "$BRANCH" 2>/dev/null   # the pushed copy, if any, stays on GitHub
log "finished $JOB $ID"
