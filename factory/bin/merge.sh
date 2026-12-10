#!/bin/bash
# Merge a factory pull request. Usage: merge.sh <worktree> <PR number>
#
# This is the only way factory agents merge. It refuses unless gate.sh passed
# for the commit being merged, against the base branch as it is right now.
# Commits added after the gate are tolerated only if they touch nothing but
# the backlog and factory/reports/ (e.g. recording the PR number).
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$HERE/common.sh"

WT="$(cd "${1:?usage: merge.sh <worktree> <PR number>}" && pwd)"
PR="${2:?usage: merge.sh <worktree> <PR number>}"
GATE="$WT/.factory/gate.json"
PY="$FACTORY_ENV_PREFIX/bin/python"
[ -f "$GATE" ] || die "no gate.json; run gate.sh first"
field() { "$PY" -c 'import json,sys; print(json.load(open(sys.argv[1]))[sys.argv[2]])' "$GATE" "$1"; }
[ "$(field pass)" = True ] || die "gate did not pass: $(field reasons)"
GATED="$(field head)"; GATE_BASE="$(field base)"

git -C "$FACTORY_REPO" fetch -q "$FACTORY_REMOTE" || die "git fetch failed"
[ "$(git -C "$FACTORY_REPO" rev-parse "$FACTORY_REMOTE/$FACTORY_BASE")" = "$GATE_BASE" ] \
  || die "$FACTORY_BASE moved since the gate ran; rebase and re-run gate.sh"

read -r PR_HEAD PR_BASE PR_STATE < <(gh pr view "$PR" --json headRefOid,baseRefName,state \
  --jq '[.headRefOid,.baseRefName,.state]|@tsv') || die "cannot read PR #$PR"
[ "$PR_STATE" = OPEN ] || die "PR #$PR is $PR_STATE"
[ "$PR_BASE" = "$FACTORY_BASE" ] || die "PR #$PR targets $PR_BASE, not $FACTORY_BASE"
if [ "$PR_HEAD" != "$GATED" ]; then
  git -C "$WT" merge-base --is-ancestor "$GATED" "$PR_HEAD" 2>/dev/null \
    || die "PR head $PR_HEAD does not contain the gated commit $GATED"
  if git -C "$WT" diff --name-only "$GATED" "$PR_HEAD" | grep -Evq "$FACTORY_DOC_PATHS_RE"; then
    die "commits after the gated one change code; re-run gate.sh"
  fi
fi

# No --delete-branch: gh would also try to delete the local branch, which is
# checked out in the worktree. run-job.sh removes that one afterwards.
PR_BRANCH="$(gh pr view "$PR" --json headRefName --jq .headRefName)"
gh pr merge "$PR" --squash --match-head-commit "$PR_HEAD" || die "merge of PR #$PR failed"
git -C "$FACTORY_REPO" push -q "$FACTORY_REMOTE" --delete "$PR_BRANCH" 2>/dev/null || log "could not delete remote branch $PR_BRANCH"
log "merged PR #$PR ($PR_HEAD)"
