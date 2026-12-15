#!/bin/bash
# Merge a factory pull request.
# Usage: merge.sh <worktree> <PR number> <gated head sha> <gated base sha> <branch>
#
# Called only by run-job.sh, which passes the commits it saw the gate pass
# for. Nothing here is read from files the agent can write. Refuses unless:
#   - the PR is open, targets the base branch, and comes from this run's
#     branch in this repository;
#   - the base branch has not moved since the gate ran;
#   - the PR head is the gated commit, or adds to it only commits that touch
#     nothing but the backlog and factory/reports/.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$HERE/common.sh"

U="usage: merge.sh <worktree> <PR number> <gated head> <gated base> <branch>"
WT="$(cd "${1:?$U}" && pwd)"; PR="${2:?$U}"; GATED="${3:?$U}"; GATE_BASE="${4:?$U}"; BRANCH="${5:?$U}"
[[ "$PR" =~ ^[0-9]+$ ]] || die "PR number must be digits"

git -C "$FACTORY_REPO" fetch -q "$FACTORY_REMOTE" || die "git fetch failed"
[ "$(git -C "$FACTORY_REPO" rev-parse "$FACTORY_REMOTE/$FACTORY_BASE")" = "$GATE_BASE" ] \
  || die "$FACTORY_BASE moved since the gate ran; rebase and request the gate again"

IFS=$'\t' read -r PR_HEAD PR_BASE PR_STATE PR_BRANCH PR_CROSS < <(gh pr view "$PR" \
  --json headRefOid,baseRefName,state,headRefName,isCrossRepository \
  --jq '[.headRefOid,.baseRefName,.state,.headRefName,(.isCrossRepository|tostring)]|@tsv') || die "cannot read PR #$PR"
[ "$PR_STATE" = OPEN ] || die "PR #$PR is $PR_STATE"
[ "$PR_BASE" = "$FACTORY_BASE" ] || die "PR #$PR targets $PR_BASE, not $FACTORY_BASE"
[ "$PR_CROSS" = false ] || die "PR #$PR comes from another repository"
[ "$PR_BRANCH" = "$BRANCH" ] || die "PR #$PR is from branch $PR_BRANCH, not this run's branch $BRANCH"
if [ "$PR_HEAD" != "$GATED" ]; then
  git -C "$FACTORY_REPO" merge-base --is-ancestor "$GATED" "$PR_HEAD" 2>/dev/null \
    || die "PR head $PR_HEAD does not contain the gated commit $GATED"
  if git -C "$FACTORY_REPO" diff --name-only "$GATED" "$PR_HEAD" | grep -Evq "$FACTORY_DOC_PATHS_RE"; then
    die "commits after the gated one change more than the backlog and reports; request the gate again"
  fi
fi

# No --delete-branch: gh would also try to delete the local branch, which is
# checked out in the worktree. run-job.sh removes that one afterwards.
gh pr merge "$PR" --squash --match-head-commit "$PR_HEAD" || die "merge of PR #$PR failed"
git -C "$FACTORY_REPO" push -q "$FACTORY_REMOTE" --delete "$PR_BRANCH" 2>/dev/null || log "could not delete remote branch $PR_BRANCH"
log "merged PR #$PR ($PR_HEAD)"
