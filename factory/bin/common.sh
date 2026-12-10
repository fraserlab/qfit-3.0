#!/bin/bash
# Shared settings for the factory scripts. Source, do not execute.
# Every value can be overridden from the environment.

# launchd starts jobs with a minimal PATH.
export PATH="$HOME/.local/bin:/opt/homebrew/bin:/usr/local/bin:/usr/bin:/bin:/usr/sbin:/sbin:$PATH"

# Main checkout (the one the launchd jobs were installed from). Worktrees hang
# off it; its own working tree is never touched.
FACTORY_REPO="${FACTORY_REPO:-$(git -C "$(dirname "${BASH_SOURCE[0]}")" rev-parse --path-format=absolute --git-common-dir | sed 's|/\.git$||')}"
FACTORY_REMOTE="${FACTORY_REMOTE:-origin}"
FACTORY_BASE="${FACTORY_BASE:-main}"
FACTORY_WORKTREES="${FACTORY_WORKTREES:-$FACTORY_REPO/.claude/worktrees}"
FACTORY_BASELINE="${FACTORY_BASELINE:-$FACTORY_WORKTREES/_baseline}"
FACTORY_CACHE="${FACTORY_CACHE:-$HOME/Library/Caches/qfit-factory}"
FACTORY_LOGS="${FACTORY_LOGS:-$HOME/Library/Logs/qfit-factory}"
FACTORY_LOCK="${FACTORY_LOCK:-$FACTORY_CACHE/lock}"

# Conda environment that holds qFit's dependencies (not qFit itself: each
# worktree is built into its own directory, see build_tree).
FACTORY_ENV_NAME="${FACTORY_ENV_NAME:-qfit}"
if [ -z "${FACTORY_ENV_PREFIX:-}" ]; then
  FACTORY_ENV_PREFIX="$(conda env list 2>/dev/null | awk -v n="$FACTORY_ENV_NAME" '$1==n {print $NF}')"
fi

# Gate thresholds.
FACTORY_MIN_SPEEDUP="${FACTORY_MIN_SPEEDUP:-0.05}"     # median total must drop by at least this fraction
FACTORY_STAGE_SLACK="${FACTORY_STAGE_SLACK:-0.05}"     # no stage may get slower by more than this fraction...
FACTORY_STAGE_SLACK_ABS="${FACTORY_STAGE_SLACK_ABS:-0.5}"  # ...and this many seconds
FACTORY_BENCH_REPEATS="${FACTORY_BENCH_REPEATS:-3}"
FACTORY_PYTEST_MARK="${FACTORY_PYTEST_MARK:-not perf}"
FACTORY_PYTEST_WORKERS="${FACTORY_PYTEST_WORKERS:-4}"

# Paths a commit may touch after the gate has passed without invalidating it.
FACTORY_DOC_PATHS_RE='^(factory/OPTIMIZATIONS\.md|factory/reports/.*)$'

log() { printf '%s %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*" >&2; }
die() { log "ERROR: $*"; exit 1; }

require_env() {
  [ -n "$FACTORY_ENV_PREFIX" ] && [ -x "$FACTORY_ENV_PREFIX/bin/python" ] \
    || die "conda env '$FACTORY_ENV_NAME' not found (set FACTORY_ENV_PREFIX)"
}

# build_tree <source tree> <site dir>: compile and install qFit from a tree
# into its own directory, so several trees can coexist in one conda env.
build_tree() {
  local src="$1" site="$2"
  rm -rf "$site"
  "$FACTORY_ENV_PREFIX/bin/python" -m pip install -q --no-deps --target "$site" "$src" >&2 \
    || die "build failed for $src"
}

# in_tree <source tree> <site dir> <command...>: run a command from a tree
# with that tree's build first on PATH and PYTHONPATH.
in_tree() {
  local src="$1" site="$2"; shift 2
  ( cd "$src" && PATH="$site/bin:$FACTORY_ENV_PREFIX/bin:$PATH" PYTHONPATH="$site" \
      PYTHONDONTWRITEBYTECODE=1 "$@" )
}

# Refresh the detached checkout of the remote base branch. The gate and merge
# scripts are always run from here, never from the branch under test.
refresh_baseline() {
  git -C "$FACTORY_REPO" fetch -q --prune "$FACTORY_REMOTE" || die "git fetch failed"
  local ref="$FACTORY_REMOTE/$FACTORY_BASE"
  if [ ! -e "$FACTORY_BASELINE/.git" ]; then
    mkdir -p "$FACTORY_WORKTREES"
    git -C "$FACTORY_REPO" worktree add -q --detach "$FACTORY_BASELINE" "$ref" || die "cannot create baseline worktree"
  else
    git -C "$FACTORY_BASELINE" checkout -q --detach "$ref" || die "cannot update baseline worktree"
    git -C "$FACTORY_BASELINE" clean -qfd -e .factory
  fi
}

# gh would otherwise default to the upstream parent of a fork.
if [ -z "${GH_REPO:-}" ]; then
  GH_REPO="$(git -C "$FACTORY_REPO" remote get-url "$FACTORY_REMOTE" | sed -E 's#^(https://github\.com/|git@github\.com:)##; s#\.git$##')"
fi
export GH_REPO
