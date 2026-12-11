# qFit software factory

Three scheduled jobs run headless Claude Code agents on this Mac. Each agent
works in its own git worktree and merges its own pull request into this
repository's `main`, but only through a gate that is plain shell and Python.

| Job | Schedule | What it does |
|---|---|---|
| `issue` | hourly | Takes the oldest open issue that you opened and labelled `factory`, fixes it, opens a PR that summarizes results and figures, merges it. |
| `optimize` | nightly, 01:20 | Takes the first `open` entry in `OPTIMIZATIONS.md`, implements it, merges it if it is measurably faster with identical output; otherwise records why not. |
| `scout` | Mondays, 02:10 | Profiles the benchmark, reads the hot paths, appends new entries to `OPTIMIZATIONS.md`. |

Jobs never overlap, and a job with nothing to do exits before starting an agent.

## Using it

- **Ask for a fix:** open an issue in this repository and add the `factory`
  label. Issues by other people, or without the label, are ignored.
- **Suggest an optimization:** add an entry to `OPTIMIZATIONS.md` by hand.
- **Pause everything:** `touch factory/PAUSED` in the main checkout. Remove
  the file to resume.
- **Run a job now:** `factory/bin/run-job.sh issue` (or `optimize`, `scout`).
- **See what happened:** `~/Library/Logs/qfit-factory/`. Each run has a log
  and, if it reached the gate, a `.gate.json` with every measurement.
- **Install / remove the schedule:** `factory/bin/install.sh install`,
  `uninstall`, or `status`.
- **Undo a merge:** every merge is one squash commit; `git revert <sha>`.

## What the gate checks (`factory/bin/gate.sh`)

| Mode | Used for | Must hold |
|---|---|---|
| `docs` | backlog updates | Branch touches only `OPTIMIZATIONS.md` and `factory/reports/`. |
| `issue` | issue fixes | No test that passes on `main` fails or is skipped on the branch; no new test fails. |
| `optimize` | optimizations | The `issue` checks; no passing test removed; benchmark median total at least 5% faster over 3 interleaved runs; no stage slower by more than 5% and 0.5 s; output model identical to `main`'s. |

Agents do not run the gate themselves: they ask for it and end their turn,
`run-job.sh` runs it with no time limit, then resumes the agent with the
verdict. `factory/bin/merge.sh` refuses to merge unless the gate passed for the commit
being merged and `main` has not moved since. Agents are denied `gh pr merge`
directly (`factory/settings.json`). The gate and merge scripts always run from
a separate checkout of `main`, so a branch cannot change the rules it is
judged by.

## Setup on a new machine

1. `brew install gh && gh auth login`
2. `mamba env create -f environment.yml`, then
   `mamba install -n qfit -c conda-forge "cvxpy<1.7" "pyscipopt>=5.1.1" pytest pytest-xdist hypothesis matplotlib`
3. Enable Issues on the repository and create the labels `factory`,
   `factory:in-progress`, `factory:needs-human`.
4. `factory/bin/install.sh install`

Thresholds and paths are variables at the top of `factory/bin/common.sh`.
