# Optimization backlog

Maintained by the software factory (see `factory/README.md`). The scout job
appends entries; the optimize job takes the first entry whose status is `open`,
tries it in its own worktree, and records the outcome here.

An optimization is merged only if the gate (`factory/bin/gate.sh`) shows that
tests still pass, `scripts/benchmarks/bench_qfit_protein.py` is at least 5%
faster than `main` (median of 3 runs), and the benchmark's output model is
identical to `main`'s.

## Entry format

Entries are numbered in the order they are added and never renumbered. The
status line must be written exactly as shown, because the job runner parses it.

```
## OPT-007: Short description of the idea
- **Status:** open            (open | merged | rejected)
- **Where:** path/to/file.py, function or class
- **Evidence:** what the profile showed (seconds, share of which stage)
- **Idea:** what to change, in a sentence or two
- **Expected gain:** rough estimate, and which benchmark stage it should move
- **Output risk:** why results should stay identical, and what could break that
- **Result:** filled in when tried: median seconds before -> after per stage,
  speedup, PR number; or the reason it was rejected
```

## Entries

