# Job: try one optimization from the backlog

The item ID under "This run" names one entry in `factory/OPTIMIZATIONS.md`.
Implement it, let the gate measure it, and merge it only if the gate passes.

1. Read the entry and the code it points to. If the remote already has a
   branch `factory/optimize-<item ID>-*` from an earlier attempt that did not
   finish, look at its commits and reuse them (cherry-pick) if they are sound,
   rather than starting over; delete that old remote branch once this run has
   merged or rejected the item. Build the worktree and confirm
   the hot spot is still there on current `main`. If it is already fixed or
   the premise is wrong, go to step 6 with that as the reason.
2. Implement the change. Keep it as small as the idea allows; no unrelated
   cleanup. Output must stay identical: the gate compares the model written by
   the benchmark against `main`'s, record for record.
3. Add a unit test that pins the new code to the old behaviour (same inputs,
   same outputs), following the equivalence tests already in `tests/unit/`.
4. Run the affected tests yourself, commit, then request the gate in
   `optimize` mode. It runs the full test suite on both sides, then the
   benchmark three times on each side (an hour or more).
5. Gate passed: update the backlog entry (status `merged`, the measured
   median seconds before and after per stage and the speedup from
   `.factory/gate.json`), commit, push, and open a pull request titled
   `perf: <what changed> (<item ID>)`. The body gives the idea in two or three
   sentences, a before/after table per stage from `gate.json`, the statement
   that output is identical, and the test results line. After creating the PR,
   add its number to the backlog entry, commit, push, and merge with
   `$FACTORY_MERGE`. (Backlog-only commits after the gate are allowed.)
6. Gate failed and you cannot fix it within the idea, or the premise was
   wrong: throw the code change away (`git reset --hard origin/main`), update
   the backlog entry to status `rejected` with the measured numbers and the
   reason in one or two sentences, commit, push, open a pull request titled
   `factory: reject <item ID>`, request the gate in `docs` mode, and then merge
   it with `$FACTORY_MERGE`. A measured "no" is a good result; record it
   plainly. Do not retry variations of the idea more than twice.
