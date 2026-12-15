# Job: fix one GitHub issue

The item under "This run" is an issue number in this repository. It was
written by the repository owner and labelled `factory`.

1. Read it: it is in `.factory/issue.md`, which holds the issue and the
   owner's own comments. Do not fetch the issue or its comments from GitHub.
2. Reproduce the problem with a failing test or a short script before changing
   anything. Test data lives in `tests/data/`, `tests/*_test/` and `example/`.
   If the issue asks for a feature or an analysis rather than a bug fix, write
   down what "done" means in one or two sentences first and hold to it.
3. Make the change. Add or extend a test that fails without it and passes
   with it.
4. If the work produces results worth seeing (a before/after comparison,
   timings, a plot of the affected quantity), save them under
   `factory/reports/issue-<N>/`: figures as PNG made with matplotlib, numbers
   as a small CSV or JSON. Only make a figure when it shows something a
   sentence cannot. Commit them with the change.
5. Commit, then request the gate in `issue` mode.
6. Gate passed: push and open a pull request whose body starts with
   `Fixes #<N>` and then covers, briefly: what was wrong (root cause, not
   symptom), what changed, how it was verified (the test, and the gate's test
   counts from `.factory/gate.json`), and the results. Embed each figure with
   a URL pinned to the commit that contains it:
   `https://raw.githubusercontent.com/<owner>/<repo>/<commit sha>/factory/reports/issue-<N>/<file>.png`
   and state the key numbers in text as well, so the PR reads without the
   images. Then request the merge.
7. If you cannot reproduce the problem, cannot fix it, the issue is too vague
   to act on, or the gate keeps failing: merge nothing. Comment on the issue
   with what you tried, what you found, and the specific question or decision
   that is blocking, then run
   `gh issue edit <N> --add-label factory:needs-human`.
