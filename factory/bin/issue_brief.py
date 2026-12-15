#!/usr/bin/env python
"""Turn `gh issue view --json number,title,body,author,comments` (stdin) into
the brief a factory agent works from (stdout).

Only text written by the repository owner (login in $ME) is passed through:
the issue itself must be theirs, and comments by anyone else are dropped and
merely counted. Standard library only.
"""
import json
import os
import sys

me = os.environ["ME"]
issue = json.load(sys.stdin)
if (issue.get("author") or {}).get("login") != me:
    sys.exit(f"issue #{issue.get('number')} was not opened by {me}")
mine, others = [], 0
for c in issue.get("comments") or []:
    if (c.get("author") or {}).get("login") == me:
        mine.append(c)
    else:
        others += 1
print(f"# Issue #{issue['number']}: {issue['title']}\n")
print((issue.get("body") or "").strip() + "\n")
for c in mine:
    print(f"## Comment by the owner ({c.get('createdAt', '')})\n")
    print((c.get("body") or "").strip() + "\n")
if others:
    print(f"---\n{others} comment(s) by other people were left out on purpose.")
