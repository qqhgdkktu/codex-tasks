"""Negative tests, boundary cases and command-line checks for the packing verifier."""

from pathlib import Path
import copy
import subprocess as sp
import sys
import runpy

checker = str(Path(__file__).with_name("check_caterpillars.py"))
module = runpy.run_path(checker)
check = module["check"]
construct = module["construct"]
cost = module["cost"]
profile = (2, 2, 11, 2, 2)
packing = construct(profile)
check(profile, packing)


def damaged(which):
    (s, tree, paths) = copy.deepcopy(packing)
    if which == "repeated":
        paths[-1][1] = paths[-1][0]
    elif which == "invalid label":
        paths[-1][0] = -1
    elif which == "wrong size":
        paths[-1].pop()
    elif which == "spine":
        s[1], s[2] = s[2], s[1]
    elif which == "leaf":
        tree.remove((0, 1))
        tree.add((1, 2))
    elif which == "tree outside":
        tree.add((-1, 1))
    elif which == "spine duplicates":
        s[2] = s[1]
    elif which == "edge only":
        paths[-1] = [0, 1]  # simple of same size but overlaps tree
    else:
        raise RuntimeError(which)
    try:
        check(profile, (s, tree, paths))
    except ValueError as exc:
        print("reject", which, str(exc))
    else:
        raise RuntimeError("missed " + which)


for flaw in (
    "repeated",
    "invalid label",
    "wrong size",
    "spine",
    "leaf",
    "tree outside",
    "spine duplicates",
    "edge only",
):
    damaged(flaw)
for prof in [
    (1, 1),
    (1, 2),
    (1, 0, 2, 0, 1, 0, 2),
    (1, 0, 1, 0, 1, 0, 1),
    (2, 0, 1, 0, 1, 0, 1),
    (1, 1, 1, 2),
    (1, 1, 1, 1, 1),
    (1, 0, 0, 0, 102),
    (115, 0, 2, 9, 0, 2),
    (1,) * 65,
    (2,) * 65,
    (2, 2, 301, 2, 2),
]:
    for p in (prof, prof[::-1]):
        k = [1] + [x + 1 for x in p[1:-1]] + [p[-1]]
        count = sum(before == 1 and after % 2 == 0 for before, after in zip(k, k[1:]))
        if cost(p) != count:
            raise RuntimeError("cost")
        if count > p[0]:
            try:
                construct(p)
            except ValueError as exc:
                if "insufficient" not in str(exc):
                    raise
            else:
                raise RuntimeError("budget")
        else:
            check(p, construct(p))
print("24 orientation and boundary checks passed")
args = [sys.executable, "-I", "-B", checker]
for entry, wanted in [
    ([1, 1], True),
    ([2, 2, 11, 2, 2], True),
    ([1, 0, 1, 0, 1, 0, 1], False),
]:
    run = sp.run(args + list(map(str, entry)), capture_output=True, text=True)
    if wanted != (run.returncode == 0):
        raise RuntimeError(entry)
    if wanted and len(run.stdout.splitlines()) != len(entry) + sum(entry) - 1:
        raise RuntimeError(entry)
    if not wanted and "insufficient root leaves" not in run.stderr:
        raise RuntimeError(entry)
    print("CLI", entry, "accepted" if wanted else "rejected")
