"""Corrupt one part of a certificate at a time. Never modify the saved input."""

import json
from copy import deepcopy

import corrected as co
import verify as v
from octic import HERE, check, rows

import obstruction as ob

if not __debug__:
    raise SystemExit("Enable assertions.")


def reject(label, f, *args):
    try:
        f(*args)
    except AssertionError:
        print("rejected", label)
        return
    raise AssertionError("Accepted " + label)


def main():
    y = deepcopy(ob.octics[0])
    check(0, 0, rows[0], y)
    y["0"][0][0] = "0"
    reject("modified octic coordinate", check, 0, 0, rows[0], y)
    r = deepcopy(rows[0])
    r["b"][0] += 1
    reject("modified quadratic class", check, 0, 0, r, ob.octics[0])
    i, p, r, *roots = ob.branches[0]
    v.check_mod(i, p, r, roots)
    reject("missing split root", v.check_mod, i, p, r, [0] + roots[1:])
    data = json.loads((HERE / "corrected.json").read_text())
    p, r, roots = data["0-0-0"][1][0]
    co.good(0, 0, p, r, roots)
    roots[0][0] = 0
    reject("missing quadratic residue-field root", co.good, 0, 0, p, r, roots)
    # Force the old forbidden pair at 2767 by replacing a valid R scalar by 1.
    z = deepcopy(data["0-0-0"])
    z[0] = [["1", "0"], ["0", "0"]]
    reject("scalar in K", co.compute, 0, 0, 0, z)


if __name__ == "__main__":
    main()
