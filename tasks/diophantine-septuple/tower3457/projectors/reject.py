"""Reject two controlled in-memory mutations without altering any certificate."""

from pathlib import Path
import json, io
from gmpy2 import mpq
from zipfile import ZipFile
import check, check_vertical

if not __debug__:
    raise SystemExit("Enable assertions")
here = Path(__file__).resolve().parent
root = here.parents[1]


def pairs(m, i):
    return here / f"{m}-{i}.zip", here / "corrections" / f"{m}-{i}.json"


def negative():
    f, g = pairs(47, 0)
    with ZipFile(f) as z:
        obj = json.loads(z.read("projector.json"))
    obj["factors"][0][3][0] = str(mpq(obj["factors"][0][3][0]) + 1)
    view = io.BytesIO()
    with ZipFile(view, "w") as z:
        z.writestr("projector.json", json.dumps(obj))
    try:
        check.run(root, view)
    except AssertionError:
        print("mutated norm rejected")
    else:
        raise ArithmeticError("mutated norm accepted")
    mu = json.loads(g.read_text())
    mu[0] = [[str(mpq(c) * 563) for c in z] for z in mu[0]]

    class P:
        def read_text(self):
            return json.dumps(mu)

    try:
        check_vertical.run(root, f, P())
    except AssertionError:
        print("mutated vertical multiplier rejected")
    else:
        raise ArithmeticError("mutated vertical multiplier accepted")


negative()
