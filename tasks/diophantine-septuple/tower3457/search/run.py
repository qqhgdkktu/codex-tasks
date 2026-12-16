"""Re-solve a retained split over the quartic base in a Sage Python session."""

from pathlib import Path
from argparse import ArgumentParser
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")
root = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(root / d) for d in ("sixteen3457", "mixed3457", "higher3457")]
from contextlib import chdir

# The preceding descent reads norm.json at import time.
with chdir(root / "higher3457"):
    from solvef import t, configure, witness, sm, mm, mul, fsolve, data, pari


def solve(m, j, i, record):
    # Recover only the two targets U,V. Their witnesses are not passed to fsolve.
    configure(m)
    tag = t.tag(m, j, i)
    a, b, r, u, A, B, P, Q, z, C = witness(m, j, i)
    K = a.parent()

    def target(item, d):
        f, g = [tuple(t.im(K, row) for row in el) for el in item]
        return sm(mm(a, f, f), mul(-d, mm(a, g, g)))

    U = target(record[0], r)
    V = target(record[1], b * r)
    assert mm(a, U, V) == C
    x, y = fsolve(m, a, r, U, P, Q, tag + "-U")
    v, w = fsolve(m, a, b * r, V, sm(u, mm(a, A, P)), mm(a, B, Q), tag + "-V")
    assert sm(mm(a, x, x), mul(-r, mm(a, y, y))) == U
    assert sm(mm(a, v, v), mul(-b * r, mm(a, w, w))) == V
    print(tag, "Two new witnesses checked against the split targets.", flush=True)
    return [[list(map(t.out, ff)) for ff in pair] for pair in ((x, y), (v, w))]


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("key", nargs="?", default="47-0-2", help="m-j-r or all")
    cli.add_argument(
        "--output", type=Path, help="New JSON file for the generated solutions"
    )
    args = cli.parse_args()
    pari.allocatemem(256000000)
    entries = t.read(data / "sixteen.json")
    keys = sorted(entries) if args.key == "all" else [args.key]
    if not set(keys) <= set(entries):
        cli.error("Unknown equation key")
    out = {key: solve(*map(int, key.split("-")), entries[key]) for key in keys}
    if args.output:
        import json

        with args.output.open("x") as stream:
            json.dump(out, stream)
