"""Reproduce the global S3457 calculation from the neighbouring descent directories."""

import argparse, os, sys, json, subprocess, tempfile
from pathlib import Path

if not __debug__:
    raise SystemExit("Enable assertions.")
here = Path(__file__).resolve().parent
root = here.parent
data = here / "data"
masks = [47, 50, 38, 34, 37, 43, 42]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "stage",
    choices=["audit", "characters", "direct", "local", "second", "all"],
    nargs="?",
    default="audit",
)
args = parser.parse_args()
env = os.environ.copy()
for key in ("PYTHONOPTIMIZE", "PART", "ALT", "REC", "GP", "OUT"):
    env.pop(key, None)
env.update(
    T=str(root),
    REC=str(here / "factors"),
    PYTHONDONTWRITEBYTECODE="1",
    PYTHONPATH=os.pathsep.join(
        str(root / s)
        for s in (
            "tower3457/projectors",
            "mixed3457",
            "higher3457",
            "sixteen3457",
            "tower3457/transport",
        )
    ),
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
)


def get(p):
    return json.loads(p.read_text())


def equal(a, b):
    # Precision margins depend on the input precision.
    assert len(a) == len(b) == 2258
    for x, y in zip(a, b):
        if x[0] == 2:
            for z in [x, y]:
                assert len(z[9]) == 4
                for item in z[9]:
                    assert item[2] > 18
                    item[2] = 0
        assert x == y, (x[:4], y[:4])


with tempfile.TemporaryDirectory(prefix="s3457-ct-") as name:
    work = Path(name)

    def run(script, *args, **params):
        print("Checking", script, flush=True)
        subprocess.run(
            [sys.executable, "-B", str(here / script), *map(str, args)],
            cwd=work,
            env={**env, **params},
            check=True,
        )

    def last(place):
        run("table.py", "--rows", place)
        run("linear.py", place)
        run("diagnosis.py", place)

    def audit():
        env.update(OUT=str(data))
        run("support.py")
        run("bridge_exact.py", root)
        run("deck.py")
        last(data / "contributions.json")
        env.pop("OUT")

    def chars(direct=False):
        if direct:
            run("audit_signs.py", root, data)
            run("audit_full.py", root, data)
        else:
            run("calc.py")
            run("check_classes.py", root, data, here / "factors")

    def local(second):
        target = work / ("second" if second else "primary")
        target.mkdir()
        env.update(OUT=str(target), GP=str(target / "gp"), ALT=str(int(second)))
        run("plan.py")
        assert get(work / "needs.json") == get(data / "needs.json")
        (work / "needs.json").rename(target / "needs.json")
        run("common.py", *masks)
        run("good.py", *masks)
        run(
            "local/run.py", "--output", target / "gp", *(["--second"] if second else [])
        )
        for filename in ["g-values.json", "g-added.json", "g-both.json"]:
            assert get(target / "gp" / filename) == get(data / filename), filename
        run("combine.py")
        fn = target / ("contributionsalt.json" if second else "contributions.json")
        equal(get(fn), get(data / "contributions.json"))
        last(fn)
        return target / "gp"

    if args.stage in ("audit", "all"):
        audit()
    if args.stage in ("characters", "all"):
        chars()
    if args.stage in ("direct", "all"):
        chars(True)
    if args.stage in ("local", "all"):
        first = local(False)
    if args.stage in ("second", "all"):
        second = local(True)
    if args.stage == "all":
        run("local/compare.py", first, second)
print("Verified stage:", args.stage)
