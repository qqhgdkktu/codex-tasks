"""Recompute 32 transport constants, 8,192 joint sign checks and 1,084 local squares."""

import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from argparse import ArgumentParser
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions required.")
here = Path(__file__).resolve().parent
parser = ArgumentParser(description=__doc__)
parser.add_argument(
    "--root",
    type=Path,
    default=here.parents[1],
    help="Directory containing mixed3457, higher3457, sixteen3457",
)
args = parser.parse_args()
task = args.root.resolve()
src = [task / x for x in ("sixteen3457", "mixed3457", "higher3457")]
if not all(t.is_dir() for t in src):
    parser.error("Pass --root pointing to the project task directory.")
env = os.environ.copy()
env.update(
    T=str(task),
    PYTHONDONTWRITEBYTECODE="1",
    PYTHONPATH=os.pathsep.join(map(str, src)),
    OMP_NUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
)
env.pop("PYTHONOPTIMIZE", None)

with tempfile.TemporaryDirectory(prefix="s3457-transport-") as tmp:
    work = Path(tmp)

    def execute(script):
        print("Checking", script, flush=True)
        subprocess.run(
            [sys.executable, "-B", str(here / script)], cwd=work, env=env, check=True
        )

    def digest(name, expected):
        value = hashlib.sha256((work / name).read_bytes()).hexdigest()
        if expected != value:
            raise AssertionError((name, value))
        print(name, "SHA-256", value, flush=True)

    shutil.copyfile(task / "higher3457/norm.json", work / "norm.json")
    factors = json.loads((task / "sixteen3457/data/factors.json").read_text())
    (work / "rational.json").write_text(json.dumps(factors["32"]))
    execute("quotient.py")
    digest(
        "rho.json", "61d3c1949d8731652ff5ef1e1526b2de2ef1dba8920e5c1639d3720246ca09b3"
    )
    execute("basebridge.py")
    digest(
        "rho-base.json",
        "7bdd6506d0674c056153492d4ab39768990bed0c0a7e7eb7b72fb8b7e0fa18d3",
    )
    execute("finite_bridge.py")
    execute("local_lift.py")
print(
    "Verified 32 exact constants, 8192 joint signs and 1084 local squares. No Cassels-Tate value computed."
)
