"""Recompute the nonvertical local classes on the seven S3457 charts."""

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

if not __debug__:
    raise SystemExit("Enable assertions.")
here = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "--root",
    type=Path,
    default=here.parents[1],
    help="Directory containing tower3457 and mixed3457",
)
parser.add_argument(
    "--output",
    type=Path,
    help="New directory for g-values.json and the seven temporary dyadic objects",
)
parser.add_argument(
    "--coefficients",
    type=Path,
    help="Reuse reconstructed rho.json and rho-base.json after checking both digests",
)
parser.add_argument(
    "--second",
    action="store_true",
    help="Use higher precision and the direct trace projector",
)
opt = parser.parse_args()
T = opt.root.resolve()
transport = T / "tower3457/transport"
src = [transport, T / "sixteen3457", T / "mixed3457", T / "higher3457", T / "tower3457"]
if not all(t.is_dir() for t in src):
    parser.error("Pass the project task directory in --root")
if opt.output and opt.output.exists():
    parser.error("Choose an output path that does not exist")
env = os.environ.copy()
env.update(
    T=str(T),
    PYTHONPATH=os.pathsep.join(map(str, src)),
    PYTHONDONTWRITEBYTECODE="1",
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
)
env.pop("PYTHONOPTIMIZE", None)
with tempfile.TemporaryDirectory(prefix="s3457-points-") as tmp:
    work = Path(tmp)

    def execute(script, *args):
        subprocess.run(
            [sys.executable, "-B", str(script), *map(str, args)],
            cwd=work,
            env=env,
            check=True,
        )

    shutil.copyfile(T / "higher3457/norm.json", work / "norm.json")
    data = json.loads((T / "sixteen3457/data/factors.json").read_text())
    (work / "rational.json").write_text(json.dumps(data["32"]))
    for script, name, digest in [
        (
            "quotient.py",
            "rho.json",
            "61d3c1949d8731652ff5ef1e1526b2de2ef1dba8920e5c1639d3720246ca09b3",
        ),
        (
            "basebridge.py",
            "rho-base.json",
            "7bdd6506d0674c056153492d4ab39768990bed0c0a7e7eb7b72fb8b7e0fa18d3",
        ),
    ]:
        if opt.coefficients:
            shutil.copyfile(opt.coefficients / name, work / name)
        else:
            execute(transport / script)
        assert hashlib.sha256((work / name).read_bytes()).hexdigest() == digest
    out = work / "result"
    out.mkdir()
    execute(here / "second.py", int(opt.second), out)
    execute(
        here / "both.py",
        here.parent / "data/needs.json",
        out / "g-both.json",
        160 if opt.second else 85,
    )
    result = json.loads((out / "g-values.json").read_text())
    canonical = json.dumps(result, sort_keys=True).encode()
    print("Normalized table SHA-256", hashlib.sha256(canonical).hexdigest())
    assert (
        len(result) == 287
        and sum(len(rows) for x in result.values() for rows in x.values()) == 955
    )
    added = json.loads((out / "g-added.json").read_text())
    assert (
        len(added) == 31
        and sum(len(rows) for x in added.values() for rows in x.values()) == 59
    )
    print(
        "Additional table SHA-256",
        hashlib.sha256(json.dumps(added, sort_keys=True).encode()).hexdigest(),
    )
    assert len(list(out.glob("dyadic-*.pkl"))) == 7
    print(
        "955 rows at 287 rational places, 59 additional rows at 31 places and 51 at 27 inert primes. The dyadic entries are supplied separately."
    )
    if opt.output:
        shutil.copytree(out, opt.output)
