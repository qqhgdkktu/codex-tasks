"""Recompute the supplementary rows, or only the two-prime-power local test."""

import argparse, hashlib, subprocess, sys, shutil, tempfile, json, os
from pathlib import Path
from paths import HERE, ROOT, SOURCE, load

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("stage", choices=["local", "points", "second"])
p.add_argument(
    "--coefficients",
    type=Path,
    help="Reuse reconstructed transition coefficients, with digest checks",
)
opt = p.parse_args()
env = os.environ.copy()
env["PYTHONPATH"] = os.pathsep.join(str(ROOT / t) for t in SOURCE)
env.pop("PYTHONOPTIMIZE", None)
with tempfile.TemporaryDirectory(prefix="lift3457-") as name:
    work = Path(name)

    def run(file, *args):
        subprocess.run(
            [sys.executable, "-Bu", str(file), *args], cwd=work, env=env, check=True
        )

    shutil.copyfile(ROOT / "higher3457/norm.json", work / "norm.json")
    (work / "rational.json").write_text(
        json.dumps(load(ROOT / "sixteen3457/data/factors.json")["32"])
    )
    if opt.stage == "local":
        run(HERE / "local47.py")
    else:
        for fn, script, digest in [
            (
                "rho.json",
                "quotient.py",
                "61d3c1949d8731652ff5ef1e1526b2de2ef1dba8920e5c1639d3720246ca09b3",
            ),
            (
                "rho-base.json",
                "basebridge.py",
                "7bdd6506d0674c056153492d4ab39768990bed0c0a7e7eb7b72fb8b7e0fa18d3",
            ),
        ]:
            if opt.coefficients:
                shutil.copyfile(opt.coefficients / fn, work / fn)
            else:
                run(ROOT / "tower3457/transport" / script)
            assert hashlib.sha256((work / fn).read_bytes()).hexdigest() == digest
        for mode in ("vertical", "point"):
            run(HERE / "observations.py", mode, str(int(opt.stage == "second")))
