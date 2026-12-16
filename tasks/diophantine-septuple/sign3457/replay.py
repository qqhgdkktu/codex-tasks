"""Recompute the trace coefficients and all local tests in a private directory."""

import argparse, os, shutil, subprocess, sys, tempfile, hashlib, json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from cases import KEYS, requests

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "lift3457"))
from paths import ROOT, SOURCE, load

p = argparse.ArgumentParser(description=__doc__)
p.add_argument(
    "--coefficients", type=Path, help="Reuse the two digest-checked transition files."
)
p.add_argument("--workers", type=int, default=2)
p.add_argument(
    "--extra",
    type=int,
    default=0,
    help="Additional p-adic digits and a different choice of auxiliary roots.",
)
opt = p.parse_args()
assert opt.extra >= 0
env = os.environ.copy()
env["PYTHONPATH"] = os.pathsep.join(str(ROOT / t) for t in ["lift3457"] + SOURCE)
env.pop("PYTHONOPTIMIZE", None)
with tempfile.TemporaryDirectory(prefix="sign3457-") as name:
    work = Path(name)
    (work / "certificates").mkdir()

    def run(file, *args):
        r = subprocess.run(
            [sys.executable, "-Bu", str(file), *map(str, args)],
            cwd=work,
            env=env,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )
        if r.returncode:
            print(r.stdout, file=sys.stderr)
            r.check_returncode()
        return r.stdout

    shutil.copyfile(ROOT / "higher3457/norm.json", work / "norm.json")
    (work / "rational.json").write_text(
        json.dumps(load(ROOT / "sixteen3457/data/factors.json")["32"])
    )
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
    run(HERE / "gamma.py")

    def form(key):
        for script in ("normsign", "normal", "traceform", "pick"):
            run(HERE / (script + ".py"), *key)
        return key

    with ThreadPoolExecutor(max_workers=opt.workers) as pool:
        for key in pool.map(form, KEYS):
            print("Trace", *key, flush=True)
        for q in pool.map(
            lambda v: (run(HERE / "points.py", v, opt.extra), v)[1], sorted(requests())
        ):
            print("Point", q, flush=True)
        for key in pool.map(lambda k: run(HERE / "evaluate.py", *k, opt.extra), KEYS):
            print(key, end="", flush=True)
    print(run(HERE / "check.py"), end="")
