"""Reproduce the local calculations in a private temporary directory."""

import argparse, hashlib, json, os, shutil, subprocess, sys, tempfile
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions required.")
here = Path(__file__).resolve().parent
args = argparse.ArgumentParser(description=__doc__)
args.add_argument(
    "--root",
    type=Path,
    default=here.parent,
    help="Directory containing higher3457, mixed3457, rank3457 and unbounded",
)
args.add_argument(
    "--models",
    type=Path,
    help="Export the seven regenerated models in a new directory.",
)
args.add_argument(
    "--generate",
    type=Path,
    help="Recompute all witness searches, leaving generated files in a new directory instead of checking the retained witnesses.",
)
args.add_argument(
    "--norms-only",
    action="store_true",
    help="Check just the retained intermediate norm certificates.",
)
opt = args.parse_args()
root = opt.root.resolve()
if not all(
    (root / p).is_dir() for p in ["higher3457", "mixed3457", "rank3457", "unbounded"]
):
    args.error("Use --root to specify the task root.")
if opt.norms_only and (opt.generate or opt.models):
    args.error("Incompatible modes")
if opt.generate and opt.models:
    args.error("The generator already saves the models.")
if any(p and p.exists() for p in [opt.generate, opt.models]):
    args.error("Use a new directory for the requested output.")
env = os.environ.copy()
env.update(
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
    PYTHONDONTWRITEBYTECODE="1",
    PYTHONPATH=os.pathsep.join(
        map(str, [here, root / "mixed3457", root / "higher3457"])
    ),
)
data = here / "data"


def read(path):
    return json.loads(Path(path).read_text())


def store(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value))


def work(tmp):
    def run(script, *args, quiet=False):
        path = here / script if isinstance(script, str) else script
        print(
            "Checking",
            path.name,
            *[str(x) for x in args if not isinstance(x, Path)],
            flush=True,
        )
        subprocess.run(
            [sys.executable, "-B", str(path), *map(str, args)],
            cwd=tmp,
            env=env,
            check=True,
            stdout=subprocess.DEVNULL if quiet else None,
        )

    if not opt.generate:
        for name in ["midnorm.json", "quartic.json"]:
            shutil.copyfile(data / name, tmp / name)
        for tag, z in read(data / "conics.json").items():
            store(tmp / "quadratic" / (tag + ".json"), z)
        for tag, rows in read(data / "factors.json").items():
            folder = tmp if tag == "32" else tmp / "marks" / tag
            store(folder / "rational.json", rows)
    shutil.copyfile(root / "higher3457/norm.json", tmp / "norm.json")
    if not opt.norms_only:
        if opt.generate:
            run("rational.py")
            run("marks.py")
        run("shift.py")
        run(root / "higher3457/solve.py", quiet=True)
        sol = read(tmp / "solution.json")
        assert [sol[v] for v in ["n", "nr", "rank"]] == [632, 776, 617]
        if not opt.generate:
            assert sol == read(data / "solution.json")
        print(
            "Shifted lift: 776 equations, 632 unknowns, rank 617, nullity 15",
            flush=True,
        )
        run("transport.py")
        run("align.py")
        if not opt.generate:
            assert read(tmp / "aligned.json") == read(data / "aligned.json")
        run("second.py")
        run("transport.py", "second")
        run("align.py", "second")
        run("seven.py")
        if not opt.generate:
            assert read(tmp / "specialization.json") == read(
                data / "specialization.json"
            )
            for m, h in read(data / "model-hashes.json").items():
                assert (
                    hashlib.sha256(
                        (tmp / "marks" / m / "models.json").read_bytes()
                    ).hexdigest()
                    == h
                )
            print(
                "Seven model hashes and all recorded specializations agree.", flush=True
            )
        if opt.generate:
            run("auxprimes.py")
            run("midextended.py", 650)
            run("batchconic.py", 0, 1, 2, 3)
            run("quartic.py")
    run("midcheck.py")
    run("simpleconics.py", root)
    run("checkquartic.py")
    if not opt.generate:
        # A statement about the retained conics. A regenerated set of
        # conics can have different coordinate sections.
        run("search_sections.py")
        run("sections.py", root)
        run("sections.py", root, tmp, tmp / "sections.json")
    if opt.models:
        opt.models.mkdir(parents=True)
        for m in read(data / "model-hashes.json"):
            shutil.copyfile(
                tmp / "marks" / m / "models.json", opt.models / (m + ".json")
            )
    print("All requested checks passed.", flush=True)


if __name__ == "__main__":
    if opt.generate:
        opt.generate.mkdir(parents=True)
        work(opt.generate.resolve())
    else:
        with tempfile.TemporaryDirectory() as temp:
            work(Path(temp))
