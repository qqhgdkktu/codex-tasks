"""Rebuild the four Kummer radicands over every retained middle field."""

import argparse, ast, os, sys, subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

HERE = Path(__file__).resolve().parent
BASE = Path(os.environ.get("CHECK_BASE", HERE.parent))


def labels():
    data = {}
    for s in (BASE / "fibres3457/targets.log").read_text().splitlines():
        if s.startswith("Sufficient middle labels"):
            _, _, _, a, n, b = s.split(" ", 5)
            data[int(a)] = ast.literal_eval(b)
            assert len(data[int(a)]) == int(n)
    out = [(l, m) for l, z in data.items() for m in z]
    assert len(out) == len(set(out)) == 132
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workers", type=int, default=2)
    p.add_argument("--resume", action="store_true")
    arg = p.parse_args()
    Path("data").mkdir(exist_ok=True)
    names = [f"{l}-{m}" for l, m in labels()]
    if arg.resume:
        names = [n for n in names if not Path(f"data/{n}.json").exists()]

    def build(group):
        if group:
            subprocess.run(
                [sys.executable, "-Bu", str(HERE / "descend.py"), *group], check=True
            )

    with ThreadPoolExecutor(arg.workers) as pool:
        list(pool.map(build, [names[j :: arg.workers] for j in range(arg.workers)]))
