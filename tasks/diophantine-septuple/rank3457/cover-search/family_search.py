"""Run a fixed box height on all reduced charts, checking each input digest."""

import json
import subprocess
import sys
from hashlib import sha256
from pathlib import Path


def search(binary, folder, mode, H):
    folder = Path(folder)
    rows = json.loads((folder / "manifest.json").read_text())
    assert [r["mask"] for r in rows] == list(range(32, 128))
    total = [0] * 5
    for row in rows:
        mask = row["mask"]
        src = (folder / f"m{mask:03d}.in").read_bytes()
        assert sha256(src).hexdigest() == row["input_sha256"]
        cp = subprocess.run(
            [binary, str(H), mode], input=src, stdout=subprocess.PIPE, check=True
        )
        s = cp.stdout.decode().strip().splitlines()
        assert s[0].startswith(f"height {H} mode {mode} primes ")
        assert s[-1].startswith("prefixes ")
        print("mask", mask, *s, sep=" ", flush=True)
        vals = list(map(int, s[-1].split()[1::2]))
        assert len(vals) == 5 and len(s) == 2 + vals[-2]
        total = [a + b for a, b in zip(total, vals)]
    print(
        "total",
        mode,
        H,
        "models",
        len(rows),
        "prefixes",
        total[0],
        "fourth_tests",
        total[1],
        "exact",
        total[2],
        "quartic_zeros",
        total[3],
        "diagonal_pass",
        total[4],
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    search(*sys.argv[1:])
