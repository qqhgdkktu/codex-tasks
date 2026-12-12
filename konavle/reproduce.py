"""Replay the numerical part of the Konavle exclusion, using SageMath's Python."""
import argparse
from hashlib import sha256
import os
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
PIN = "8d4fd65a3b4c674bffc3d029a39b368a36f98f2ead24db5dfdc6f2274e102041"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="revision 14, see README")
    parser.add_argument("--lean", action="store_true", help="also check Lean 4.36.0")
    parser.add_argument("--alternate", action="store_true",
                        help="also rebuild Kummer bounds in Hilbert coordinates")
    args = parser.parse_args()
    packet = args.archive.resolve()
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        raise SystemExit("Assertions must be enabled.")
    if sha256(packet.read_bytes()).hexdigest() != PIN:
        raise SystemExit("Wrong archive. Required SHA-256 " + PIN)
    os.chdir(ROOT)
    os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
                      MKL_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
    from sage.version import version
    from sage.all import pari
    print("SageMath", version, "PARI", ".".join(map(str, pari.version())), flush=True)
    print("Revision 14", PIN, flush=True)
    runs = []

    def step(path, *params):
        print("\n==", path, "==", flush=True)
        subprocess.run([sys.executable, "-B", "-u", path, *params], check=True)
        runs.append(path)

    step("families/test_konavle.py", "-v")
    step("independent/basis.py")
    step("families/verify.py")
    step("families/dyadic.py")
    with tempfile.TemporaryDirectory() as tmp:
        binary = Path(tmp) / "grid"
        subprocess.run([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                        "independent/grid.cpp", "-o", binary], check=True)
        step("independent/grid.py", binary)
    step("konavle/source/source_check.py")
    step("konavle/twist/twist.py", packet)
    step("konavle/kummer/verify.py", packet)
    if args.alternate:
        step("konavle/kummer/alternate.py", packet)
    for name in ["odd_sieve", "coherent", "local_lattice", "quartics",
                 "deeper_odd", "sage_odd", "sage_dyadic"]:
        step("families/" + name + ".py", packet)
    q = "families/quartics.json"
    for label in (561, 769, 4096):
        base = f"case{label}/"
        for row in (ROOT / base / "SHA256SUMS").read_text().splitlines():
            digest, name = row.split()
            if sha256((ROOT / base / name).read_bytes()).hexdigest() != digest:
                raise SystemExit("Changed file: " + base + name)
        step(base + "verify.py", "--quartics", q)
        step(base + "independent.py")
        step(base + "bridge.py", packet, "--quartics", q)
        step(base + "negative.py")
    step("konavle/verify849.py", packet)
    step("konavle/independent849.py")
    step("konavle/negative849.py")
    if args.lean:
        step("konavle/check_lean.py")
    print(f"PASS: {len(runs)} programs completed. The proof also uses the written arguments.")


if __name__ == "__main__":
    main()
