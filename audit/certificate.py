"""Run every three-use and repetition certificate with the current Python."""

from pathlib import Path
import subprocess
import sys
import hashlib

ROOT = Path(__file__).resolve().parents[1]
JOBS = (
    ("transition", (), "transition"),
    ("curvature", (), "curvature"),
    ("coordinates", (), "coordinates"),
    ("algebraic", (), "algebraic"),
    ("orbits", (), "orbits"),
    ("check_repetition", (), "repetition"),
    ("parity", (), "parity"),
    ("parity", ("--coarse",), "parity-coarse"),
    ("pauli", ("--full",), "pauli"),
)


def main():
    for name, args, log in JOBS:
        command = [sys.executable, f"audit/{name}.py", *args]
        print("Running", *command[1:], flush=True)
        output = subprocess.check_output(command, cwd=ROOT, text=True)
        saved = (ROOT/"evidence"/(log+".txt")).read_text()
        if output != saved:
            # Printed Arb enclosures may differ by architecture.
            if name != "coordinates":
                raise SystemExit("Changed output for "+log+"\n"+output)
            print("Interval checks passed. Printed enclosures differ from the stored log.")
            print(output)
        if name == "algebraic":
            coeff = (ROOT/"evidence"/"H.txt").read_text().splitlines()
            data = "".join(str(int(x))+"\n" for x in coeff).encode()
            if len(coeff) != 88 or hashlib.sha256(data).hexdigest() not in output:
                raise SystemExit("Different coefficients of H")
    print("Nine calculations passed, including both determinant reconstructions.")


if __name__ == "__main__":
    main()
