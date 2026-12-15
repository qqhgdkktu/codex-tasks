"""Re-elaborate the files, compare declarations and check the axiom lists."""

import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ALLOW = {"propext", "Quot.sound", "Classical.choice"}


def verify(name):
    source = ROOT / "formal" / f"{name}.lean"
    text = source.read_text()
    if re.search(r"\b(sorry|admit|native_decide|axiom|unsafe)\b", text):
        raise SystemExit(f"Unexpected declaration or tactic in {source.name}")
    proc = subprocess.run(
        ["lean", "-j1", str(source.relative_to(ROOT))],
        cwd=ROOT,
        text=True,
        capture_output=True,
        check=False,
    )
    print(proc.stdout, end="")
    if proc.returncode or proc.stderr or "warning:" in proc.stdout:
        raise SystemExit(f"Lean failed or emitted diagnostics: {proc.stderr}")
    baseline = (ROOT / "evidence" / f"{name.lower()}-axioms.txt").read_text()
    if proc.stdout.splitlines() != baseline.splitlines():
        raise SystemExit(f"Changed audit transcript for {name}")
    wanted = re.findall(r"^#print axioms (\w+)$", text, re.MULTILINE)
    declared = re.findall(r"^theorem (\w+)\b", text, re.MULTILINE)
    if sorted(declared) != sorted(wanted):
        raise SystemExit(f"Each named theorem needs one audit line in {name}")
    seen = []
    for line in proc.stdout.splitlines():
        match = re.fullmatch(
            r"'Depolarizing\."
            + name
            + r"\.(\w+)' (?:does not depend on any axioms|depends on axioms: \[([^\]]*)\])",
            line,
        )
        if not match:
            raise SystemExit("Unrecognized output: " + line)
        seen.append(match[1])
        used = set(match[2].split(", ")) if match[2] else set()
        if used - ALLOW:
            raise SystemExit("Unexpected axioms: " + str(used - ALLOW))
    if seen != wanted or not wanted:
        raise SystemExit(f"Incomplete audit for {name}")
    return len(wanted)


if __name__ == "__main__":
    version = subprocess.check_output(["lean", "--version"], text=True)
    print(version.strip())
    if "version 4.36.0," not in version:
        sys.exit("Use Lean v4.36.0 (see lean-toolchain).")
    total = verify("Dicke")
    print("Audited", total, "declarations.")
