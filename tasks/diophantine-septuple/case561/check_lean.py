"""Recompile the three Lean files and inspect all their theorem dependencies."""
from hashlib import sha256
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
OLD = HERE / "Residual.lean"
if not OLD.exists():
    OLD = HERE.parent / "formal/Residual.lean"
if sha256(OLD.read_bytes()).hexdigest() != "4bb4a9c42b1cb6564b08a3d9ca61e0ff896f2633e9c8a1ccfc330d4ef0ca413f":
    raise SystemExit("Expected the companion edition of Residual.lean.")
PREV = HERE / "Obstruction.lean"
if not PREV.exists():
    PREV = HERE.parent / "case769/Obstruction.lean"
if sha256(PREV.read_bytes()).hexdigest() != "52e530b6dab38e6c3292bb4fc2a322dd105f10eadd6ca345ad569a770572daac":
    raise SystemExit("Expected the companion edition of Obstruction.lean.")
LEAN = os.environ.get("LEAN", "lean")
allowed = {"propext", "Classical.choice", "Quot.sound"}
version = subprocess.check_output([LEAN, "--version"], text=True).strip()
print(version)
if not re.search(r"version 4\.36\.0\b", version):
    raise SystemExit("Expected Lean 4.36.0.")

with TemporaryDirectory() as tmp:
    env = dict(os.environ, LEAN_PATH=tmp)
    count = 0
    for src in (OLD, PREV, HERE / "Cover561.lean"):
        text = src.read_text()
        if re.search(r"\b(sorry|axiom|admit|native_decide|unsafe|implemented_by)\b", text):
            raise SystemExit(f"Unexpected declaration or placeholder in {src.name}")
        names = set(re.findall(r"^theorem (\w+)", text, re.M))
        directives = set(re.findall(r"^#print axioms (\w+)", text, re.M))
        if not names or names != directives:
            raise SystemExit("Incomplete #print axioms coverage")
        target = Path(tmp) / src.with_suffix(".olean").name
        p = subprocess.run([LEAN, "-o", str(target), src.name], cwd=src.parent,
                           env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        print(p.stdout, end="")
        if p.returncode or "warning:" in p.stdout or "error:" in p.stdout:
            raise SystemExit("Lean compilation failed or emitted diagnostics")
        reports = re.findall(r"'([^']+)' (?:depends on axioms:\s*\[([^\]]*)\]|does not depend on any axioms)", p.stdout)
        if {n.rsplit(".", 1)[-1] for n, _ in reports} != names or len(reports) != len(names):
            raise SystemExit("Missing or repeated axiom report")
        for theorem, axioms in reports:
            if axioms and not {x.strip() for x in axioms.split(",")} <= allowed:
                raise SystemExit(f"{theorem}: {axioms}")
        print(f"{src.name}: {len(names)} theorem audits passed.")
        count += len(names)
    print(f"PASS: {count} statements in the three files.")
