"""Build the five Lean files in isolation and audit every named theorem."""
from hashlib import sha256
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
SOURCES = [
    ("formal/Residual.lean", "Residual", 29, "4bb4a9c42b1cb6564b08a3d9ca61e0ff896f2633e9c8a1ccfc330d4ef0ca413f"),
    ("case769/Obstruction.lean", "Cover769", 14, "52e530b6dab38e6c3292bb4fc2a322dd105f10eadd6ca345ad569a770572daac"),
    ("case561/Cover561.lean", "Cover561", 11, "31c229c681ec1b0e385ad3674e8b311cc823cc4eeb98ad09113be07bf503ae4a"),
    ("case4096/Cover4096.lean", "Cover4096", 38, "e982d777bf332fbbe156719b4d6a6a24129b07b1181ecbf846e1d8bd4602d493"),
    ("konavle/Cover849.lean", "Cover849", 12, None),
]
LEAN = os.environ.get("LEAN", "lean")
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
REPORT = re.compile(
    r"'([^']+)' (?:depends on axioms:\s*\[([^\]]*)\]|does not depend on any axioms)"
)


def check_source(path, namespace):
    """Match the declaration and #print lists, including nested namespaces."""
    text = path.read_text(encoding="utf-8")
    if re.search(r"\b(sorry|axiom|admit|native_decide|unsafe|implemented_by)\b", text):
        raise SystemExit(f"Unexpected declaration or placeholder in {path.name}")
    stack, names, directives = [], [], []
    for line in text.splitlines():
        if m := re.fullmatch(r"namespace (\w+)", line):
            stack.append(m[1])
        elif stack and line == f"end {stack[-1]}":
            stack.pop()
        elif m := re.match(r"theorem (\w+)", line):
            names.append(".".join(stack + [m[1]]))
        elif m := re.fullmatch(r"#print axioms ([\w.]+)", line):
            directives.append(".".join(stack + [m[1]]))
    if (stack or not names or len(set(names)) != len(names)
            or not all(n.startswith(namespace + ".") for n in names)
            or sorted(names) != sorted(directives)):
        raise SystemExit(f"Incomplete or ambiguous theorem coverage in {path.name}")
    return set(names)


def audit():
    version = subprocess.check_output([LEAN, "--version"], text=True).strip()
    print(version)
    if not re.search(r"version 4\.36\.0\b", version):
        raise SystemExit("Expected Lean 4.36.0.")
    with TemporaryDirectory() as tmp:
        env = dict(os.environ, LEAN_PATH=tmp)
        count = 0
        for rel, namespace, expected, digest in SOURCES:
            src = HERE / Path(rel).name
            if not src.is_file():
                src = HERE.parent / rel
            data = src.read_bytes()
            if digest and sha256(data).hexdigest() != digest:
                raise SystemExit(f"Expected the companion edition of {src.name}")
            local = Path(tmp) / src.name
            local.write_bytes(data)
            names = check_source(local, namespace)
            if len(names) != expected:
                raise SystemExit(f"Expected {expected} theorems in {src.name}")
            p = subprocess.run(
                [LEAN, "-o", local.with_suffix(".olean").name, local.name],
                cwd=tmp, env=env, text=True, stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
            )
            print(p.stdout, end="")
            if p.returncode or "warning:" in p.stdout or "error:" in p.stdout:
                raise SystemExit("Lean compilation failed or emitted diagnostics")
            reports = REPORT.findall(p.stdout)
            if {n for n, _ in reports} != names or len(reports) != len(names):
                raise SystemExit(f"Missing or repeated axiom report in {src.name}")
            for name, axioms in reports:
                if axioms and not {x.strip() for x in axioms.split(",")} <= ALLOWED:
                    raise SystemExit(f"{name}: {axioms}")
            print(f"{src.name}: {len(names)} theorem audits passed.")
            count += len(names)
        print(f"PASS: {count} statements in the five files.")


if __name__ == "__main__":
    audit()
