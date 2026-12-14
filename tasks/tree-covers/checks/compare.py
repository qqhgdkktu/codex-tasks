"""Cross-check the printed numerical evidence and the eight Lean inputs."""
from pathlib import Path
import re

base = Path(__file__).resolve().parents[1]
if not __debug__:
    raise SystemExit("Assertions must be enabled.")

paper = (base / "proof/ru/RESULT.md").read_text(encoding="utf-8")
# The reading edition adds a byline and avoids emphasis markers in TeX.
online = (base / "proof/ru/README.md").read_text(encoding="utf-8")
title, byline, body = online.split("\n\n", 2)
assert "Mikita Aharodni" in byline and "(RESULT.md)" in byline
normalized = body.replace(r"_{\ast}", "_*").replace(r"\vert_{C", "|_{C")
normalized = normalized.replace(r"\mathrm{tr}", r"\operatorname{tr}")
for number in ("1", "2", "3"):
    normalized = normalized.replace(r"\qquad (" + number + ")", r"\tag{" + number + "}")
assert title + "\n\n" + normalized == paper, "Russian editions diverged"
blocks = re.findall(r"```text\n(.*?)```", paper, re.S)
assert len(blocks) == 2
for name, expected in zip(("verify", "audit"), blocks):
    assert (base / f"build/{name}.log").read_bytes() == expected.encode(), name

lean = (base / "lean/Terminal.lean").read_text(encoding="utf-8")
encoded = lean.split("def cases9 : List Case := [", 1)[1].split("set_option", 1)[0]
rows = []
for record in re.findall("⟨([^⟩]+)⟩", encoded):
    *trees, x, y, z, w, v = map(int, re.findall(r"\d+", record))
    subset = sum(1 << i for i in (x, y, z, w))
    rows.append(" ".join(map(str, ["certificate", *trees, subset, v, x, y])))
assert len(rows) == 8
assert rows == (base / "checks/terminal.txt").read_text().splitlines()
print("The two transcripts agree with §6. The eight Lean inputs agree with terminal.txt.")
