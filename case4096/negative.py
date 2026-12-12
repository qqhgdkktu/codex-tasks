"""Run fault-injection tests on the arithmetic, independently of any digest."""
from contextlib import redirect_stdout
from copy import deepcopy
from io import StringIO
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

if not __debug__:
    raise SystemExit("Run with assertions enabled.")
src = Path(__file__).resolve().parent
raw = json.loads((src / "certificate.json").read_text())
script = compile((src / "verify.py").read_text(), "verify.py", "exec")
changes = {
    "coefficient of word 80": lambda d: d["targets"][0]["quartic"]["X4"].__setitem__(0, "0"),
    "missing target 112": lambda d: d["targets"].pop(),
    "duplicate place for 32": lambda d: d["targets"][1]["local"].__setitem__(0, d["targets"][1]["local"][1]),
    "invalid root for 112": lambda d: d["targets"][2]["local"][0].update(Z=["0"]*8),
    "missing auxiliary curve": lambda d: d["curves"].pop(),
    "norm on A": lambda d: d["curves"][0]["aux"].update(X0=["0"]*8),
    "missing finite place on A": lambda d: d["curves"][0]["finite"].pop(),
    "real sign on A": lambda d: d["curves"][0]["real"][1].__setitem__(0, 0),
    "plane scale on B": lambda d: d["curves"][1]["scales"].__setitem__(1, ["1"]+["0"]*7),
    "false lift above 5 on B": lambda d: d["curves"][1]["finite"][8].update(Z=["1"]+["0"]*7),
    "omitted place over 645529 on B": lambda d: d["curves"][1]["finite"].pop(16),
}


def check(directory):
    with redirect_stdout(StringIO()), patch.object(sys, "argv", ["verify.py"]):
        exec(script, {"__file__": str(directory / "verify.py")})


check(src)
print("ACCEPT original certificate")
with TemporaryDirectory() as temp:
    root = Path(temp)
    for name, op in changes.items():
        d = deepcopy(raw)
        op(d)
        (root / "certificate.json").write_text(json.dumps(d))
        try:
            check(root)
        except AssertionError:
            print("REJECT", name)
        else:
            raise ValueError("Accepted tampered certificate", name)
