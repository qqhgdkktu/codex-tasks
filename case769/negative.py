"""Exercise the independent checker on seven damaged certificate copies."""
from contextlib import redirect_stdout
from copy import deepcopy
from io import StringIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory

if not __debug__:
    raise SystemExit("Run with assertions enabled.")
src = Path(__file__).resolve().parent
raw = json.loads((src / "certificate.json").read_text())
script = compile((src / "independent.py").read_text(), "independent.py", "exec")
mutations = {
    "zeroed X0": lambda d: d["aux"].update(X0=["0"]*8),
    "missing finite place": lambda d: d["finite"].pop(-1),
    "duplicate finite place": lambda d: d["finite"].__setitem__(1, d["finite"][0]),
    "failed local lift on quartic": lambda d: d["quartic_local"][0].update(t=["0"]*8),
    "failed local lift on C": lambda d: d["finite"][0].update(Z=["1"]+["0"]*7),
    "unnormalized second plane": lambda d: d["scales"].__setitem__(1, ["1"]+["0"]*7),
    "wrong real root chart": lambda d: d["real"].__setitem__(1, "0"),
}


def check(directory):
    with redirect_stdout(StringIO()):
        exec(script, {"__file__": str(directory / "independent.py")})


check(src)
print("ACCEPT original certificate")
with TemporaryDirectory() as temp:
    root = Path(temp)
    for name, op in mutations.items():
        d = deepcopy(raw)
        op(d)
        (root / "certificate.json").write_text(json.dumps(d))
        try:
            check(root)
        except AssertionError as error:
            print("REJECT", name, "line", error.__traceback__.tb_next.tb_next.tb_lineno)
        else:
            raise ValueError("Accepted tampered certificate", name)
