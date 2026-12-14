"""Check that the 849 verifier rejects damaged arithmetic witnesses."""
from contextlib import redirect_stdout
from copy import deepcopy
from io import StringIO
import json
from pathlib import Path
import runpy
import sys
from tempfile import TemporaryDirectory

if not __debug__:
    raise SystemExit("Assertions required.")
src = Path(__file__).resolve().parent
raw = json.loads((src / "certificate849.json").read_bytes())
one = ["1"] + ["0"] * 7
tests = {
    "different label": lambda r: r.update(mask=4096),
    "different word": lambda r: r.update(word=0),
    "different selector": lambda r: r.update(selector=1),
    "target scalar": lambda r: r.update(c=one),
    "auxiliary scalar": lambda r: r.update(d=one),
    "tangent coefficient": lambda r: r["line"].__setitem__(1, one),
    "omitted prime": lambda r: r["aux"].pop(),
    "duplicate prime": lambda r: r["aux"].__setitem__(1, r["aux"][0]),
    "corrupted lift on target": lambda r: r["test"][0].update(Z=one),
    "corrupted lift on auxiliary": lambda r: r["aux"][0].update(Z=one),
}


def run(file):
    args = sys.argv
    try:
        sys.argv = ["verify849.py", "--certificate", str(file)]
        with redirect_stdout(StringIO()):
            runpy.run_path(str(src / "verify849.py"), run_name="__main__")
    finally:
        sys.argv = args


run(src / "certificate849.json")
print("ACCEPT original certificate")
with TemporaryDirectory() as tmp:
    path = Path(tmp) / "copy.json"
    for label, change in tests.items():
        bad = deepcopy(raw)
        change(bad)
        path.write_text(json.dumps(bad))
        try:
            run(path)
        except AssertionError:
            print("REJECT", label)
        else:
            raise AssertionError("Corruption accepted: " + label)
print("PASS: rejected all ten damaged copies.")
