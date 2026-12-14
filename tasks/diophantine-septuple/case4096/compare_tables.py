"""Compare the numerical constants checked by Lean and SageMath.

No external packages required. This is a source comparison. It does not
replace either proof checking or recomputation in the number field.
"""
import ast
from pathlib import Path
import re

if not __debug__:
    raise SystemExit("Run with assertions enabled.")
here = Path(__file__).resolve().parent
src = ast.parse((here / "verify.py").read_text())
lean = (here / "Cover4096.lean").read_text()
earlier = here / "Cover561.lean"
if not earlier.exists():
    earlier = here.parent / "case561/Cover561.lean"
prev = earlier.read_text()


def value(name):
    (d,) = [x for x in src.body if isinstance(x, ast.Assign)
            and isinstance(x.targets[0], ast.Name) and x.targets[0].id == name]
    return ast.literal_eval(d.value)


def table(pattern, text):
    (hit,) = re.findall(pattern, text)
    return ast.literal_eval(hit)


scaled = value("scaled")
z = table(r"def cNum : List Int :=\s*(\[[^\]]+\])", prev)
assert [6*x for x in z] == scaled[0] and 6*53600952 == 321605712
for w, coeffs in zip([32,112], scaled[1:], strict=True):
    assert table(rf"\| t{w} => (\[[^\]]+\])", lean) == coeffs
for a, lab in enumerate("AB"):
    orders = table(rf"\| {lab} => (\[[^\]]+\])", lean)
    assert orders == value("expected_orders")[a]
    for k,t in enumerate([80,32,112]):
        (tests,) = re.findall(rf"\| {lab}, t{t} +=> (\[[^\]]+\])", lean)
        rows = [list(map(int, x.split(","))) for x in re.findall(r"⟨([^⟩]+)⟩", tests)]
        assert len(rows) == 3
        for m,(e,two,unit,c,x,y,z) in enumerate(rows):
            assert [e,two] == [[2,28],[2,100],[4,336]][m]
            assert [unit,c] == [value("digits_w")[a][m],value("digits_c")[m][k]]
            assert (x,y,z) == value("conics")[a][m][k][:3]
print("PASS: 24 numerator entries, 39 orders and 18 sets of dyadic digits and conics agree.")
