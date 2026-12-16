"""Fix each rational sign at three split comparison places and transport it."""

import json, pickle, sys
from pathlib import Path
from second import g2, ll  # isort: skip
from common import baseval
from cases import CASES
from prepoints import ref, valc
from value import go, load

m, i, t, extra = map(int, sys.argv[1:])
ll.install()
I, refs, targets = CASES[m, t]
assert i in I
H, s, q = load("t", m, i, t)
print("Coefficient", m, i, t, "index", H, "sign", s)
chosen = []
for p, b, n, c in refs:
    _, _, r, data = pickle.load(open(f"pt{p}-{n}-{c}-2.pkl", "rb"))
    assert len(data[3]) == 1 and r.parent().degree() == 1
    v = g2(n, i, p, r, data, alternate=True) ^ baseval(
        p, valc(n, i, r, data[4]) * ref(n, i, r)
    )
    pair = go(p, m, b, i, t, 2, 321 if extra else 0)
    chosen.append(pair.index(v))
    print("  calibrate", p, n, v, *pair)
assert len(set(chosen)) == 1
result = {}
for p, b, js in targets:
    if i not in js:
        continue
    pair = go(p, m, b, i, t, 2, 321 if extra else 0)
    result[p] = pair[chosen[0]]
    print("  test", p, "branch", b, "classes", *pair, "selected", result[p])
Path(f"answer{m}-{i}-{t}.json").write_text(json.dumps(result))
