"""Rational arithmetic for the displayed error budgets, conditional on the matrix bounds."""
from fractions import Fraction as F
from math import isqrt
import json
from pathlib import Path

if not __debug__:
    raise SystemExit("Use Python without -O")

def root_upper(n):
    k = isqrt(n)
    return k if k*k == n else k+1

# Four uses, sections 5–7. Conservative square-root bounds suffice.
b = 2**25
raw, compressed, null = 19493, 2552, 21
assert compressed-null == 2531
round_map = F(root_upper(raw*compressed), 2*b)
map_errors = 3 * (F(2000*52, b) + round_map)
assert map_errors < F('0.0097') and 51+map_errors < 52
round_blocks = F(root_upper(250000*compressed), 2*b)
unpack = F(root_upper(48)*52, b) + round_blocks
assert unpack < F('0.0004')
projector = F('1e-12') + F(305, 2*b)
assert projector < F('1e-5')
projection = unpack + 2 * (53*F('1e-5') + round_blocks)
assert projection < F('0.0023') and 52+projection < 53
repack = F(2*53,b) + round_map
assert repack < F('0.00012')
per_group = map_errors + root_upper(48)*projection + repack
assert per_group < F('0.027') and 2*per_group < F(1,16)
assert (F(1,8)-F(1,16))/51 == F(1,816)
correction = 36*816*F('4e-12')
assert correction < F('1.18e-7') < F('2e-6')
print('PASS four-use scalar budgets. Scaled correction bound', correction)

# Five uses, sections 1–3. The four projected squared norms sum to at most one.
data = json.loads((Path(__file__).parent/'contact/upper.json').read_text())
assert len(data['line']) == 6 and data['den'] == 2**120
beta = [F(x) for x in data['line'][2:]]
factor = 1+min([F(0),*beta])
assert factor == F('0.999904596731') and factor > 0
qa = F('0.22139222157712458061741315580171')
upper = F(data['q'])
assert upper == F(110851,500000)
assert 0 < upper-qa < F('0.000309779')
print('PASS five-use multiplier lower bound',factor)
print('Conditional on the matrix checks and the arguments in the preprints.')
