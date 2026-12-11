"""One-thread sensitivity replay. Run with Python from the repository root.
Shares the offset kernel and low-rank solver with audit.spectrum. This is
a repeat with different precision and truncation, not another implementation.
"""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import flint
from audit import spectrum as sp


def main():
    start = time.monotonic()
    flint.ctx.threads = 1
    flint.ctx.prec = 880
    R = flint.arb
    q = Fraction(417, 2000)
    t = 1 - 4 * q / 3
    assert t == Fraction(361, 500)
    mu, n, d = 960, 2100, 1950
    # Match the Yu convention exp[-(k-mu)^2/(4 mu c^2)] for c = 97/100.
    width = (R(2) * R(97)**2 / 10000).sqrt()
    cutoff = R('1e-243')
    print(json.dumps(dict(flint=flint.__version__, precision=flint.ctx.prec,
                          threads=flint.ctx.threads, q=str(q), t=str(t),
                          mu=mu, c_yu='97/100', prior='1/2', input=n, output=d,
                          cutoff='1e-243', poly=True,
                          kernel_sha256=sha256(Path(sp.__file__).read_bytes()).hexdigest())),
          flush=True)
    records = []

    def certify(matrix, cut):
        vals = sp.low_rank(matrix, cut)
        records.append((matrix.nrows(), vals))
        return vals

    result = sp.compute(R(t.numerator) / t.denominator, R(mu), width,
                        R(1)/2, n, d, cutoff, certify, True)
    assert [r[0] for r in records] == [d//3, 2*d//3] * 3
    # Reassemble the lower spectra in reverse block order in natural units.
    # Bound losses and gains separately before taking the difference in bits.
    intervals = []
    for side in range(2):
        terms = [v for _, block in records[side::2] for v in block if v > 0]
        delta = (1 - sum(reversed(terms), R(0))).upper()
        assert 0 < delta < R(1)/10
        lower_entropy = sum((x*(1/x).log() for x in reversed(terms)), R(0))
        cap = delta * (R((1+side)*(d+1)) / delta).log()
        intervals.append((lower_entropy - delta, lower_entropy + cap))
    lo = (intervals[0][0] - intervals[1][1]) / R(2).log()
    hi = (intervals[0][1] - intervals[1][0]) / R(2).log()
    print(json.dumps(dict(Ic=result.str(32), positive=bool(result>0),
                          negative=bool(result<0), directional_lower=lo.str(22),
                          directional_upper=hi.str(22))), flush=True)
    print("Seconds:", round(time.monotonic() - start, 1), flush=True)
    if not (result.lower() <= lo.lower() < hi.upper() <= result.upper()):
        raise ArithmeticError("Unexpected disagreement in entropy reconstruction")


if __name__ == '__main__':
    main()
