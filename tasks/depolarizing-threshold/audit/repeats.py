"""Check interval consistency and kernel identity for the two repeat runs."""
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
from audit.bounds import ROOT, ball, verify


def records(path):
    return [json.loads(row) for row in path.read_text().splitlines() if row.startswith('{')]


def primary(case):
    path = ROOT/'evidence'/f'{case}.log'
    return ball(verify(case, path.read_text()))


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def check_shift(path):
    a,b = primary('2084')
    row, = records(path)
    check((row['q'],row['precision'],row['flint'])==('521/2500',752,'0.9.0'),'shift settings')
    left,right = ball(row['lower']),ball(row['upper'])
    check(0 < a <= left[0] <= left[1] < right[0] <= right[1] <= b,'2084 endpoints')
    print('2084: 752-bit translation enclosure contained in primary 736-bit ball.')


def check_replay(path):
    a,b = primary('2085')
    data,row = records(path)
    check(data['kernel_sha256']==sha256((ROOT/'audit/spectrum.py').read_bytes()).hexdigest(),
          'kernel digest')
    expected = dict(q='417/2000',t='361/500',mu=960,c_yu='97/100',prior='1/2',
                    input=2100,output=1950,precision=880,threads=1,poly=True,cutoff='1e-243')
    check(all(data[k]==v for k,v in expected.items()),'replay settings')
    c,d = ball(row['Ic'])
    left,right = ball(row['directional_lower']),ball(row['directional_upper'])
    check(F('7.15e-227')<c<=d<F('7.16e-227') and a<=c<=d<=b,'2085 containment')
    check(c<=left[0]<=left[1]<right[0]<=right[1]<=d,'2085 entropy check')
    check(row['positive'] and not row['negative'],'2085 sign')
    print('2085: 880-bit repeat contained in the 864-bit ball and Table 1.')


if __name__ == '__main__':
    check_shift(ROOT/'evidence/shift-2084.log')
    check_replay(ROOT/'evidence/replay-2085.log')
