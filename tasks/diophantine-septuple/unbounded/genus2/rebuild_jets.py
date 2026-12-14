"""Recompute the local certificates, then exercise deliberately false inputs."""
from pathlib import Path
import json
from fractions import Fraction as Q
import jet

def must_reject(t, p, n, a, b, expected):
    try:
        jet.check_jet(t, p, n, a, b)
    except ArithmeticError as exc:
        if str(exc) != expected:
            raise
        return
    raise AssertionError('Did not reject the changed certificate: ' + expected)

if __name__ == '__main__':
    rows = json.loads(Path(__file__).with_name('jets.json').read_text())
    for r in rows:
        t = tuple(map(Q, r['T']))
        w = jet.witness(t, r['p'])
        if w != {k:r[k] for k in ('p','n','c','e','A','B')}:
            raise AssertionError(r['id'])
    print('Reconstructed all', len(rows), 'polynomial certificates')
    r, = [v for v in rows if v['id']=='S3457']
    t = tuple(map(Q,r['T']))
    a, b, p, n = r['A'], r['B'], r['p'], r['n']
    must_reject(t[:-1]+t[:1], p, n, a, b, 'sextuple')
    must_reject(t, p*p, n, a, b, 'odd prime')
    must_reject(t, p, n, [0]+a[1:], b, 'degree and branch')
    must_reject(t, p, n, a[:1]+[a[1]+1]+a[2:], b, 'norm')
    if jet.check_jet(t,p,n,[a[0]+p]+a[1:],b) != (26,11):
        raise AssertionError('unexpected dependence on lifting A')
    print('Rejected a repeated entry, a composite modulus, a wrong branch and a wrong norm')
    print('Lifting the constant term by 37 leaves the obstruction unchanged')
