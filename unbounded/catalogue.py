"""Verify census labels and regenerate the statistics in section 10.
Usage: python3 catalogue.py /path/to/sextuples.csv  (or --download).
This is optional. No network access is needed for verify.sh.
"""
import csv
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile
from collections import Counter
from fractions import Fraction as Q
import contextlib

HERE = Path(__file__).resolve().parent
SCRIPTS = HERE / 'elliptic'
sys.path.insert(0, str(SCRIPTS))
from census_orbits import census
from census_indices import orbit_ids
from verify import V, BASE, P, S, law

URL = 'https://rstation.ai/api/v1/papers/diophantine_septuple_191/versions/2/supplement'
DIGEST = 'd10995b7a9c7158d4530970ab25bce1da10957dc8c75fff2da132891b2ac6496'
TEN = 'S0720 S1190 S1553 S1557 S2652 S2688 S3098 S3522 S4014 S4045'.split()

def read_source(arg):
    if arg == '--download':
        buf = subprocess.run(['curl', '-q', '-fsSL', '--max-time', '90', URL],
                             capture_output=True, check=True).stdout
        with zipfile.ZipFile(io.BytesIO(buf)) as z:
            names = [s for s in z.namelist() if s.split('/')[-1] == 'sextuples.csv']
            assert len(names) == 1
            data = z.read(names[0])
    else:
        data = Path(arg).read_bytes()
    if hashlib.sha256(data).hexdigest() != DIGEST:
        raise ValueError('This is not the pinned, byte-exact sextuples.csv (paper 191 v2).')
    return data

def run(root, raw):
    source = root / 'sextuples.csv'
    source.write_bytes(raw)
    print('SHA-256', DIGEST)
    entries = list(csv.DictReader(io.StringIO(raw.decode('utf-8'))))
    records = {r['id']: tuple(map(Q, r['entries'].split())) for r in entries}
    assert len(records) == len(entries) == 4388
    manifest = list(csv.DictReader((HERE / 'genus2/manifest.csv').open()))
    rows = json.loads((HERE / 'genus2/jets.json').read_text())
    assert len(manifest) == len(rows) == 66
    assert {r['id'] for r in manifest} == {w['id'] for w in rows}
    assert all(records[w['id']] == tuple(map(Q, w['T'])) for w in rows)
    resolved = {r['id'] for r in manifest if r['result'] == 'excluded'}
    assert len(resolved) == 65 and 'S3457' not in resolved
    assert records['S3457'] == V
    assert records['S4133'] == tuple(map(Q,next(csv.reader((HERE/'S4133.csv').open()))[1].split()))
    add, mul = law()
    for name, n in [('S3457', 5), ('S3597', 3)]:
        T = BASE + tuple(add(mul(n,P),mul(j,S))[0]/1485 for j in range(3))
        assert tuple(sorted(T)) == records[name]
    print('Exact matches for all 66 labelled inputs and the two orbit identities')
    with contextlib.redirect_stdout(io.StringIO()) as capture:
        hits = census(source)
    lines = capture.getvalue().splitlines()
    assert lines[0] == 'regular fifth multiplicity [(0, 85), (1, 2191), (2, 1068), (3, 1044)]'
    print(*lines[:3], sep='\n')
    assert len(hits) == 733
    by_id = {lbl: T for T, group in hits.items() for lbl, orbit in group}
    assert len(by_id) == sum(map(len, hits.values())) == 1044
    assert sorted(resolved.intersection(by_id)) == TEN
    print('Excluded rows with three regular five-subsets', *TEN)
    index = {}
    for T, group in hits.items():
        index.update(orbit_ids(T, group, 11))
    actual = ''.join(f'{label},{n}\n' for label,n in sorted(index.items()))
    assert 'source,n\n' + actual == (SCRIPTS / 'indices.csv').read_text()
    assert len(index) == 739 and index['S3457'] == 5 and index['S3597'] == 3
    print('Odd multiples through 11', sorted(Counter(index.values()).items()), 'total', len(index))
    subprocess.run([sys.executable, str(SCRIPTS / 'census_rank.py'), str(source), '500'],
                   cwd=root, stdout=subprocess.DEVNULL, check=True)
    rr = root / 'rank-rows.csv'
    assert rr.read_text() == (SCRIPTS / 'rank-rows.csv').read_text()
    ranks = list(csv.DictReader(rr.open()))
    higher = {by_id[r['source']] for r in ranks}
    assert len(higher) == len(ranks) == 80
    assert sum(len(hits[T]) for T in higher) == 271
    print('Rank at least two for 80 anchor triples covering 271 sextuples. Remaining triples', len(hits)-len(higher))
    sys.stdout.flush()
    subprocess.run([sys.executable,str(HERE/'genus2/omissions.py'),str(source)],check=True)

if __name__ == '__main__':
    if len(sys.argv) != 2 or not __debug__:
        raise SystemExit(__doc__)
    raw = read_source(sys.argv[1])
    with tempfile.TemporaryDirectory() as tmp:
        run(Path(tmp), raw)
