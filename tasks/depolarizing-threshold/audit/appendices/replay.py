"""Fresh calculations for the C11 appendices. See README.md for platform assumptions."""
import itertools
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

if not __debug__:
    raise SystemExit("Run Python without optimization.")

base = Path(__file__).resolve().parent
env = dict(os.environ, OPENBLAS_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1',
           OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
py = [sys.executable, '-B', '-u']
steps = {
    'scalar': ('removal/scalar', ['scalar.py', 'identities.py', 'boundary.py']),
    'slope': ('removal/slope', ['sh build.sh', 'cross.py']),
    'endpoint': ('removal/endpoint', ['sh build.sh', 'cross.py', 'batch.py']),
    'previous': ('previous', ['replay.py']),
    'sparse': ('sparse', ['review.py', 'replay.py']),
    'paired': ('paired-six', ['hessian.py --export', 'direct.py', 'family.py',
                              'threshold.py', 'asymptotic.py', 'family_cross.py']),
    'families': ('families-six', ['stats.py', 'replay.py']),
}


def verify_cells(text):
    rows = re.findall(r'^([0-3]{3}) PASS (\d+) half (\d+) checks (\d+) depth (\d+) time [0-9.]+$', text, re.M)
    assert len(rows) == 64
    assert {r[0] for r in rows} == {''.join(s) for s in itertools.product('0123',repeat=3)}
    counts = [list(map(int, x[1:])) for x in rows]
    assert all(0 <= h <= a and c >= 60*a and g <= 47 for a,h,c,g in counts)
    a,h,c,g = zip(*counts)
    total = ' '.join(map(str,(sum(a),sum(h),sum(c),max(g))))
    assert text.strip().endswith('ALL 64 PASS. Leaves, half, tests, maxdepth: '+total)


def replay(step):
    name, commands = steps[step]
    with tempfile.TemporaryDirectory() as tmp:
        job = Path(tmp)/step
        shutil.copytree(base/name,job)
        for arg in commands:
            print('Running',step,arg,flush=True)
            cmd = ([] if arg.startswith('sh ') else py) + arg.split()
            result = subprocess.run(cmd, check=True, env=env, cwd=job, text=True,
                                    stdout=subprocess.PIPE if arg=='batch.py' else None)
            if arg == 'batch.py':
                print(result.stdout,flush=True)
                verify_cells(result.stdout)
    print('PASS',step,flush=True)


if __name__ == '__main__':
    assert (base/'previous/count.log').read_bytes() == (base/'sparse/prior-count.log').read_bytes()
    for step in sys.argv[1:] or steps:
        if step not in steps:
            raise SystemExit('Choose from '+', '.join(steps))
        replay(step)
