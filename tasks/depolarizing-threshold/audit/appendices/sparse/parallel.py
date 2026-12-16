"""Optional sharded version of replay.py with the same compiler flags and covers."""
import concurrent.futures
import os
from pathlib import Path
import shutil
import subprocess as sp
import sys
import tempfile

from replay import flags, reps

if not __debug__:
    raise SystemExit("Enable assertions")
os.chdir(Path(__file__).resolve().parent)
for key in ('OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'

def calculate(directory, job):
    name, prog, args = job
    cmd = ['./'+prog, *map(str,args)]
    out = sp.run(cmd, check=True, text=True, cwd=directory, stdout=sp.PIPE).stdout
    summary = out.splitlines()[-1]
    assert summary.startswith('PASS ') and ' pairs ' in summary
    print(name,summary,flush=True)
    return name

if __name__ == '__main__':
    jobs = int(os.getenv('C11_JOBS','2'))
    assert 1 <= jobs <= 16
    sp.run([sys.executable,'-B','review.py'],check=True)
    todo = [('0plus','phasecover',(-1,1)), ('0minus','phasecover',(-1,-1))]
    for i,words in reps.items():
        if i==0:continue
        tool='critical' if i in (77,78) else 'cover' if i in (1,5) else 'sorted'
        todo.append((str(i),tool,words))
    assert len(set(t[0] for t in todo))==len(todo)==18
    with tempfile.TemporaryDirectory() as tmp:
        for f in Path('.').glob('*.cpp'):shutil.copy(f,tmp)
        for prog in ['phasecover','cover','critical','sorted']:
            sp.run([*flags,prog+'.cpp','-o',prog],check=True,cwd=tmp)
        with concurrent.futures.ThreadPoolExecutor(jobs) as pool:
            results = [pool.submit(calculate,tmp,job) for job in todo]
            # replay.py also checks the orbit partition, roundoff, and corner calculations.
            sp.run([sys.executable,'-B','replay.py','4'],check=True)
            assert [r.result() for r in results]==[j[0] for j in todo]
    print('All 18 signed covers PASS',flush=True)
