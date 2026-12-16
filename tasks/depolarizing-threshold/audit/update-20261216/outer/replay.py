"""Verify the archive then reproduce the exact proofs and six-site checks offline."""
import hashlib,sys,os,subprocess,tempfile,shutil
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
if not __debug__:raise SystemExit('enable assertions, do not pass -O or -OO')
root=Path(__file__).resolve().parent
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
for key in ('PYTHONOPTIMIZE','PYTHONPATH'):env.pop(key,None)
def integrity():
    rows=(root/'SHA256SUMS').read_text().splitlines()
    for line in rows:
        digest,name=line.split('  ',1)
        if hashlib.sha256((root/name).read_bytes()).hexdigest()!=digest:
            raise ValueError('checksum mismatch '+name)
    print('SHA256 PASS',len(rows),flush=True)
def run(script,*args,base=root):
    path=base/script
    job=subprocess.run([sys.executable,'-Bu',path.name,*args],text=True,stdout=subprocess.PIPE,cwd=path.parent,env=env)
    if job.returncode:
        print(job.stdout,flush=True)
        job.check_returncode()
    if script in ('cover.py','gap.py'):
        assert job.stdout==(root/script.replace('.py','.log')).read_text(),script
    print(script,job.stdout.strip().splitlines()[-1],flush=True)
def main():
    allowed=('quick','exact','gap','six','all')
    if len(sys.argv)>2 or (len(sys.argv)==2 and sys.argv[1] not in allowed):raise SystemExit(' '.join(allowed))
    mode=sys.argv[1] if len(sys.argv)==2 else 'all'
    integrity()
    if mode!='six':
        for name in ['symbolic.py','audit.py','sharp/small.py','sharp/graph_check.py','sharp/sharp.py']:run(name)
    if mode=='all':
        with ThreadPoolExecutor(max_workers=2) as pool:
            list(pool.map(run,['cover.py','gap.py']))
    elif mode=='exact':run('cover.py')
    elif mode=='gap':run('gap.py')
    if mode in ('six','all'):
        # Keep the archive files immutable even if a diagnostic regenerates a table.
        with tempfile.TemporaryDirectory() as d:
            base=Path(d)
            shutil.copytree(root/'six',base/'six')
            run('six/replay.py','records',base=base)
    print('PASS requested mode',mode,flush=True)
if __name__=='__main__':main()
