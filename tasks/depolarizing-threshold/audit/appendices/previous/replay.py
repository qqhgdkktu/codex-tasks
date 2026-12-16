"""Fresh replay in a disposable location, using the active Python environment."""
from pathlib import Path
import tempfile,sys,os,subprocess,shutil
if not __debug__:raise SystemExit("Use Python without -O")
base=Path(__file__).resolve().parent
env=dict(os.environ,OPENBLAS_NUM_THREADS="1",VECLIB_MAXIMUM_THREADS="1",OMP_NUM_THREADS="1")
def run(path,cmd):
    print(path.name,*cmd,flush=True)
    subprocess.run(cmd,check=True,cwd=path,env=env)
with tempfile.TemporaryDirectory() as d:
    p=Path(d)/'w5'
    shutil.copytree(base/'w5',p,ignore=shutil.ignore_patterns('*.log','*.so'))
    run(p,['clang++','-O3','-std=c++17','-dynamiclib','gram.cpp','-o','gram.so'])
    for s in ('corner.py','cover.py','cross.py'):run(p,[sys.executable,'-B','-u',s])
for s in ('verify.py','count.py'):run(base,[sys.executable,'-B','-u',s])
print('All checks completed')
