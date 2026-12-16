"""Regenerate the optional proposal in a temporary directory. Acceptance always uses verify.py."""
from pathlib import Path
import tempfile,subprocess,sys,os,shutil
if not __debug__:raise SystemExit("Enable assertions")
base=Path(__file__).resolve().parent
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
if __name__=='__main__':
    if sys.argv[1:]==['--worker']:
        from contact import Trial
        from pack import pack
        Trial().run(.221702,2200,3e-9,1.80,'upper','upperinit',6)
        pack('upper','upper')
    else:
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            for x in base.iterdir():
                if x.suffix in ('.py','.cpp','.npz'):shutil.copy(x,root)
            def run(*cmd):subprocess.run([sys.executable,'-B',*cmd],cwd=root,env=env,check=True)
            run('build5.py')
            run('gamma.py')
            run('rebuild.py','--worker')
            same=(root/'upper.json').read_bytes()==(base.parent/'contact'/'upper.json').read_bytes()
            print('same proposal',same,flush=True)
            run(str(base.parent/'contact'/'verify.py'),'upper.json')
