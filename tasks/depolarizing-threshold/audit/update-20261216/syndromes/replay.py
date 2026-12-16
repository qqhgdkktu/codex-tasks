"""Replay the syndrome checks with the pinned Python dependencies, no network."""
from pathlib import Path
import hashlib,os,subprocess,sys
if not __debug__: raise SystemExit('enable assertions')
root=Path(__file__).resolve().parent
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
for key in ['PYTHONOPTIMIZE','PYTHONPATH']:env.pop(key,None)
for row in (root/'SHA256SUMS').read_text().splitlines():
    digest,name=row.split('  ',1)
    if hashlib.sha256((root/name).read_bytes()).hexdigest()!=digest:raise ValueError(name)
print('Integrity PASS',flush=True)
for mod in ('example','allcodes','check_graph','logical','orient','outer','escape','sample'):
    p=subprocess.run([sys.executable,'-Bu',mod+'.py'],cwd=root,text=True,stdout=subprocess.PIPE,env=env)
    p.check_returncode()
    if mod=='allcodes':
        assert p.stdout==(root/'exact.log').read_text()
        print('\n'.join(p.stdout.splitlines()[-9:]),flush=True)
    elif mod=='escape':
        assert p.stdout==(root/'escape.log').read_text()
        print(p.stdout.strip(),flush=True)
    elif mod=='sample':
        rows=p.stdout.splitlines()
        assert len(rows)==8
        six=[row for row in rows if 'n 6 inputs 11466 external blocks 355446' in row]
        assert len(six)==2 and 'above tolerance 306 ' in six[0] and 'above tolerance 0 ' in six[1]
        print('\n'.join(six),flush=True)
    else:print(p.stdout.splitlines()[-1],flush=True)
print('ALL SYNDROME TESTS PASS')
