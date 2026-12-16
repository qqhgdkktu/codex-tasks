"""Replay in a fresh temporary directory. No previous .pyc or outside project modules."""
from pathlib import Path
import tempfile,sys,subprocess,shutil,os
assert __debug__
path=Path(__file__).resolve().parent
os.chdir(path)
with tempfile.TemporaryDirectory(dir=path) as d:
    for pattern in ('*.py','*.npz'):
        for src in path.glob(pattern):shutil.copyfile(src,Path(d)/src.name)
    files=sys.argv[1:] or ['rank_check.py','disk.py','fixed.py','shell_check.py','wide_check.py']
    for name in files:
        print('REPLAY',name,flush=True)
        subprocess.run([sys.executable,'-B',name],cwd=d,check=True)
    print('PASS',files)
