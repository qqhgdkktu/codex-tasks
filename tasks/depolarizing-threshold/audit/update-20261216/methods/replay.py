"""Recheck the C11 calculations. Run with CPython 3.12 and assertions on."""
from fractions import Fraction as F
import hashlib, json, os, re, subprocess, sys
from pathlib import Path
if not __debug__: raise SystemExit("Enable assertions (no -O)")
ROOT = Path(__file__).resolve().parent
env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
           VECLIB_MAXIMUM_THREADS="1", OMP_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
for key in ('PYTHONOPTIMIZE','PYTHONPATH'): env.pop(key,None)
def job(folder, name, *args):
    print('\n###',folder,name,*args,flush=True)
    p = subprocess.run([sys.executable,'-Bu',name+'.py',*args],cwd=ROOT/folder,env=env,
                       stdout=subprocess.PIPE, text=True)
    print(p.stdout,flush=True)
    p.check_returncode()
    return p.stdout
def upper():
    proposal=json.loads((ROOT/'upper/certificate.json').read_text())
    target=json.loads((ROOT/'upper/expected.json').read_text())
    assert proposal['sector']==4 and F(proposal['floor'])==0 and F(proposal['q'])==F(target['q'])
    assert proposal['den']==2**120
    line=list(map(F,proposal['line']))
    assert len(line)==6 and min(line[2:])>-1 and [v*10**13 for v in line]==target['coefficients']
    a=job('upper','verify','certificate.json')
    b=job('upper','alternate','certificate.json')
    assert 'PASS '+str(F(target['q']))+' blocks 84 pieces 224 max 558 ' in a
    assert b.count('integer tensor power, two orderings PASS 175590')==6
    assert 'indefinite tests rejected' in b
    for s in (a,b): assert re.findall('P exact SHA256 ([0-9a-f]{64})',s)==[target['digest']]
    print('Matching residuals and full positivity PASS',target['q'])
def phases():
    job('matched','moments')
    a=job('matched','direct')
    b=job('matched','rays')
    for s,lo,hi in [(1,'0.21610953109','0.21610953111'),(-1,'0.21690460536','0.21690460538')]:
        assert f'integer 5 {s} {lo} violation' in a and f'integer 5 {s} {hi} positive' in a
        assert 'negative '+lo in b and 'positive '+hi in b
    for n in ('5','6'): job('matched','order_check',n)
def saddle():
    for k in ('verify','margins','compare','crosscheck'): job('condition5',k)
    job('.','saddletest')
def sparse():
    assert 'PASS 79 exact integer certificates' in job('sparse6words','replay')
    job('sparse6words','radius')
def six():
    for k in ('forest_exact','cubic','arithmetic','phases_exact','forest_check','cases','compare','review','recover'):
        job('novel6',k)
def hashes():
    for s in (ROOT/'SHA256SUMS').read_text().splitlines():
        digest,path=s.split('  ',1)
        if hashlib.sha256((ROOT/path).read_bytes()).hexdigest()!=digest: raise ValueError(path)
    print('File integrity PASS')
groups=dict(hashes=hashes,upper=upper,pairs=lambda:job(".","pairs"),triples=lambda:job(".","triples"),phases=phases,saddle=saddle,sparse=sparse,six=six)
if __name__=='__main__':
    for name in sys.argv[1:] or groups:
        groups[name]()
        print('COMPLETED',name,flush=True)
    print('PASS requested groups',flush=True)
