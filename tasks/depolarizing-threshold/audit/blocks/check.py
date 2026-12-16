"""Verify the C11 four- and five-use proofs and the finite six-use checks offline."""
import hashlib,sys,subprocess,os,json,re,concurrent.futures as cf
from fractions import Fraction as F
from pathlib import Path
if not __debug__:raise SystemExit('Run Python without -O or -OO')
root=Path(__file__).resolve().parent
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
def run(folder,*cmd,quiet=False):
    print(folder,*cmd[:3],flush=True)
    s=subprocess.run([sys.executable,'-B','-u',*cmd],cwd=root/folder,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    if s.returncode or not quiet:print(s.stdout,end='',flush=True)
    s.check_returncode()
    return s.stdout
def sha(folder):
    for line in (folder/'SHA256SUMS').read_text().splitlines():
        h,f=line.split('  ',1)
        assert hashlib.sha256((folder/f).read_bytes()).hexdigest()==h,f
def check():
    sha(root/'endpoint')
    rec=root/'records'
    assert sorted(x.split()[1] for p in rec.glob('cycle-*.log') for x in p.read_text().splitlines() if x.startswith('PASS '))==sorted(p.stem for p in (root/'cyclic').glob('*.npz'))
    run('cyclic','coverage.py')
    for test in ('five','six','previous-six'):run(test,'every.py','logs')
    p=json.loads((root/'contact/upper.json').read_text())
    assert p['sector']==4 and F(p['q'])==F('0.221702') and F(p['floor'])==0
    assert [F(v)*10**13 for v in p['line']]==[328920547,-49080773,-954032690,-171399803,-70155244,-74437846]
    assert 2*(2*F('.22139222')/3)**5>F('.000015')
    for key,tag,floor,line in [('rot2',2,15,(1200,0,0)),('edge',3,0,(-120,310,240)),('edge4',3,0,(-176,230,314))]:
        p=json.loads((root/'phase'/(key+'.json')).read_text())
        assert (F(p['q']),p['sector'],10**6*F(p['floor']),tuple(10**6*F(v) for v in p['line']))==(F('.22139222'),tag,floor,line)
    def digest(s):return re.search('P exact SHA256 ([a-f0-9]{64})',s).group(1)
    assert digest((rec/'upper.log').read_text())==digest((rec/'other.log').read_text())
    print('Inputs, stated targets and recorded hashes agree.',flush=True)
def four():
    run('endpoint','check.py')
    run('.','swap_rank.py','endpoint')
def five():
    s=run('contact','verify.py','upper.json')
    t=run('contact','alternate.py','upper.json')
    assert re.search(r'P exact SHA256 [a-f0-9]{64}',s).group(0) in t
def tube():
    for cmd in [('orbit.py',),('line.py',),('constants.py',),('strong.py','.00052','.002','.002'),('cross.py',)]:
        run('radius',*cmd)
def phase():
    for name in ['rot2','edge','edge4']:run('phase','verify.py',name+'.json')
    for x in ['reduction','five','diagnostics','dense','paths']:run('five',x+'.py')
def prior():
    run('previous-six','refcheck.py')
    run('previous-six','fixed.py')
def cyclic():
    codes=sorted(f.stem for f in (root/'cyclic').glob('*.npz'))
    def part(i):
        s=run('cyclic','check.py',*codes[i::jobs],quiet=True)
        assert [x.split()[1] for x in s.splitlines() if x.startswith('PASS ')]==codes[i::jobs]
    with cf.ThreadPoolExecutor(jobs) as pool:list(pool.map(part,range(jobs)))
    print('97 cyclic certificates PASS',flush=True)
def inputs(test):
    def part(i):
        s=run(test,'every.py',str(i),str(jobs),quiet=True)
        return [v.split()[1:3] for v in s.splitlines() if v.startswith('PASS ')]
    with cf.ThreadPoolExecutor(jobs) as pool:
        result=sorted(v for group in pool.map(part,range(jobs)) for v in group)
    expected=sorted(v.split()[1:3] for p in (root/test).glob('all-*.log') for v in p.read_text().splitlines() if v.startswith('PASS '))
    assert result==expected
    print(test,len(result),'stored inputs, fresh interval checks PASS',flush=True)
if __name__=='__main__':
    jobs=int(os.getenv('C11_JOBS','1'))
    assert 1<=jobs<=32
    check()
    steps={'four':four,'upper':five,'tube':tube,'phase':phase,'cyclic':cyclic,'previous':prior,'samplesOld':lambda:inputs('previous-six'),
           'six':lambda:run('six','fixed.py'),'samples5':lambda:inputs('five'),'samples6':lambda:inputs('six')}
    args=sys.argv[1:] or list(steps)
    for name in args:
        if name=='records':continue
        if name not in steps:raise SystemExit('Use records or any of '+', '.join(steps))
        steps[name]()
        print('PASS',name,flush=True)
    print('Requested checks passed.',flush=True)
