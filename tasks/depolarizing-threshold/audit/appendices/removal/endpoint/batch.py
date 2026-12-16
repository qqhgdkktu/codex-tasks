import os,itertools,time,subprocess,re,sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
os.environ['VECLIB_MAXIMUM_THREADS']='1'
root=Path('jobs');root.mkdir(exist_ok=True)
tasks=[''.join(p) for p in itertools.product('0123',repeat=3)]
# near the xy plane first
def height(label):
    a,b,c=0.,0.,1.
    for j in map(int,label):
        t=a,b,c
        x,y,z=t[j%3],t[(j+1)%3],t[(j+2)%3]
        a,b,c=(x if j!=3 else (y+z)*.5),.5*(x+y),.5*(x+z)
    return (a+b+c)/3
def parse(x,h):
    m=re.fullmatch(h+r' PASS (\d+) half (\d+) checks (\d+) depth (\d+) time [0-9.]+',x.strip())
    if not m:raise ValueError((h,x[:300]))
    return tuple(map(int,m.groups()))
def run(h):
    out=root/(h+'.log')
    if not out.exists() or 'PASS' not in out.read_text():
        with (root/(h+'.txt')).open('w') as err:
            x=subprocess.check_output(['./cover',h],stderr=err,text=True)
        parse(x,h);out.write_text(x)
    print(out.read_text().strip(),flush=True)
    return parse(out.read_text(),h)
if __name__=='__main__':
    with ThreadPoolExecutor(max_workers=5) as pool:
        r=list(pool.map(run,sorted(tasks,key=height)))
    print('ALL 64 PASS. Leaves, half, tests, maxdepth:',*(sum(v) for v in zip(*r[:]) if False),sum(x[0] for x in r),sum(x[1] for x in r),sum(x[2] for x in r),max(x[3] for x in r))
