"""Data input and exact checks. Only the two named CSV members are read."""
import csv
from fractions import Fraction as Q
import hashlib
from itertools import combinations as pairs_of
from math import isqrt
from pathlib import Path
import subprocess
import sys
import json
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
DEFAULT = ROOT / 'build' / 'general-20261213' / 'literature'
DATA = {
 'bank':(155,1,'as_canonical.csv','042b247765b5ac8fcd700e229efe419acd5bd25630eec10cb53f4dc3c9451adc'),
 'census':(191,2,'sextuples.csv','d10995b7a9c7158d4530970ab25bce1da10957dc8c75fff2da132891b2ac6496'),
}

def require(condition, label):
    if not condition: raise ValueError(label)

def obtain(folder=DEFAULT):
    folder.mkdir(parents=True,exist_ok=True)
    for name,(number,version,inner,sha) in DATA.items():
        dest=folder/(name+'.zip')
        if not dest.exists():
            url=f'https://rstation.ai/api/v1/papers/diophantine_septuple_{number}/versions/{version}/supplement'
            subprocess.run(['curl','-q','-fsSL','--max-time','60',url,'-o',str(dest)],check=True)
        with ZipFile(dest) as z:
            require(z.getinfo(inner).file_size<2_000_000,inner)
            content=z.read(inner)
            require(hashlib.sha256(content).hexdigest()==sha,inner)
        out=folder/(name+'.csv')
        if out.exists():require(out.read_bytes()==content,out)
        else:out.write_bytes(content)

def root(z):
    if z<0:return None
    n,d=z.numerator,z.denominator
    w=isqrt(n*d)
    return Q(w,d) if w*w==n*d else None

def edges(xs):
    return [(u,v) for u,v in pairs_of(xs,2) if root(1+u*v) is None]

def canonical(xs):
    return min(tuple(sorted(xs)),tuple(sorted(-x for x in xs)))

def fixture(name):
    return tuple(map(Q,json.loads((ROOT/'examples'/(name+'.json')).read_text())))

def local():
    lines=(ROOT/'height/census-5000.txt').read_text().splitlines()
    out=[tuple(map(Q,l.split()[2:])) for l in lines if l.startswith('tuple 6 ')]
    require(len(out)==len(set(out))==72,'previous census')
    return out

def rows(name,folder=DEFAULT):
    f=folder/(name+'.csv')
    require(hashlib.sha256(f.read_bytes()).hexdigest()==DATA[name][-1],f)
    with f.open(newline='') as fp:
        yield from csv.DictReader(fp)

def load(folder=DEFAULT):
    xs={}
    seen=set()
    def add(t,i):
        require(len(t)==len(set(t))==6 and 0 not in t and not edges(t),i)
        xs.setdefault(canonical(t),[]).append(i)
    for row in rows('census',folder):
        t=tuple(map(Q,row['entries'].split()))
        add(t,row['id'])
    require(len(xs)==4388,'census size')
    near=[]
    for row in rows('bank',folder):
        t=tuple(map(Q,row['entries_sorted'].split()))
        i=row['id']
        bad=edges(t)
        require(len(t)==len(set(t))==7 and 0 not in t and len(bad)==1,i)
        require(canonical(t) not in seen,i)
        seen.add(canonical(t))
        x,y=bad[0]
        require(tuple(map(int,row['failing_pair_1based'].strip('()').split(',')))==(1+t.index(x),1+t.index(y)),i)
        a=tuple(z for z in t if z not in bad[0])
        near.append((i,a,x,y))
        add(a+(x,),i+'x')
        add(a+(y,),i+'y')
    require(len(near)==92,'bank size')
    for i,t in enumerate(local()):add(t,'H'+str(i))
    add(fixture('antipodal-six'),'A75')
    return xs,near

if __name__=='__main__':
    folder=Path(sys.argv[1]) if len(sys.argv)>1 else DEFAULT
    obtain(folder)
    xs,near=load(folder)
    print('verified',len(xs),'distinct sextuples up to global sign and',len(near),'almost septuples')
