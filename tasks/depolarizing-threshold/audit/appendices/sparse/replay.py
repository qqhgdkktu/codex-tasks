from pathlib import Path
import os,subprocess as sp,sys,tempfile,shutil
from itertools import permutations,combinations
import ast,re
flags=['clang++','-std=c++17','-O3','-ffp-contract=off','-fno-math-errno','-framework','Accelerate']
reps={i+1:(0,1,2,m,j+24) for i,(m,j) in enumerate([(4,0),(4,1),(4,3),(4,7),(5,0),(5,2),(5,3),(5,6),(7,0),(7,1),(7,3),(7,4),(7,5),(7,7)])}
reps.update({0:(0,1,2,3,28),77:(0,3,5,6,24),78:(0,3,5,6,31)})
def counts():
    out=set()
    for i,S in reps.items():
        orb=set()
        for P in permutations([1,2,4,8,16]):
            image=[sum(P[k] for k in range(5) if a>>k&1) for a in S]
            assert len(set(image))==5 and len(set(a>>3 for a in S))==2
            for b in range(32):orb.add(tuple(sorted(a^b for a in image)))
        assert out.isdisjoint(orb)
        out|=orb
        print(i,S,len(orb))
    assert len(out)==18880
    universe=set(combinations(range(32),5))
    old={s for s in universe if any(len({v&b for v in s})==1 for b in (1,2,4,8,16))}
    assert len(old)==41440
    table=Path("prior-count.log").read_text().splitlines()[:104]
    for i,line in enumerate(table):
        match=re.fullmatch(r"(\d+) (\w+) (\(.*\)) (\d+)",line)
        index,kind,words,count=match.groups()
        assert i==int(index) and (kind=="remaining")== (i in reps)
        S=ast.literal_eval(words)
        orb=set()
        for P in permutations([1,2,4,8,16]):
            image=[sum(P[k] for k in range(5) if a>>k&1) for a in S]
            for b in range(32):orb.add(tuple(sorted(a^b for a in image)))
        assert len(orb)==int(count)
        if i in reps:assert orb.issubset(out)
        else:
            assert old.isdisjoint(orb)
            old|=orb
    assert len(old)==182496 and len(universe)==201376
    assert old.isdisjoint(out) and old|out==universe
    print('orbits only, before matrix checks',len(out),'including prior',182496+len(out),flush=True)
def main():
    if not __debug__:raise RuntimeError('No -O')
    for key in ['VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS']:os.environ[key]='1'
    os.chdir(Path(__file__).resolve().parent)
    args=list(map(int,sys.argv[1:]))
    counts()
    with tempfile.TemporaryDirectory(dir='.') as temp:
        for f in [*Path('.').glob('*.py'),*Path('.').glob('*.cpp')]:shutil.copy(f,temp)
        def run(*cmd):sp.run(cmd,cwd=temp,check=True)
        for tool in ['structure.py','rounding.py','consequences.py','cross.py']:run(sys.executable,'-B',tool)
        run('clang++','-std=c++17','-O3','-dynamiclib','gram.cpp','-o','gram.so')
        run(sys.executable,'-B','corner.py')
        progs=set()
        for i in (args or reps):
            if i==0:
                run(*flags,'phasecover.cpp','-o','phasecover')
                for sign in ['1','-1']:run('./phasecover','-1',sign)
                continue
            prog='critical' if i in (77,78) else 'cover' if i in (1,5) else 'sorted'
            if prog not in progs:run(*flags,prog+'.cpp','-o',prog);progs.add(prog)
            print('class',i,flush=True)
            run('./'+prog,*map(str,reps[i]))
    print('PASS requested classes',list(args or reps))
if __name__=='__main__':main()
