"""Read the stored run reports. For proof replay, use replay.py."""
from pathlib import Path
from collections import Counter
import os,re
if not __debug__:raise SystemExit('Enable assertions')
os.chdir(Path(__file__).resolve().parent)
def report(i):
    text=Path('logs',i+'.log').read_text()
    m=re.fullmatch(r'PASS (\d+) pairs (\d+) bad (\d+) depth (\d+) time ([\d.]+)',text.splitlines()[-1])
    leaves,accepted,rejected,depth=map(int,m.groups()[:4])
    assert 0<depth<=55 and leaves>0 and accepted>0
    special=re.findall(r'^box (\d+)$',text,re.M)
    assert bool(special)==(i in ['77','78'])
    return leaves,accepted,rejected,depth,sum(map(int,special))
def total(names):
    rows=[report(i) for i in names]
    a,b,c,d,e=zip(*rows)
    print(names,'leaves',sum(a),'accepted',sum(b),'rejected',sum(c),'max depth',max(d),'corner',sum(e))
if __name__=='__main__':
    real=list(map(str,range(1,15)))
    boundary=['77','78']
    phase=['0plus','0minus']
    for group in [real,boundary,phase,real+boundary+phase]:total(group)
    clean=Path('logs/clean.log').read_text()
    ordinary=[s for s in clean.splitlines() if s.startswith('PASS ') and ' pairs ' in s]
    assert len(ordinary)==1 and ordinary[0].split(' time ')[0]==Path('logs/4.log').read_text().splitlines()[-1].split(' time ')[0]
    assert clean.endswith('PASS requested classes [4]\n')
    corner=[tuple(map(int,t)) for t in re.findall(r'^PASS (24|31) ([01]) ([01]) (\d+) (\d+)$',clean,re.M)]
    assert len(corner)==8 and sum(x[-1] for x in corner)==1376
    print('PASS stored totals and clean replay check')
