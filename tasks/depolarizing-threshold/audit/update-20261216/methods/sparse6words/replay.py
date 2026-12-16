"""Run from this directory. Certificates are ALWAYS checked, not inferred from filenames."""
from verify import check
from census import census
from pathlib import Path
import runpy,sys
if not __debug__:raise SystemExit('Enable assertions')
core={334,361,417,418,419,420,421}
if sys.argv[1:]==["core"]:cases=core
elif not sys.argv[1:]:cases={int(p.stem[1:]) for p in Path("sol").glob("c*.npz")}
else:raise SystemExit('Expected no argument or core')
assert core <= cases
runpy.run_path('same_examples.py',run_name='__main__')
for i in sorted(cases,reverse=True):
    check(i)
    try:check(i,True)
    except AssertionError:pass
    else:raise ArithmeticError('Mutation accepted')
print('Rejected negative diagonal controls',len(cases),flush=True)
rest=census(cases)
assert all(s<39 for i,s,k in rest)
if not sys.argv[1:]:
    assert all(s<38 and k<=8 for i,s,k in rest)
    assert len(cases)==79
print('Largest remaining upper bounds on rank sum and number of full pairs:',max(s for i,s,k in rest),max(k for i,s,k in rest))
print('PASS',len(cases),'exact integer certificates')
