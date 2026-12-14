"""Produce local witnesses to bound ranks of quadratic twists with known divisors."""
from rebuild import curve,descent,small
import json,sys
from pathlib import Path
from fractions import Fraction as Q
def run(path,examples,outfile):
    src=json.loads(Path(path).read_text())
    obj=curve.CurveModel.from_sextuple(src['curve']['sextuple'])
    small.update(src['selmer']['support'])
    result=[]
    for k,U,rad in json.loads(Path(examples).read_text()):
        for d in rad:
            C=curve.CurveModel.from_sextic(obj.roots_e,lead=obj.sextic_lead_raw*d)
            assert not C.has_P0
            S=descent.compute_selmer(C,seed=1)
            assert S.complete
            assert S.dim>=5
            w=[[v.place, [str(a.w) for a in v.witnesses]] for v in S.local_certificates]
            print(k,d,S.dim,len(S.support),flush=True)
            result.append(dict(k=k,d=d,dim=S.dim,W=list(map(int,C.quintic_roots)),w=w))
            Path(outfile).write_text(json.dumps(result,indent=1)+'\n')
if __name__=='__main__': run(*sys.argv[1:])
