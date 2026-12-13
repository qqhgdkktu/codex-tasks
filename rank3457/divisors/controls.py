"""Additional positive controls for the modular and progression sieves."""
from divisors import *

def inverse_rows(U,B):
    den=det(B)
    return tuple(Q(dot(U,cross(B[(j+1)%3],B[(j+2)%3])),den)for j in range(3))

def run():
    rows=json.load(open(Path(__file__).with_name('examples.json')))
    for mask,W,_ in rows:
        U=W if dot(W,forms[-1])>0 else tuple(-t for t in W)
        cells=[]
        for B,h,tag in enumerate_cells(mask):
            if not all(sq(Q(dot(f,U),q))for f,q in zip(forms,h)):continue
            H=max(map(abs,U))
            loc=limits(B,H)
            B=[B[j]for b,j in loc]
            t=inverse_rows(U,B)
            if not all(z.denominator==1 for z in t):continue
            assert tuple(dot(v,t)for v in zip(*B))==tuple(U)
            assert all(abs(q)<=b for q,(b,j)in zip(t,loc))
            Z=[[dot(f,v)//q for v in B]for f,q in zip(forms,h)]
            r=[max(abs(int(z)),4)for z in t]
            if max(r)<100:
                # The fast CRT path is normally used on much larger boxes.
                # Here its survivors must contain a precomputed known support.
                assert t in set(fast_candidates(B,Z,r,Counter()))
                assert t in set(candidates(B,Z,[max(q,20)for q in r],Counter()))
            else:raise AssertionError(r)
            cells.append(tag)
        assert len(cells)==1
        print('control',mask,cells[0])
    print('all 13 supports passed the two modular sieves')
if __name__=='__main__':run()
