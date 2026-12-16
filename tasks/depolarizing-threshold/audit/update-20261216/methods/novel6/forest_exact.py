"""Exact fixed-input thresholds for both forest rays by rational block solves.
No approximate eigensolver, interval code, search data or numerical solution is used.
"""
from fractions import Fraction
from itertools import product
from flint import fmpz_mat as Z,fmpq_mat as R,fmpq
import sys,time
if not __debug__:raise SystemExit('enable assertions')
def code(i):
    return sum((((i>>b)^(i>>(b+1)))&1)<<(b//2) for b in (0,2,4))
classes=[[i for i in range(64) if code(i)==l] for l in range(8)]
assert all(len(p)==8 for p in classes)
def source(i,s):
    return 1 if i in (0,3,12,48) else s if i==63 else 0
def check(s,level,positive):
    st=time.time()
    x=[source(i,s) for i in range(64)]
    p=Fraction(level)
    u=p.numerator;v=3*p.denominator;den=v**6
    # Images of matrix units under den * Phi (integer entries).
    def image(a,b):
        terms=[(a,b,1)]
        for t in (1,2,4,8,16,32):
            if (a^b)&t:
                terms=[(i,j,(v-4*u)*c) for i,j,c in terms]
            else:
                terms=[(i,j,(v-2*u)*c) for i,j,c in terms]+[(i^t,j^t,2*u*c) for i,j,c in terms]
        return terms
    C=[{} for _ in x]
    r=[[0]*64 for _ in x]
    for k in range(64):
        for l in range(64):
            if not x[l]:continue
            for i,j,c in image(k,l):
                assert code(i)^code(j)==code(k)
                C[k][i,j]=C[k].get((i,j),0)+x[l]*c
                r[i][j]+=x[k]*x[l]*c
    assert r==list(map(list,zip(*r))) and sum(r[i][i] for i in range(64))==den*5
    assert all(not r[i][j] or code(i)==code(j) for i in range(64) for j in range(64))
    bad=[];solves=0
    for b,K in enumerate(classes):
        F=R(8,8)
        for t,I in enumerate(classes):
            J=classes[t^b]
            ix=list(product(I,J))
            B=Z([[C[k].get((i,j),0) for k in K] for i,j in ix])
            if B.is_zero():continue
            A=Z([[r[i][m]*(j==n)+r[n][j]*(i==m) for m,n in ix] for i,j in ix])
            Y=A.solve(B)
            assert R(A)*Y==R(B)
            F+=R(B).transpose()*Y
            solves+=1
        H=R([[(5*(i==j)+x[i]*x[j])*den for j in K] for i in K])-10*F
        assert H==H.transpose()
        for d in range(1,9):
            V=R([[H[a,c] for c in range(d)] for a in range(d)])
            det=V.det()
            if det<0:
                bad.append((b,d));break
            if positive:assert det>0,(b,d)
    assert bool(bad)==(not positive)
    print('sign',s,'q',level,'positive' if positive else 'violation','negative minors',bad,'solves',solves,'seconds',round(time.time()-st,3),flush=True)
if __name__=='__main__':
    for s,lo,hi in [(1,'.21605183948','.21605183949'),(-1,'.21651174722','.21651174723')]:
        check(s,lo,False)
        check(s,hi,True)
    print('RATIONAL FOREST PASS')
