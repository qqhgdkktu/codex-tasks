"""Exact coefficient test for the two cyclic cross-ratio patterns over Q."""
from itertools import combinations
def trim(a):
    while a and not a[-1]:a.pop()
    return a
def sub(a,b):
    return trim([(a[i] if i<len(a) else 0)-(b[i] if i<len(b) else 0)
                   for i in range(max(len(a),len(b)))])
def mul(a,b):
    r=[0]*(len(a)+len(b))
    for i,x in enumerate(a):
        for j,y in enumerate(b):r[i+j]+=x*y
    return trim(r)
def run(s):
    v=[[0]*i+[s**i] for i in range(7)]
    if s==1:A=[[]]+v
    else:A=[v[5],v[3],v[1],[],v[0],v[2],v[4],v[6]]
    rows=[]
    for i in range(8):
        a,b,c,d=(A+A)[i:i+4]
        rows.append((mul(sub(c,a),sub(d,b)),mul(sub(b,a),sub(d,c))))
    eq=[]
    for i,j in combinations(range(8),2):
        a,b=rows[i];c,d=rows[j]
        f=sub(mul(a,d),mul(c,b))
        if not f:eq.append((i,j))
        else:
            while not f[0]:f=f[1:]
            if abs(f[0])!=1 or abs(f[-1])!=1:raise ArithmeticError((i,j,f))
    if eq!=(list(combinations(range(1,5),2)) if s==1 else [(0,3)]):raise ArithmeticError(eq)
    print('sign',s,'identical pairs',eq,'other polynomials have extreme coefficients +/-1')
if __name__=='__main__':run(1);run(-1)
