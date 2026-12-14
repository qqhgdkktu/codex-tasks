"""Small, independent Kraus sums for both direct and polynomial offset paths."""
from unittest import TestCase,skipUnless
from contextlib import redirect_stdout
from io import StringIO
from math import comb
from importlib.util import find_spec

if find_spec('flint'):
    from flint import arb as A, ctx
    from audit.spectrum import compute, low_rank

@skipUnless(find_spec('flint'), 'requires python-flint')
class DirectChecks(TestCase):
    def reference(self,t,N,D):
        T=2*t*t/(1+t)
        G=(1+t)/(2*t)
        env=[(-A((j-2)**2)/(4*A('1.52')**2)).exp() for j in range(N)]
        for i,p in enumerate([A('.525'),A('.475')]):
            scale=(p/sum(v**2 for v in env[i::3])).sqrt()
            env[i::3]=[v*scale for v in env[i::3]]
        def elt(i,j,k,l):
            total=A(0)
            for x in range(i,N,3):
                y=x+l-j
                if not 0<=y<N or y%3!=k:
                    continue
                for b in range(min(x,y)+1):
                    u,v=x-b,y-b
                    c=j-u
                    if c<0:
                        continue
                    L=comb(x,b)*comb(y,b)*T**(u+v)*(1-T)**(2*b)
                    B=comb(j,c)*comb(l,c)*(G-1)**(2*c)/G**(j+l+2)
                    total+=env[x]*env[y]*(L*B).sqrt()
            return total
        for c in range(3):
            J=list(range(c,D,3))
            K=[(i,j) for i in range(2) for j in range((c+i)%3,D,3)]
            yield [[elt(0,j,0,l)+elt(1,j,1,l) for l in J] for j in J]
            yield [[elt(i,j,k,l) for k,l in K] for i,j in K]

    def test_elements(self):
        ctx.prec=220
        t=A(363)/500
        for N,D in ((8,11),(12,7),(8,8)):
            ref=list(self.reference(t,N,D))
            for poly in (False,True):
                seen=[]
                def inspect(M,cut):
                    expected=ref[len(seen)]
                    seen.append(True)
                    self.assertEqual(M.nrows(),len(expected))
                    for i,row in enumerate(expected):
                        for j,num in enumerate(row):
                            self.assertTrue(M[i,j].overlaps(num))
                            self.assertTrue(M[i,j].rad()<A('1e-50'))
                    if len(seen)==6:
                        raise StopIteration
                    return []
                with self.assertRaises(StopIteration), redirect_stdout(StringIO()):
                    compute(t,A(2),A('1.52'),A('.525'),N,D,A('1e-45'),inspect,poly)
                self.assertEqual(len(seen),6)

    def test_binomial_shifts(self):
        from audit.shift import blocks
        ctx.prec=220
        t=A(363)/500
        for N,D in ((8,11),(12,7),(8,8)):
            actual=blocks(t,2,A('1.52')/A(2).sqrt(),A('.525'),N,D)
            for M,ref in zip(actual,self.reference(t,N,D),strict=True):
                self.assertEqual(M.nrows(),len(ref))
                for i,row in enumerate(ref):
                    for j,e in enumerate(row):
                        self.assertTrue(M[i,j].overlaps(e))
                        self.assertTrue(M[i,j].rad()<A('1e-50'))

    def test_ritz_lower_list(self):
        from flint import arb_mat
        ctx.prec=220
        M=arb_mat([[A('0.4'),A('0.15'),0],[A('0.15'),A('0.4'),0],[0,0,A('0.2')]])
        with redirect_stdout(StringIO()):
            vals=sorted(low_rank(M,A('1e-40')))
        self.assertEqual(len(vals),3)
        for v,s in zip(vals,['0.2','0.25','0.55']):
            self.assertTrue(v <= A(s).upper())
            self.assertTrue(A(s)-v < A('1e-35'))
