#!/usr/bin/env python3
"""Check choices of root signs on exact rational points tending toward P."""
from sage.all import QQ, EllipticCurve, GF, polygen
i,j,k=1100,-2673,972
c=QQ(i)/j
E=EllipticCurve([0,601,0,-4469256,53460**2])
P=E(0,53460)
for p in (13,29,59,61,79):
    m=E.change_ring(GF(p))(P).order()
    for multiple in (-1,1):
        R=multiple*m*P
        T=2*R
        Q=T+P
        z=-R[0]/R[1]
        assert z.valuation(p)>0
        tangent=lambda e:R[1]+(3*R[0]**2+1202*R[0]-4469256)/(2*R[1])*(e-R[0])
        chord=lambda e:P[1]+(T[1]-P[1])/T[0]*e
        def root(e):
            assert (2*z**3*tangent(e)-1).valuation(p)>0
            assert (-2*z*chord(e)/e-1).valuation(p)>0
            r=chord(e)*(R[0]-e)/(-e*tangent(e))
            assert r*r==1-Q[0]/e and (r-1).valuation(p)>0
            return r
        u=root(i);v=-root(j);w=root(k)
        t=(v-1)/(u-1)
        assert t.valuation(p)<0
        assert Q[0]*(t**2-c)**2==4*i*t*(t-1)*(t-c)
        assert (w*(t**2-c))**2==(t**2-c)**2-4*QQ(i)/k*t*(t-1)*(t-c)
        print(p,1+2*multiple*m,z.valuation(p),t.valuation(p))
