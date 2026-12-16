"""Small rational checks for the two analytic exclusions, without floating point."""
from fractions import Fraction as F
if not __debug__: raise SystemExit("Assertions required")
q0=F("0.22139222157712458061741315580171")
q1=q0+F(1,10**32)
h0=2*q0/3
l0=1-2*h0
l1=1-4*q1/3
assert F(7,10)<l1<l0<F(705,1000)
assert ((1-h0)/h0)**5<81**2
# (sqrt(.501)-sqrt(.499))^2/2 > 10^(-6)
assert F(501,1000)*F(499,1000)<(F(1,2)-F(1,10**6))**2
assert 81*F(1,81000)==F(1,1000)
assert (1+l1)*(F(102,100)-l0*F(144,100))>F(8,1000)
print("Radius 1/81000, dominant-axis coefficient >0.008 PASS")
