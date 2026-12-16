"""Uniform trace-neighbourhood via extra depolarization, rational constants only."""
from fractions import Fraction as F
if not __debug__:raise SystemExit('Enable assertions')
q0=F('0.22139222'); qA=F('0.22139222157712458061741315580171')
t=lambda q:1-4*q/3
s=t(qA)/t(q0); h=2*q0/3
assert 0<s<1
eta=2*h**5*(1-s*s)
assert eta>F('8.3e-13')
assert eta>4*F('2e-13')
print('PASS eta',float(eta),'radius 2e-13')
