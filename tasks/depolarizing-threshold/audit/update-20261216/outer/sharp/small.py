"""A short exact witness that exceeds 0.22003, in the original graph basis."""
from graph_check import verify,Q
if not __debug__:raise SystemExit('enable assertions')
q=Q(22003,100000)
det,a,d,r,t=verify(q,(3,0),(0,1))
lo=(49*a+28*t+4*d)/53-Q(1,2)
hi=(49*a-28*t+4*d)/53-Q(1,2)
assert r==0 and a<Q(1,2) and d<Q(1,2) and det<0
assert Q(47539,10**10)<lo<Q(47540,10**10) and hi<0
print("Small witness gap",lo,'opposite phase',hi,'PASS')
