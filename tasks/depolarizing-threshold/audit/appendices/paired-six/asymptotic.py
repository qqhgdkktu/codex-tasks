"""Quadratic loss of threshold for weak coupling near the GHZ spectator."""
from family import root,groups,vector,critical_vector,build,adj,M,ctx,ch,R
from state import evalsys,poly
if not __debug__:raise SystemExit('enable assertions')
q,z,*w=root()
ctx.prec=176
ch.q=q
k=(0,0,1)
g={k:groups()[k]}
u=vector(z)
v=vector(z,1)-u
A=build(g,u)[0]
B=build(g,v)[0]
D=build(g,u+v)[0]-A-B
e=critical_vector(w,g[k])
n=(adj(e)*e)[0,0].real
M0=A+e*adj(e)/n
rhs=D*e
x=M0.solve(rhs)
k2=(adj(e)*B*e-adj(rhs)*x)[0,0]
assert k2.imag.contains(0) and k2.real>0
qder=evalsys([q*2/3,z]+w[:-1],poly())[2]*4/3
assert qder>0
ratio=k2.real/qder
print('k2',k2.real.str(20),'qder',qder.str(20),'loss coefficient',ratio.str(20))
assert ratio>R('.01042707206835209422') and ratio<R('.01042707206835209424')
print('WEAK COUPLING PASS')
