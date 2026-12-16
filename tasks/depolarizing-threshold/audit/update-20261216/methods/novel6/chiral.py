"""Six-site order-three family: symmetry between a cyclic permutation and a 120-degree phase."""
from peek import *
from scipy.optimize import minimize
bits=np.array([k.bit_count() for k in range(8)])
A=1.*(bits==1)
B=1.*(bits==2)
C=1.*(bits==0)
L=1.*(bits==3)
P=np.zeros(8,complex); P[[1,2,4]]=np.exp(2j*np.pi*np.arange(3)/3)
def ray(z,b,c,d):
    return unit(np.kron(A+z*L,A)+b*np.kron(P,B)+-np.kron(P.conj(),c*C+d*L))
def coeff(level,p):
    z,t,a=p
    t=np.cos(t)**2
    r=level/(1+np.sqrt(1-2*level*(1-t+t*t)))
    s=np.sqrt(r/(1-r)*(3+z*z))
    return np.array([z,s*np.sqrt(t/3),s*np.sqrt(1-t)*np.cos(a),s*np.sqrt(1-t)*np.sin(a)])
def opt(level,p):
    q=.221
    def fn(p):
        u=ray(*coeff(level,p))
        return exact(u,1-4*q/3)[0]
    for j in range(2):
        out=minimize(fn,p,method='BFGS',options={'gtol':3e-8,'maxiter':45,'eps':2e-6})
        p=out.x
        y=coeff(level,p);u=ray(*y);q=root(u)
    h=ent(u)[0]
    print(level,format(q,'.12f'),format(h.min(),'.10f'),np.round(y,9),flush=True)
    return p
if __name__=='__main__':
    p=(.125,.7,-.144)
    for h in [.20000001,.15000001,.10000001,.05000001,.01000001,.001,.0001]:p=opt(h,p)
    p=(.125,.7,-.144)
    for h in [.25,.3,.35,.4,.45]:p=opt(h,p)
