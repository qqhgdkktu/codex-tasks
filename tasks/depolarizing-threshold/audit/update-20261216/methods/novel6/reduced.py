"""Numerical threshold exploration with a fixed 3|3 entanglement in the chiral family."""
from chiral import *
def grow(level,x):
    def val(y):
        return ray(*coeff(level,y))
    q=.221
    for _ in range(3):
        t=1-4*q/3
        v=exact(val(x),t)[1]
        def fun(X):
            p=X[:3]
            u=val(p)
            v=np.ascontiguousarray(X[3:]).view(complex)
            f,g=objective(np.stack([u,v]).ravel().view(float),t=t)
            dX=np.eye(3)*1.e-5
            J=np.array([(val(p+dx)-val(p-dx)).view(float)/2e-5 for dx in dX])
            return f,np.r_[J@g[:128],g[128:]]
        y0=np.r_[x,np.ascontiguousarray(v).view(float)]
        sol=minimize(fun,y0,method='L-BFGS-B',jac=True,options=dict(ftol=5.e-15,gtol=5.e-10,maxiter=180,maxcor=20))
        x=sol.x[:3];u=val(x);q=root(u)
    e=ent(u)[0]
    print(level,format(q,'.12f'),format(e.min(),'.10f'),np.round(coeff(level,x),9),flush=True)
    return x
if __name__=='__main__':
    p=(.125,.7,-.144)
    for h in [.20000001,.15000001,.10000001,.05000001,.01000001,.001,.0001]:p=grow(h,p)
    p=(.125,.7,-.144)
    for h in [.25,.3,.35,.4,.45]:p=grow(h,p)
