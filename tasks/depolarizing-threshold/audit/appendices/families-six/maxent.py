from choose import exact,unit,np,ent,brentq
from scipy.optimize import minimize_scalar
def shell(w):
    return np.array([1. if i in (7,56) else w if i.bit_count()==3 else 0 for i in range(64)])
def optimize():
    f=lambda w,q:exact(unit(shell(w)),1-4*q/3)[0]
    q=.21961091
    for _ in range(3):
        sol=minimize_scalar(lambda w:f(w,q),bounds=[.45,.55],method='bounded',options={'xatol':1.e-9})
        p=sol.x;q=brentq(lambda z:f(p,z),.217,.222,xtol=5.e-15)
        print('shape',p,'q',q,'success',sol.success)
    r=round(p*10**7)
    p=r/10**7
    print('rational',r,'q',brentq(lambda z:f(p,z),.217,.222,xtol=5.e-15))
    print('ent',np.unique(np.round(ent(unit(shell(p)))[0],10)))
if __name__=='__main__':optimize()
