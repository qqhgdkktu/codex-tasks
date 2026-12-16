from station import *
from scipy.optimize import linprog
def refine(src,name,q):
 a=dict(np.load(src+'.npz'))
 a['q']=np.asarray(float(q))
 C=Trial()
 g,A=directions(C,float(a['q']))
 A=A[:6]
 u=a['u'][np.argsort(a['ids'])]
 x=[a['p'+str(j)] for j in range(4)]
 p0=g+u@A-C.adj([x[0]*0,*x[1:]])
 A=np.vstack([A,*[-C.adj([v if i==j else 0*v for j,v in enumerate(x)]) for i in [1,2,3]]])
 def weights(b):return C.wt[0][b[0].start]
 mats=[([extract(r,b)/weights(b) for r in A],b) for b in C.bs[0]]
 v=np.zeros(9);rows=[];ys=[];best=-1
 for step in range(40):
    p=p0+v@A
    low=1.
    for T,b in mats:
        lam,V=np.linalg.eigh(extract(p,b)/weights(b))
        low=min(low,lam[0])
        k=min(50,np.count_nonzero(lam<max(1.e-8,lam[0]+1e-8)))
        W=V[:,:k]
        if k:
            D=np.column_stack([np.sum(W*(B@W),axis=0) for B in T])
            rows.extend(np.column_stack([-D,np.ones(k)]));ys.extend((lam[:k]-D@v)*1e9)
    if low>best:
        best=low
        np.savez(name+'.npz',**{**a,'u':u+v[:6],**{'p'+str(j):x[j]*(1+v[5+j]) for j in [1,2,3]},'ids':np.arange(6)})
    sol=linprog([0]*9+[-1],A_ub=np.asarray(rows),b_ub=np.array(ys),bounds=[(-3e6,3e6)]*9+[(None,None)],method='highs')
    print(step,low,-sol.fun*1e-9,len(rows),flush=True)
    if low>4.e-10 or -sol.fun<.35:break
    v=sol.x[:9]*1e-9
if __name__=='__main__':refine(*sys.argv[1:4])

