from bar3 import blocks,contract,extract
from build5 import *
from pathlib import Path
class Trial:
 def __init__(self):
    for p in ['M','L','R','Z0','Z1','Z2']:setattr(self,p,sp.load_npz(p+'.npz').tocsr())
    self.MT=self.M.T.tocsr();self.LT=self.L.T.tocsr()
    a=np.load('basis.npz')
    self.tup=a['tup'];self.weights=a['weights'];self.cfg=a['cfg']
    self.bs=[list(blocks(self.cfg,h)) for h in [0,1]]
    self.I=self.MT@(self.weights*np.trace(B,axis1=1,axis2=2)[self.tup].prod(axis=1))
    assert abs(self.I@self.I-1023*5984)<1e-5
    self.n=len(self.I)
    self.deg=2*sum(self.cfg[:,0]+self.cfg[:,1])
    self.ii=self.images(self.I)
    self.wt=[]
    for h in range(2):
        v=[]
        for a in self.cfg:
            if a[h]: v.extend([math.sqrt(a[2]*a[3])]*(a[h]*(a[h]+1)//2))
        self.wt.append(np.array(v))
    self.kk=np.array([odd[j][i] for j,i,k in labels])[self.tup].sum(axis=1)//2
 def target(self,q,u=(1.,1.,1.)):
    a,b,c=target(q)
    def lift(x):return x[self.tup].prod(axis=1)
    return self.MT@(np.array(u)[self.kk]*self.weights*(lift(a)+lift(b)-2*lift(c)))
 def V(self,x):
    return self.L@(self.Z2@(self.Z1@(self.Z0@(self.M@x))))
 def VT(self,x):
    return self.MT@(self.Z0@(self.Z1@(self.Z2@(self.LT@x))))
 def images(self,y):
    r=self.R@y
    return (y,r,self.V(y),self.V(r))
 def adj(self,U):
    p,q,z,w=U
    return p+self.VT(z)+self.R@(q+self.VT(w))
 def extrema(self,x,h):
    return min(np.linalg.eigvalsh(extract(x,b))[0]/a for b,a in zip(self.bs[h],[self.wt[h][b[0].start] for b in self.bs[h]]))
 def plus(self,y,h,eps=0.):
    ret=np.empty_like(y);l=10
    for b in self.bs[h]:
        W=extract(y,b)
        e,V=np.linalg.eigh(W)
        a=self.wt[h][b[0].start]
        l=min(l,e[0]/a)
        if e[0]>=a*eps:ret[b[0]]=y[b[0]]
        else:
            c=np.searchsorted(e,a*eps)
            X=V[:,:c]
            ret[b[0]]=y[b[0]]+contract((X*(a*eps-e[:c]))@X.T,b)
    return ret,l
 def run(self,q,steps,eps=2e-6,f=1.6,name='trial',init='',u=(1.,1.,1.)):
    from station import directions
    g0,rows=directions(self,q)
    Q,Rr=np.linalg.qr(rows[:u].T)
    print('directions',np.diag(Rr),flush=True)
    assert min(abs(np.diag(Rr)))>1.e-9
    def proj(x):return x-Q@(Q.T@x)
    g=g0-eps*self.I
    # maintain T=A(X), no second A(X) evaluation
    X=self.images(g*.25)
    if init:
        a=np.load(init+'.npz');X=[a['x'+str(i)] for i in range(4)]
    T=self.adj(X)
    assert init or np.linalg.norm(T-g)<1e-8
    st=time.time()
    for i in range(steps+1):
        p,L=zip(*(self.plus(x,h//2) for h,x in enumerate(X)))
        y=self.adj(p)-g
        z=proj(2*y+g-T)*.25
        if i in (0,10,20,40,75) or i%100==0 or i==steps:
            lower=self.extrema(p[0]-proj(y),0)+eps
            coeff=np.linalg.solve(Rr,Q.T@y)
            print("coeff", coeff,flush=True)
            z0=self.images(z)
            shift=max(0.,max(-self.extrema(zi,j//2)*(1 if j<2 else 3) for j,zi in enumerate(z0)))
            den=self.I@z+shift*(self.I@self.I)
            dual=(z@g+shift*(self.I@g))/max(1e-25,den)+eps
            log('at',i,'res',format(np.linalg.norm(proj(y)),'.6g'),'low',format(lower,'.6g'),'du',format(dual,'.6g'),'norm',format(np.linalg.norm(z),'.6g'),'shift',format(shift,'.6g'),'sec',round(time.time()-st,2))
            if i>=100 and i%200==0 or i==steps or lower>0:
                np.savez(name+'.npz',q=q,eps=eps,u=coeff,z=z,**{'x'+str(k):x for k,x in enumerate(X)},**{'p'+str(k):x for k,x in enumerate(p)})
            if lower>3e-10:break
        X=[(1-f)*x+f*(a-b) for x,a,b in zip(X,p,self.images(z))]
        T=(1-f)*T+f*(y+g-4*z)
        if i%100==99:T=self.adj(X)
