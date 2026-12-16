from boost import *
def run(q,steps,eps,f,name,init,factor,mode):
    C=Trial()
    wt=np.array([0.,*map(float,os.getenv('WT','8,3,1.7,1,.7').split(','))])
    U=np.array([wt[5-np.array([scalar[row[0]][row[j]] for row in labels],int)[C.tup].sum(axis=1)] for j in (1,2)]).prod(axis=0)
    def scale(x,h=0,exp=1):
        m,mt=(C.M,C.MT) if h==0 else (C.LT,C.L)
        return mt@(U**exp*(m@x))
    assert np.linalg.norm(scale(scale(C.I),0,-1)-C.I)<1.e-8
    for j,w in enumerate(C.images(scale(C.I))):
        assert np.linalg.norm(w-scale(C.ii[j],j//2))<1.e-8
    print('weights',wt,flush=True)
    g=scale(C.target(q))-eps*C.I
    entries=list(catalogue(C,q))
    picks={'basic':[], 'one':[6], 'two':[6,31,156,161], 'few':[6,61,86,156,161,66,106,101],'mix':[6,61,86,156,161,66,106,101,21,96,111,7,157,159,158,8,165,10,14,34,76,141,81,71,46],
    'wide':list(range(6,len(entries)))}
    ids=list(range(6))+picks[mode]
    A=np.stack([scale(entries[i][1]) for i in ids],axis=1)
    Q,R,ip=la.qr(A,mode='economic',pivoting=True)
    s=np.count_nonzero(abs(np.diag(R))>1.e-7)
    ids=np.array(ids)[ip[:s]]
    Q=Q[:,:s].copy();R=R[:s,:s].copy()
    print('directions',ids,'diag',np.min(abs(np.diag(R))),flush=True)
    def proj(x):return x-Q@(Q.T@x)
    def start(src):
        a=np.load(src+'.npz')
        return [scale(a['p'+str(i)],i//2)+factor*scale(a['x'+str(i)]-a['p'+str(i)],i//2,-1) for i in range(4)]
    X=start(init)
    T=C.adj(X)
    st=time.time()
    best=-100.
    for i in range(steps+1):
        p,L=zip(*(C.plus(x,h//2) for h,x in enumerate(X)))
        y=C.adj(p)-g
        z=proj(2*y+g-T)*.25
        if i in (0,10,20,40,75) or i%100==0 or i==steps:
            lower=C.extrema(scale(p[0]-proj(y)+eps*C.I,0,-1),0)
            coeff=np.linalg.solve(R,Q.T@y)
            budgets=sum(abs(v) for j,v in zip(ids,coeff) if j>=2)
            log('at',i,'res',format(np.linalg.norm(proj(y)),'.6g'),'low',format(lower,'.6g'),'scale',format(budgets,'.5g'),'norm',format(np.linalg.norm(z),'.6g'),'drift',format(z@g/(z@C.I),'.6g'),'sec',round(time.time()-st,2))
            if lower>best or i==steps or i%400==0:
                if lower>best:best=lower
                np.savez(name+'.npz',q=q,eps=eps,u=coeff,ids=ids,z=scale(z),**{'x'+str(k):scale(x,k//2,-1)+scale(X[k]-x,k//2)/factor for k,x in enumerate(p)},**{'p'+str(k):scale(x,k//2,-1) for k,x in enumerate(p)})
            if lower>5e-10 and budgets<.98:break
        X=[(1-f)*x+f*(a-b) for x,a,b in zip(X,p,C.images(z))]
        T=(1-f)*T+f*(y+g-4*z)
        if i%100==99:T=C.adj(X)
if __name__=='__main__':
    q,n,eps,f,name,init,fac,mode=sys.argv[1:]
    run(float(q),int(n),float(eps),float(f),name,init,float(fac),mode)
