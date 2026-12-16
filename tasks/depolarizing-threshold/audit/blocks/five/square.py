"""Look for a failure of a sufficient condition for J. A failure need not violate the original defect."""
from five import *
from scipy.optimize import minimize
Q=basis[1:]*np.sqrt(32)
slices=[slice(3*i,3*i+3) for i in range(5)]
def score(J,s=0.,power=2):
    if min(np.diag(J).real)<=0:raise ValueError('nonpositive diagonal')
    r=1/np.sqrt(np.diag(J).real)
    A=np.eye(5)-r[:,None]*J*r
    P=(A+s*np.eye(5))/(1+s)
    Y=np.linalg.matrix_power(P,power)
    return np.linalg.eigvalsh(abs(Y))[-1]
def cost(x,s=0.,power=2):
    u=unit(x.view(complex));S,T,_=reduced(u,ret=True)
    B,U=local(u);V=ad(U)@S@U
    X=U[:,:5]
    L=X-U[:,5:]@np.linalg.solve(V[5:,5:],V[5:,:5])
    J=herm(ad(X)@S@L)
    r=1/np.sqrt(np.diag(J).real)
    A=np.eye(5)-r[:,None]*J*r
    P=(A+s*np.eye(5))/(1+s)
    Y=herm(np.linalg.matrix_power(P,power));e,V=np.linalg.eigh(abs(Y))
    h=V[:,-1];H=np.outer(h,h)*(Y/np.maximum(abs(Y),1.e-14))
    F=sum(np.linalg.matrix_power(P,t)@H@np.linalg.matrix_power(P,power-1-t) for t in range(power))/(1+s)
    G=-r[:,None]*F*r+np.diag(np.diag(F@(np.eye(5)-A)).real*r**2)
    a,R=np.linalg.eigh(herm(G))
    W=(T@L@R).T.reshape(5,d,d)
    D=np.einsum('a,aij->ij',a,direct(u,W,q3))
    Z=L@G@J
    K=np.zeros_like(B)
    for i,b in enumerate(slices):
        z,M=np.linalg.eigh(B[b,b])
        m=M[:,:2]
        y=m@((ad(m)@Z[b,i])/np.maximum(z[2]-z[:2],1.e-11))
        Y=np.outer(y,X[b,i].conj())
        K[b,b]=-(Y+ad(Y))
    v=D@u+np.einsum('iab,ib->a',Q,(-1j*K.imag)@(Q@u))
    g=(v-u*np.vdot(u,v).real)/np.linalg.norm(x)
    return -e[-1],np.ascontiguousarray(-2*g).view(float)
def run(n,seed):
    r=np.random.default_rng(seed)
    norm=lambda m:unit(r.normal(size=m)+1j*r.normal(size=m))
    f=np.load('reduced-samples.npz')['u']
    R=[]
    for u in f:
        J=five(u)[0]
        R.append([score(J,0,1),score(J),score(J,.25)])
    print('192 controls',np.max(R,axis=0),flush=True)
    for s,k in [(0,2),(.25,2),(.5,3)]:
        x=norm(d).view(float)
        for t in range(3):
            y=norm(d).view(float);delta=3e-6
            assert abs((cost(x+delta*y,s,k)[0]-cost(x-delta*y,s,k)[0])/(2*delta)-cost(x,s,k)[1]@y)<1e-6
    print('gradient PASS',flush=True)
    rows=[];states=[]
    for j in range(n):
        u=norm(d);t=j%5
        if t==0:
            amp=r.uniform(-.7,.7)+1j*r.uniform(-.4,.4)
            u*=.1
            for i in range(5):
                u[2**i+2**((i+1)%5)]+=1
                u[2**i+2**((i+2)%5)]+=amp
        if t==1:u*=np.array([a.bit_count()==2 for a in range(d)])
        if t==2:u*=np.array([a.bit_count()%2==0 for a in range(d)])
        if t==3:u=u*.01+f[r.integers(len(f))]
        for s,k in [(0.,2),(.25,2)]:
            v=minimize(cost,unit(u).view(float),args=(s,k),method='L-BFGS-B',jac=True,options=dict(ftol=5e-14,maxiter=96,gtol=1.e-9,maxcor=14))
            a=unit(v.x.view(complex));J=five(a)[0]
            vals=[j,s,k,score(J,0,1),score(J),score(J,.25),np.linalg.eigvalsh(J)[0]]
            rows.append(vals);states.append(a)
            if -v.fun>1+1e-6 or j%10==0:print('probe',*vals,flush=True)
        if j%5==4:np.savez('squares.npz',u=states,rows=rows)
    print('maxima',np.max(rows,axis=0),'min J',np.min(rows,axis=0)[-1],flush=True)
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]))
