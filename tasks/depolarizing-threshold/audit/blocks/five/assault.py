"""Adversarial continuation toward shift 1/4, including small Bloch radii and separation from products."""
from square import *
from itertools import combinations
cuts=[np.arange(32).reshape([2]*5).transpose(s+tuple(j for j in range(5) if j not in s)).reshape(1<<l,-1) for l in [1,2] for s in combinations(range(5),l)]
def entropy(u):
    h=[];gr=np.zeros((15,32),complex)
    for j,k in enumerate(cuts):
        a=u[k];rho=a@ad(a)
        h.append(1-np.vdot(rho,rho).real)
        gr[j,k]=-4*rho@a
    return np.array(h),gr
def attack(x,s,mode,limit):
    f,g=cost(x,s,2)
    if mode==0:return f,g
    u=unit(x.view(complex));h,dh=entropy(u)
    if mode==1:
        b=h+.0001
        z=np.sum(b**-5)**(-.2)
        w=(.2/z)**limit
        v=-(f+1)*w*limit/z*((z/b)**6@dh)
        g*=w;f=(1+f)*w-1
    else:
        mask=np.arange(15)<(mode-1 if mode<6 else 15)
        a=np.maximum(0,limit-h)*mask
        f+=6*a@a
        v=-12*a@dh
    g+=np.ascontiguousarray((v-u*np.vdot(u,v).real)/np.linalg.norm(x)).view(float)
    return f,g
def run(seed,count):
    rng=np.random.default_rng(seed)
    v=lambda m:unit(rng.normal(size=m)+1j*rng.normal(size=m))
    old=np.load('squares.npz')['u']
    rows=[];states=[]
    a=unit(np.array([0,1,1,0,1,0,0,.09639629766787056],complex))
    for mode,c in [(0,0),(1,.95),(3,.4999),(6,.27)]:
        x=v(32).view(float);z=v(32).view(float)
        assert abs((attack(x+z*2e-6,.25,mode,c)[0]-attack(x-z*2e-6,.25,mode,c)[0])/4e-6-attack(x,.25,mode,c)[1]@z)<1e-6
    for j in range(count):
        u=v(32);g=j%6
        if g==0:u=unit(old[2*((j//6)%70)]+.03*u)
        if g==1:u=unit(u*np.array([t.bit_count()==2 for t in range(32)]))
        if g==2:u=unit(np.kron(a,unit(np.array([1.,0.,0.,rng.uniform(.8,1.)])))+.018*u)
        if g==3:u=unit(u*np.array([t.bit_count()%2==0 for t in range(32)]))
        if g==4:
            y=np.zeros(32,complex)
            for i in range(5):
                y[(1<<i)+(1<<((i+1)%5))]=1
                y[(1<<i)+(1<<((i+2)%5))]=rng.uniform(.015,.3)*v(1)[0]
            u=unit(y+.03*u)
        mode=2+(j//6)%4
        stages=[(0.,0,0),(.125,0,0),(.25,0,0)] if g in (0,1) else [(.25,mode,.4998),(.25,6,.06),(.25,0,0)]
        if g in (2,4):stages=[(.25,1,1.05),(.25,1,.6),(.25,0,0)]
        for t,params in enumerate(stages):
            sol=minimize(attack,u.view(float),args=params,jac=True,method='L-BFGS-B',options=dict(maxiter=70,ftol=1.e-14,maxcor=20,gtol=5.e-10))
            u=unit(sol.x.view(complex))
            J=five(u)[0]
            p=score(J,.25)
            rows.append([j,t,p,score(J,0),np.linalg.eigvalsh(J)[0],entropy(u)[0].min(),sol.success])
            states.append(u.copy())
            if p>1+1e-9:print('FOUND',rows[-1],flush=True)
        if j%5==4:
            np.savez('assault.npz',u=states,rows=rows,seed=seed)
            R=np.array(rows)
            print('at',j,'best',max(R[:,2]),'entangled',max(R[R[:,5]>.001,2]),'min J',min(R[:,4]),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
