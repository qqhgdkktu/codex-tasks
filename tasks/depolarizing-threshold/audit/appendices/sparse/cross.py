"""Independent check of the stored upper triangles in all compressed sectors, not used to accept a cell."""
from pathlib import Path
import numpy as np
import subprocess as sp
from replay import reps,flags
import tempfile
def phi(B,q=.22139222):
    j=np.arange(32)
    for i in [1,2,4,8,16]:
        Z=1-2*((j&i)>0)
        sigma=Z[:,None]*Z
        X=B[...,j^i,:][...,:,j^i]
        B=(1-q)*B+(q/3)*(sigma*B+X+sigma*X)
    return B
def direct(s,x,y,phase=False):
    a=np.zeros(32,dtype=complex);b=a.copy()
    a[list(s)]=x;b[list(s)]=y
    p=(a+b)/2;r=(a-b)/2
    rho=phi((np.outer(a,b.conj())+np.outer(b,a.conj()))/2)
    d,U=np.linalg.eigh(rho)
    assert d[0]>2e-8
    for I in ([np.r_[0:4,28:32],np.r_[4:8],np.r_[12:16]] if phase else [np.r_[0:8,24:32],np.r_[8:16]]):
        def C(v):
            T=phi(np.eye(32)[I,:,None]*v.conj())
            return ((U.conj().T@T@U)/np.sqrt(d[:,None]+d)).reshape(len(I),-1)
        w=C(p);z=C(r)
        H=np.eye(len(I))*.5
        K=H+np.outer(p[I],p[I].conj())-w.conj()@w.T+(w.conj()@z.T)@np.linalg.solve(H+z.conj()@z.T,z.conj()@w.T)
        yield np.column_stack((K.real.ravel(),K.imag.ravel())).ravel() if phase else K.real.ravel()
def run(phase):
    src=Path('phase.cpp' if phase else 'base.cpp').read_text()
    src=src.replace('-4e-10','').replace('-1.e-8','')
    inject='FOR(i,n)FOR(j,n)printf("%.17g ",G[i][j]);return true;\n'
    if phase:inject=inject.replace('j,n)printf("%.17g ",G[i][j]);','j,n)printf("%.17g %.17g ",i<=j?G[i][j].x:G[j][i].x,i<=j?G[i][j].y:-G[j][i].y);')
    s=src.index('        FOR(i,n){\n            double a=G')
    src=src[:s]+inject+src[s:]+'''
int main(){
    init();
    while(scanf("%d",&support[0])==1){
        for(int i=1;i<5;i++)req(scanf("%d",&support[i])==1,"word");
        V x,y;for(auto& u:x)req(scanf("%lf",&u)==1,"x");
        for(auto& u:y)req(scanf("%lf",&u)==1,"y");
        req(test(x,y),"cross failed");
    }
}
'''
    if phase:
        for i in ['x','y']:src=src.replace('for(auto& u:'+i+')req(scanf("%lf",&u)==1', 'for(auto& u:'+i+')req(scanf("%lf%lf",&u.x,&u.y)==2')
    rng=np.random.default_rng(16)
    cases=[];targets=[]
    for S in ([(0,1,2,3,28)]*16 if phase else [r for i,r in reps.items() if i]):
        x=rng.random(5)+.1
        y=x+rng.normal(0,.01,5)
        x=x/x.sum();y=y/y.sum()
        if phase:
            x=x*np.exp(1j*rng.uniform(-3.,3.,5))
            y=y*np.exp(1j*(np.angle(x)+rng.normal(0,.01,5)))
            args=[v for z in [*x,*y] for v in (z.real,z.imag)]
        else:args=[*x,*y]
        cases.append(' '.join(map(str,(*S,*args))))
        targets.extend(direct(S,x,y,phase))
    with tempfile.TemporaryDirectory(dir='.') as folder:
        tmp=Path(folder)
        (tmp/'probe.cpp').write_text(src)
        sp.run([*flags,'probe.cpp','-o','probe'],cwd=tmp,check=True)
        data=sp.check_output(['./probe'],input='\n'.join(cases),text=True,cwd=tmp)
    error=np.max(np.abs(np.concatenate(targets)-np.fromstring(data,sep=' ')))
    assert error<1e-12
    print('Pauli check',len(cases),'phase' if phase else 'real','all sectors max abs',error)
if __name__=='__main__':run(False);run(True)
