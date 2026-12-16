"""Pairwise variants and recombination with two earlier six-site families."""
from frontier import *
from chiral import ray
from scipy.optimize import minimize_scalar
def scan(I):
    a,z,b,c,d=I
    p=np.linspace(0,np.pi,13)
    # The sign in ray is opposite to the integer convention.
    X=[ray(z/a,b/a,-c/a,-d/a*np.exp(1j*theta)) for theta in p]
    h=np.array([ent(u)[0] for u in X])
    q=np.array([root(u) for u in X])
    print('phase',I,'h drift',np.max(abs(h-h[0])),'range',q.min(),q.max(),np.argmax(q),np.round(q,10),flush=True)
def mix():
    a,z,b,c,d=52,6,14,-20,3
    x=ray(z/a,b/a,-c/a,-d/a)
    old=unit(np.load('old.npz',allow_pickle=False)['u'][0])
    y=np.zeros(64,complex);y[[0,3,12,48,63]]=[1,1,1,1,-1];v=unit(y)
    w=ray(4/35,8/35,16/35,-2/35)
    r=np.random.default_rng(21654);st=time.time();rec=[];U=[]
    for j,u in enumerate([old,v,w]):
        for i in range(5):
            if i==0:seed=u.copy()
            else:
                y=u.reshape([2]*6).transpose(r.permutation(6)).ravel()
                seed=unit(x+r.choice([.08,.22,.52,.9])*np.exp(1j*r.uniform(0,6.28))*y)
            A,q=walk(seed,.2000208)
            h=ent(A)[0].min()
            B,g,p,ok=release(A)
            print('cross',j,i,'h',h,'q',q,'release',g,p,ok,'secs',round(time.time()-st,2),flush=True)
            rec.append([j,i,h,q,g,p,ok]);U.append([A,B])
            np.savez('cross.npz',u=U,rows=rec)
if __name__=='__main__':
    for I in [(4,1,1,-2,1),(35,4,8,-16,2),(52,6,14,-20,3)]:scan(I)
    mix()
