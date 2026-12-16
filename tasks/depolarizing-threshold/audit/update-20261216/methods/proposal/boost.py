from contact import *
from station import directions
# sym K times a local exchange which does not touch the tested copy
def more(C,q):
 h=C.tup
 a=target(q)
 H=(a@B.reshape(42,-1)).reshape(3,32,32)
 for z in [(0,3),(1,3),(0,3,1),(1,3,0),(0,3,1,4),(1,3,0,4),(3,4)]:
    S=swap(z[0],z[1])
    if len(z)==3:S=S@swap(z[1],z[2])
    if len(z)==4:S=S@swap(z[2],z[3])
    y=tiny((H@S).reshape(3,1024)@B.reshape(42,-1).T)
    out=np.zeros((5,5,len(h)))
    for ids in (h,tr[h]):
        w=5-np.array([scalar[j][b] for j,_,b in labels],int)[ids].sum(axis=1)
        tmp=np.zeros((5,len(h)))
        for x,v,c in zip(a,y,[1,1,-2]):
            X=x[ids];Y=v[ids]
            L=[1.,0.,0.,0.,0.,0.]
            for j in range(5):
                for i in range(j+1,0,-1):L[i]=L[i]*X[:,j]+L[i-1]*Y[:,j]
                L[0]=L[0]*X[:,j]
            for i in range(5):
                tmp[i]+=c*.5/math.comb(5,i+1)*L[i+1]
        for j in range(5):out[:,j]+=tmp*(w==j+1)
    for i in range(5):
        for j in range(5):
            if z==(3,4) and i>1:continue
            yield z,i+1,j+1,C.MT@(out[i,j]*C.weights)
def catalogue(c,q):
 b,d=directions(c,q)
 yield from [(('base',i),x) for i,x in enumerate(d[:6])]
 for z,i,j,x in more(c,q):
    yield (z,i,j),x
