"""Exact odd-multiple comparisons, without any rank assumption."""
from census_orbits import *
def orbit_ids(T,rows,cap):
    a,b,c=T
    k=a*b*c
    A=a*b+b*c+a*c
    B=k*(a+b+c)
    P=(Q(0),k)
    def add(L,M):
        if L is None:return M
        if M is None:return L
        x,y=L;s,t=M
        if s==x:
            if y+t==0:return None
            lam=(3*x*x+2*A*x+B)/(2*y)
        else:lam=(t-y)/(s-x)
        X=lam*lam-A-x-s
        return X,lam*(x-X)-y
    D=add(P,P)
    Y=P
    matched={}
    for n in range(3,cap+1,2):
        Y=add(Y,D)
        if Y is None:continue
        for label,orbit in rows:
            if label not in matched and Y[0]/k in orbit:matched[label]=n
        if len(matched)==len(rows):break
    return matched
if __name__=='__main__':
    source=census(sys.argv[1])
    matched={}
    for T,rows in source.items():matched.update(orbit_ids(T,rows,int(sys.argv[2])))
    print('matching indices',sorted(Counter(matched.values()).items()),'total',len(matched))
    with open('indices.csv','w') as f:
        print('source,n',file=f)
        for label,n in sorted(matched.items()):print(label,n,file=f,sep=',')
