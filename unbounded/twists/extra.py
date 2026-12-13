from dlist import *
from cypari2 import Pari
p=Pari();p.allocatemem(256000000,1000000000,silent=True)
def retry(D):
    p.setrand(1)
    for k in [2,4,6,8]:
        for I in Ilist:
            R,S=model(mod(I));a,b,c=[r*D for r in R]
            if bound(mod(I),D)!=k:continue
            try:
                E=p.ellinit([0,-b-c,0,b*c,0])
                t=p.ellrank(E)
            except Exception as e:
                print(D,I,'err',e,flush=True)
                continue
            print(D,I,k,t[0],t[1],t[2],flush=True)
            if t[1]==0:return I,k
    return None
if __name__=='__main__':
    with open('extra.csv','w') as f:
        out=csv.writer(f,lineterminator='\n');out.writerow(('D','I','k'))
        for row in csv.DictReader(open('twists.csv')):
            if row['I']!='-':continue
            D=int(row['D'])
            r=retry(D)
            out.writerow((D,ids(r[0]),r[1]) if r else (D,'-',0))
            f.flush()
