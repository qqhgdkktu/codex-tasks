from twist import *
import csv
pr=(-1,2,3,5,7,17,19,23,29,*FORCE)
A=(Q(0),*T)
Ilist=sorted(combinations(range(7),3),key=lambda I:len(model(tuple(A[j] for j in I))[1]))
def ids(I):return ''.join(map(str,I))
def mod(I):return tuple(A[j] for j in I)
def classes():
    for es in product((0,1),repeat=len(pr)):
        yield prod(p for p,e in zip(pr,es) if e)
def initial():
    failed=[]
    with open('twists.csv','w') as f:
        out=csv.writer(f,lineterminator='\n');out.writerow(('D','I'))
        for ix,D in enumerate(classes()):
            if ix%2048==0:print(ix,len(failed),flush=True);at.cache_clear()
            for I in Ilist:
                if bound(mod(I),D)==0:out.writerow((D,ids(I)));break
            else:
                out.writerow((D,'-'));failed.append(D)
    print(failed)
if __name__=='__main__':initial()
