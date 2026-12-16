from contact import *
import json
def pack(src,path,debug=False):
    a=np.load(src+'.npz')
    c=Trial()
    from station import directions
    coeff=[F(round(float(v)*10**13),10**13) for v in a["u"][np.argsort(a["ids"])].tolist()]
    assert sorted(a["ids"])==list(range(6))
    shift=F(0)
    floor=F(0)
    coeff[0]+=shift
    q=F(str(a['q'].item()))
    x=[a['p'+str(j)] for j in range(4)]
    y=c.target(float(q))+np.array(coeff,float)@directions(c,float(q))[1][:len(coeff)]-float(floor)*c.I-c.adj((x[0]*0,*x[1:]))
    m=c.extrema(y,0)
    print('min',m)
    assert m>2.e-10
    k=min(25+10,max(22,math.ceil(-math.log2(m/6))))
    d=2**120
    den=np.sqrt((N*ds).astype(float))[c.tup].prod(axis=1)*c.weights
    diag=c.weights*np.trace(B,axis1=1,axis2=2)[c.tup].prod(axis=1)
    data={'floor':str(floor),'sector':4,'q':str(q),'den':d,'line':list(map(str,coeff))}
    for key,v in zip('QZD',[c.M@x[1],c.LT@x[2],c.LT@x[3]]):
        data[key]=np.rint((v+diag*2.**(-k))*float(d)/den).tolist()
        data[key]=list(map(int,data[key]))
    Path(path+'.json').write_text(json.dumps(data,separators=(',',':'))+'\n')
    print('saved',path,'shift',k)
if __name__=='__main__':pack(*sys.argv[1:3])
