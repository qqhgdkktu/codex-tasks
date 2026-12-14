import sys
sys.path.insert(0,str(__import__("pathlib").Path(__file__).resolve().parents[2]/"unbounded"/"genus2"))
from geometry import setup,build,shape,QQ,ZZ,prod,R,x0,x1,x2,x3,matrix,vector
from sage.all import QuadraticField
from pathlib import Path
import json,itertools
D=Path(__file__).resolve().parents[1]/'certificates'
crt,c,b,roots,W,f6=setup(D/'second.json')
G,H,rays=shape(b,roots)
F,N,V=build(b)
weights=[v*G*v*prod(roots[i]-r for r in roots if r!=roots[i]) for i,v in enumerate(rays)]
h=list(map(QQ,json.load(open(D/'e2.json'))['representative']))
data=json.load(open('aligned.json'))
L=matrix(R,[[0,0,x3,0,x2,x1],[0,-x3,0,x2,0,-x0],[x3,0,0,-x1,-x0,0],[-x2,x1,-x0,0,0,0]])
L0=[matrix(QQ,[[p.monomial_coefficient(R.gen(j))for p in row]for row in L.rows()])for j in range(4)]
out=[]
for d,(A,B,C) in zip((data['d'],data['e']),data['U']):
 K=QuadraticField(d,'t')
 def sqrt(z):
    u,v=QQ(z[0]),QQ(z[1])
    if not v:
        if u.is_square():return K(u.sqrt())
        if (u/d).is_square():return K.gen()*(u/d).sqrt()
        return None
    if not (u*u-v*v*d).is_square():return None
    m=(u*u-v*v*d).sqrt()
    for a0 in ((u+m)/2,(u-m)/2):
        if a0 and a0.is_square():
            a=a0.sqrt()
            return K(a)+K.gen()*(v/(2*a))
    return None
 def encode(z):return [str(z[0]),str(z[1])]
 U=[A-B*t+C*t*t for t in roots]
 Z=[sqrt(K(y)*weights[-1]/w/U[-1]) for y,w in zip(U,weights)]
 assert all(Z)
 for signs in itertools.product([1,-1],repeat=5):
    v=sum(a*s*w.change_ring(K) for a,s,w in zip(Z,signs+(1,),rays))
    w=G*H*v
    assert not v*G*v and not w*G*v and not w*G*w
    M=matrix(K,8,4,lambda i,j:L0[j][i%4]*G*(v if i<4 else w))
    assert M.rank()==3
    q=M.right_kernel().basis()[0]
    assert not F(*q)
    nn=matrix(K,6,6,[p(*q)for p in N.list()])
    idx=next(i for i in range(6)if nn[i,i])
    r=sqrt(nn[idx,idx])
    if r is None:continue
    y=nn.column(idx)/r
    assert y.column()*y.row()==nn
    vals=[V[j,0][0](*q)+V[j,0][1]*y for j in range(4)]
    if not all(vals):continue
    alphas=[t/m for t,m in zip(vals,h)]
    print('point over',d,'signs',signs,'pivot',idx, 'normbits',[z.norm().numerator().nbits()for z in alphas],flush=True)
    out.append(dict(d=d,q=list(map(encode,q)),y=list(map(encode,y)),alpha=list(map(encode,alphas))))
    break
 else:raise ArithmeticError('No point')
out_path=Path('twistpt.json')
if out_path.exists():assert out==json.loads(out_path.read_text())
else:out_path.write_text(json.dumps(out,indent=2))
