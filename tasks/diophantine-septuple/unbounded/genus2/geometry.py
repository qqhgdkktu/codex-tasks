"""Arithmetic checks for split genus-two CT certificates, no generator imports.

Run with SageMath's python, without -O. Arguments are certificate file names.
Use together with a separate check of Selmer rank, local symbols and good-prime
support. A dependent left square-class quadruple fails closed. See proof notes.
"""
from sage.all import QQ, ZZ, PolynomialRing, vector, matrix, identity_matrix, prod, GF, prime_range
from pathlib import Path
import json,sys,hashlib,itertools
if not __debug__:
 raise RuntimeError("Enable assertions")
def setup(name, five=False):
 mpath=Path(name)
 crt=json.loads(mpath.read_text())
 ds=(mpath.parent/crt['certificate']['companion_file']).read_bytes()
 assert hashlib.sha256(ds).hexdigest()==crt['certificate']['companion_sha256']
 blocks=json.loads(ds)['left_blocks'];assert len(blocks)==(2 if five else 1)
 c=crt['curve'];b=blocks[0]
 roots=list(map(QQ,c['roots_e'])); w=list(map(QQ,c['quintic_roots']))
 f6=QQ(c['integral_sextic'][-1])
 return crt,c,b,roots,w,f6
R=PolynomialRing(QQ,'x0,x1,x2,x3')
x0,x1,x2,x3=R.gens()
def poly(terms):
 return sum(QQ(c)*prod(x**j for x,j in zip(R.gens(),m))for m,c in terms)
def build(b):
 F=poly(b['kummer_terms'])
 N=matrix(R,6,6,[poly(z)for z in b['odd_product_terms']])
 VM={ (v['torsion_index'],v['hyperplane']): (poly(v['even_terms']),vector(QQ,list(map(QQ,v['odd_coefficients']))),QQ(v['norm_scalar']),poly(v['primitive_norm_quadratic_terms']),QQ(v['kummer_multiple']))for v in b['functions']}
 return F,N,VM
def shape(b,roots):
 G=matrix(QQ,6,6,lambda i,j:QQ(i+j==5))
 H=matrix(QQ,6)
 for (i,j),q in zip(itertools.combinations_with_replacement(range(6),2),b['epsilon_model']['coefficients']):
    H[i,j]=H[j,i]=QQ(q)*(1+(i==j))/QQ(b['epsilon_model']['lambda'])
 rays=[(G*H-r*identity_matrix(6)).right_kernel().basis()[0]for r in roots]
 return G,H,rays
def curves(crt,c,b,roots,W,f6,verbose=False,five=False):
 def report(*a,**kw):
    if verbose:print(*a,**kw)
 basis=crt['selmer']['basis'];E=list(map(QQ,b['left_class']))
 assert b['left_label']=='eps_1'
 tail=['eps_1','eps_2','eps_3'] if five else ['D0','eps_1','eps_2']
 assert [t['label']for t in basis]==['T1','T2','T3','T4']+tail
 assert len(E)==5 and E==list(map(QQ,basis[4 if five else 5]['coords']))
 assert all(E) and prod(E).is_square()
 assert all(not prod(t).is_square() for n in range(1,5)for t in itertools.combinations(E[:4],n)), "dependent left classes"
 assert len(roots)==len(set(roots))==6 and len(W)==len(set(W))==5 and all(roots)
 sextuple=list(map(QQ,c['sextuple']))
 assert len(sextuple)==6 and all(x*r==-1 for x,r in zip(sextuple,roots))
 assert f6==QQ(c['sextic_y_scale'])**2*prod(sextuple) and f6
 if five:
    # Form parameters for x = e/(1+e), not a new Diophantine sextuple.
    # The caller binds them to the five retained coefficients of S4133.
    assert sextuple[-1]==1 and len(set(sextuple))==6
 else:
    assert all((1+x*y).is_square() for x,y in itertools.combinations(sextuple,2))
 assert len(b['epsilon_model']['coefficients'])==21
 G,H,rays=shape(b,roots)
 weights=[v*G*v*prod(roots[i]-r for r in roots if r!=roots[i]) for i,v in enumerate(rays)]
 assert all((weights[i]/weights[-1]/E[i]).is_square()for i in range(5))
 report('left-class checked through 6 eigenlines',flush=True)
 aa,bb=QQ(c['quintic_scale']),QQ(c['quintic_offset'])
 z0=bb-aa/roots[5]
 assert all(bb+aa/(r-roots[5])==w for r,w in zip(roots,W))
 assert z0==QQ(c['P0_W']) and z0 not in W and QQ(c['P0_e'])==0
 assert prod(z0-w for w in W).is_square()
 # Also verify the leading scaling for the full inverse Möbius map.
 assert (prod(bb-w for w in W)/prod(sextuple)).is_square()
 assert aa and bb not in W
 def kummer(w):
    return [w-r if w!=r else prod(w-z for z in W if z!=r)for r in W]
 for j,t in enumerate(W[:4]+([] if five else [z0])):
    assert len(basis[j]['coords'])==5
    assert all((a/QQ(d)).is_square()for a,d in zip(kummer(t),basis[j]['coords'])),j
 report('T1--T4 checked' if five else 'D0 and T1--T4 checked',flush=True)
 F,N,V=build(b)
 assert len(b['functions'])==16 and set(V)==set(itertools.product(range(4),repeat=2))
 assert len(b['odd_product_terms'])==36
 assert F.degree()==4 and F.is_homogeneous()
 assert prod(v*G*v for v in rays)!=0
 L=matrix(R,[[0,0,x3,0,x2,x1],[0,-x3,0,x2,0,-x0],[x3,0,0,-x1,-x0,0],[-x2,x1,-x0,0,0,0]])
 B=L*H*L.transpose()
 assert B.adjugate()==QQ(b['kummer_fk_scale'])*F*vector(R,R.gens()).column()*vector(R,R.gens()).row()
 pairs=[(0,1),(0,2),(1,2),(0,3),(3,1),(2,3)]
 for i,(r,s) in enumerate(pairs):
    for j,(k,l) in enumerate(pairs):
        assert N[i,j]==-f6*(B[r,k]*B[s,l]-B[r,l]*B[s,k])
 report('Kummer quartic, 36 entries of N and odd model checked from H',flush=True)
 for (i,h),(f,v,k,q,a) in V.items():
    assert f.degree()==q.degree()==2 and f.is_homogeneous() and q.is_homogeneous()
    assert f*f-v*N*v==k*q*q+a*F and k
    assert (k/E[i]).is_square(), ("wrong divisor label",i,h)
 report('16 norm identities verified',flush=True)
 for p in prime_range(101,2053):
    if p in b['support']:continue
    D=R.change_ring(GF(p))
    if all(D.ideal(D(F),D(f),D(q)).dimension()==1 for f,_,k,q,a in V.values()):
        report('no common projective curve in F=E_i=q_i=0 mod',p,flush=True)
        break
 else:raise ValueError('common locus?')
 return F,N,V,p

if __name__=='__main__':
 if len(sys.argv)<2:raise SystemExit('usage: geometry.py file.json ...')
 for name in sys.argv[1:]:
    *_,p=curves(*setup(name))
    print("GEOMETRY-PASS",Path(name).name,"dimension prime",p,flush=True)
