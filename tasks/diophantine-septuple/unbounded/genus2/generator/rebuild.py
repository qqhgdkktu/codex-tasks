"""Rebuild one certificate. See README for the generator provenance and changes.
Run from any directory with Sage's Python. The output folder must be fresh.
"""
from pathlib import Path
import csv, json
import sys
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'vendor'))
from fractions import Fraction as Q
import functools,math,time
import cypari2
from ctpairing import arith as ar,covers as co,curve,descent,matrix as mat,torsion,certify,local
p=cypari2.Pari()
p.allocatemem(128*1024**2,1024*1024**2,silent=True)
start=time.monotonic()
def log(*x):print(f'{time.monotonic()-start:6.2f}',*x,flush=True)
@functools.lru_cache(None)
def fastfac(n):
    n=abs(int(n))
    if n==0:raise ValueError(n)
    out={}
    for q in sorted(small):
        if q>n:break
        while n%q==0:
            n//=q; out[q]=out.get(q,0)+1
    if n>1:
        if n.bit_length()>320: log('factor',n.bit_length())
        fac=p.factorint(n)
        assert all(p.isprime(q) for q in fac[0])
        out.update((int(q),int(r)) for q,r in zip(fac[0],fac[1]))
        small.update(out)
    return out
small={2,3,5,7}
for mod in (ar,co,curve,descent,mat,torsion,certify,local):
    if hasattr(mod,'factorint_exact'): mod.factorint_exact=fastfac

def split(G,wanted):
    D=[ar._sqfree_and_root_q(G[i][i]) for i in range(6)]
    F=p.matdiagonal([v for v,r in D])
    L=p.matid(6); E=[]; H=[]
    for n in (6,4,2):
        A=L.mattranspose()*F*L
        e=p.qfsolve(A)
        if e.type()=='t_MAT': e=e[0]
        assert e.type()=='t_COL'
        e=e/e.content()
        r=e.mattranspose()*A
        assert (r*e)[0]==0
        h,u=r.mathnf(1)
        w=u[n-1]
        d=(r*w)[0]
        assert d==h[0,0]!=0
        # Improve the Bezout partner modulo the kernel.
        K=p.matkerint(r)
        B=K.mattranspose()*K
        a=p.round(p.matsolve(B,K.mattranspose()*w))
        w=w-K*a
        assert (r*w)[0]==d
        s=w.mattranspose()*A
        f=(w-e*((s*w)[0]/(2*d)))/d
        E.append(L*e);H.append(L*f)
        if n>2: L=L*p.matkerint(p.Mat(p([A*e,A*w])).mattranspose())
    U=p.Mat(p(E+H[::-1]))
    B=[[Q(str(U[i,j]))/D[i][1] for j in range(6)] for i in range(6)]
    if co.mat_det(B)==-wanted:
        for i in range(6):B[i][2],B[i][3]=B[i][3],B[i][2]
    assert co.mat_det(B)==wanted and co.qform_transform(G,B)==co.fixed_G_matrix()
    return B
co.standardise_quadratic_form=split
def gram(G,delta=Q(99,100)):
    n=len(G)
    d=math.lcm(*(x.denominator for r in G for x in r))
    A=p.matrix(n,n,[int(x*d) for r in G for x in r])
    assert p.qfsign(A)[0]==n
    U=p.qflllgram(A,1)
    assert abs(p.matdet(U))==1
    return [[int(U[i,j]) for i in range(n)] for j in range(n)]
co.lll_gram=gram
ar.lll_gram=gram

if __name__=='__main__':
    if not __debug__: raise RuntimeError("Enable assertions.")
    if len(sys.argv)!=3: raise SystemExit('usage: rebuild.py ID NEW_FOLDER')
    tag,dest=sys.argv[1:]
    special=tag=='S3457-reversed'
    if special:tag='S3457'
    row,=[r for r in csv.DictReader(open(ROOT.parent/'manifest.csv')) if r['id']==tag]
    t,=[w['T'] for w in json.loads((ROOT.parent/'jets.json').read_text()) if w['id']==tag]
    T=[Q(t[int(i)-1]) for i in row['sequence']]
    if special:T.reverse()
    seed=int(row['seed'])
    prec={1:2048,42:4096,3:4096,5:8192}[seed]
    dest=Path(dest)
    dest.mkdir(parents=True,exist_ok=False)
    out=dest/('reverse_cert.json' if special else row['certificate'])
    C=curve.CurveModel.from_sextuple(T)
    log('model',C.bad_primes_quintic())
    Tor=torsion.compute_torsion_data(C)
    log('torsion',Tor.torsion_order)
    S=descent.compute_selmer(C,seed=seed)
    log('Selmer',S.dim,S.bound,S.complete)
    R=mat.compute_pairing_matrix(C,Tor,S,prec_bits_real=prec)
    log(R.status,R.quotient_matrix,R.support,R.min_stability_bits)
    assert S.dim==int(row['selmer_dimension'])
    assert R.rank_upper==(3 if row['result']=='open' else 1)
    if S.dim==7: assert R.quotient_matrix[1][2]==int(row['pairing_sign'])
    print(certify.write_certificate(R,out,seed=seed))
