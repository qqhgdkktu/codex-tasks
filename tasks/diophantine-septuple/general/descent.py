"""Independent elementary 2-descent bounds. All arithmetic here is rational."""
from factors import Q,curves,primes,require,prod,columns,combinations,Path,sys,json

def padded_support(n):
    n=abs(n)
    require(n>0,'zero discriminant')
    for p in primes(500):
        if n%p==0:
            yield p
            while n%p==0:n//=p
    require(n==1,('unsupported prime factor',n))

def local(z,p):
    require(z!=0,'zero class')
    z=Q(z)
    if p==-1:return int(z<0)
    n=z.numerator*z.denominator
    bit=0
    while n%p==0:
        n//=p
        bit ^= 1
    if p==2:
        # odd units 1,3,5,7 map to the two binary coordinates of (n-1)/2 mod 4.
        return (bit<<2)+(n%8)//2
    return (bit<<1)+int(pow(n%p,(p-1)//2,p)==p-1)

def reduce(x,B):
    for i in sorted(B,reverse=True):
        if x>>i&1:x^=B[i]
    return x

def put(B,x):
    y=reduce(x,B)
    if y:B[y.bit_length()-1]=y

def locspace(e,p):
    d=1 if p==-1 else (3 if p==2 else 2)
    B={}
    for x in e:
        r=columns(e,(x,Q(0)))
        put(B,local(r[0],p)+ (local(r[1],p)<<d))
    if p>0 and len(B)<d:
        def valuation(x):
            n,t=x.numerator,0
            while n%p==0:
                t+=1
                n//=p
            n=x.denominator
            while n%p==0:
                t-=1
                n//=p
            return t
        vals=[valuation(a-b) for a,b in combinations(e,2)]
        for i in range(min(vals)-1,max(vals)+5):
            scale=Q(p)**i
            for z in range(1,min(48,p if p>2 else 16)):
                if z%p==0:continue
                for a in e:
                    x=a+z*scale
                    y2=prod(x-v for v in e)
                    if y2==0 or local(y2,p):continue
                    put(B,local(x-e[0],p)+(local(x-e[1],p)<<d))
                    if len(B)==d:return B
    require(len(B)==d,('local basis',p,B,d))
    return B

def bound(e,support=padded_support):
    # Translation does not change the classes. Shift one root to zero.
    e=tuple(z-e[2] for z in e)
    S={-1,2}
    for a,b in combinations(e,2):
        t=a-b
        S.update(support(t.numerator*t.denominator))
    matrix=[0]*(2*len(S))
    for p in sorted(S):
        d=1 if p==-1 else (3 if p==2 else 2)
        B=locspace(e,p)
        for j,s in enumerate(sorted(S)):
            for k in (0,1):
                i=2*j+k
                matrix[i]=(matrix[i]<<(2*d))+reduce(local(s,p)<<(k*d),B)
    R={}
    for col in matrix:put(R,col)
    return 2*len(S)-len(R)-2

def main(path):
    records=json.loads(Path(path).read_text())
    total=0
    for name,e,pts in curves():
        r=bound(e)
        given=records[name]['lower']
        require(r>=given,'inconsistent bounds')
        print(name,given,r,flush=True)
        total+=r
    print('sum of upper bounds',total)
if __name__=='__main__':main(sys.argv[1])
