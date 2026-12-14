"""Exact rational ledger. Optionally compare the pinned Zenodo archive without executing it."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from math import factorial
from pathlib import Path
import json
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
DIGEST = 'f61872e739b19f209efc51557436a4a6938481efdd6ded9db808c5d51e69e070'
T0, T1, Q = F('.7222'), F('.7219'), F('.208350005')
T2 = 1 - 4*Q/3
L, STEP = F('.00036'), F('1.75e-8')
UNIT, U = F('1e-188'), F('1e-195')

def require(test, name):
    if not test:
        raise ValueError(name)

def z(t):
    return (1-t)/(2*t)

def archived(path):
    with ZipFile(path) as a:
        require(sha256(Path(path).read_bytes()).hexdigest() == DIGEST, 'archive hash')
        sums = a.read('SHA256SUMS').decode().splitlines()
        for row in sums:
            d, name = row.split(maxsplit=1)
            require(sha256(a.read(name)).hexdigest()==d, 'file hash '+name)
        print(f'Archive and {len(sums)} manifest hashes verified')
        base = 'src/depol_1205/cert800/'
        for fn, row in load().items():
            data = a.read(base+fn)
            record = json.loads(data)
            require(sha256(data).hexdigest()==row['sha256'],fn)
            require(all(record[k]==v for k,v in row.items() if k!='sha256'),fn)
        old, new = [json.loads(a.read(base+x)) for x in
                    ('A_800_7222.out','rerun_n5_1210/A_800_7222_rerun.out')]
        old.pop('t'); new.pop('t')
        require(old==new, 'A record vs archived A rerun')
        require(a.read(base+'rerun_n5_1210/cert_A.py')==a.read('src/depol_1205/cert_A.py'),'producer')

def load():
    return json.loads((ROOT/'records.json').read_text())

def exp_sum(x,n):
    return sum(x**k/factorial(k) for k in range(n+1))

def overflow(t, D=1620):
    # Markov + completed square. Uses actual 2 mu c^2 = 1521 in probabilities.
    s = F('2.1')
    B = 1/(1-(s-1)*z(t))
    h = 1+t*(s-1)*B
    x,y,v = F('.7419'), F('.6972'), F('2.303')
    require(0 < B < F('1.3') and 1<h<exp_sum(y,10),'PGF')
    require(exp_sum(x,10)+x**11/(factorial(11)*(1-x/12)) < s,'ln s')
    require(exp_sum(v,12)>10, 'ln 10')
    require(1888*B*1521/1520 < 10**4,'prefactor')
    require(-D*x+800*y+F(1521,4)*y*y < -199*v,'leak exponent')

def check_records(rows):
    expected = {m+'_800_'+s+'.out' for m in 'AB' for s in ('7222','7219ctrl')}
    require(set(rows)==expected|{'rerun_n5_1210/A_800_7222_rerun.out'},'record set')
    for fn,row in rows.items():
        t = T0 if '7222' in fn else T1
        require(F(row['eta'])==t and Path(fn).name[0]==row['program'],'identity')
        require([row[k] for k in ('mu','c','q','Din','Dout','prec')]==
                ['800','0.975','0.5',1888,1620,686], 'comb')
        lo,hi = F(row['Ic_lower']), F(row['Ic_upper'])
        require(lo < hi,'endpoints')
        # One last-place pad, then Yu's flag correction and undo the decoder.
        lo = (lo-F('1e-227')-781*U)/UNIT
        hi = (hi+F('1e-227')+1560*U+784*U)/UNIT
        l,h = (F('2.12'),F('2.13')) if t==T0 else (F('-4.58'),F('-4.56'))
        require(l<lo<hi<h,'corrected sign '+fn)

def compare(q=Q, step=STEP):
    t = 1-4*q/3
    require(T1 < t < T0 and 0<step<L, 'channel order')
    require(z(T1) > (z(T0)+L)*T1/T0, 'loss slack')
    require(z(T0)+step+1 > (z(t)+1)*T0/t,'amplifier slack')

def polynomial(n=155, rho=20):
    a=1-T0
    w=(z(T0)+L)/(a+z(T0)+L)
    require(w < F('.411') and F('.411')**520 < F('2e-201'),'thermal tail')
    require(F('2e-201')*(201*4+3)<F('2e-198'),'tail cost')
    x,y=F('.19'),F('.0018')
    require(z(T0)+L/2-L*(rho+F(1,rho))/4 > x and L*(rho-F(1,rho))/4 < y, 'ellipse')
    require(y/(a+x)<F('.004') and 519*a*y/(x*(a+x))<F('2.92'), 'sector')
    require(F(2*10**6, (rho-1)*rho**n) < F('3e-197'),'Chebyshev error')
    require(F('3e-197')+F('2e-198')<U, 'combined error')

def radau(step=STEP,n=155):
    weight = ((n+1)//2)**2
    require(n%2 == 1 and 0<step<L, 'degree or interval')
    # Units of 10^-188 bits. Sup |p| variation <= 6.71 + 2e-7 < 6.8.
    bound = weight*(F('6.8')*step + 2*U/UNIT*L)/(L-step)
    require(bound<F('2.02') and F('2.12')-bound>F('.1'),'Radau budget')
    return bound

def finite():
    # Amplifier/loss dilation estimates in notes/finite.md.
    M=10**203
    require(F('.69') < T2-F('.03') < T2+F('.03') < F('.76'),'x')
    r=(1-T2)/(1+T2)
    require(F('.13') < r-F('.03') < r+F('.03') < F('.20'),'y')
    require(F('.69')*F('.13')>F('.08') and F('.69')*F('.8')>F('.5'),'counts')
    require(4*6*10000**3 < M, 'Hoeffding tail')
    require(F(2100**2,2)/F('.08') < 3*10**7,'falling factorial')
    require((4*12000**2+2*100000)*2 < 2*10**9, 'Hessian')
    require(3*10**9+10**9+2*10**0 < 10**10, 'state bound')
    eps=F(10**10,M)
    require(2*eps*(12+4*193+2) < F('2e-190'), 'Fannes')
    require((F('1e-189')-784*U-F('2e-190'))/M > F('7e-393'),'rate')

def direct(q, multiplier, k, lower, rate):
    t = 1 - 4*q/3
    r = (1-t)/(1+t)
    require(t == multiplier, 'Bloch multiplier')
    require(F('.69') < t-F('.03') < t+F('.03') < F('.76'), 'direct x')
    require(F('.13') < r-F('.03') < r+F('.03') < F('.20'), 'direct y')
    M = 10**(k+10)
    require(M >= 10**109 and 2*(1950+1)<2**12, 'size')
    cost = F(2*(12+4*k+2),10**k)
    require(rate*M + cost <= lower, 'direct rate')
    print(f'Direct rate budget passed at q={q}, given the spectral bound.')

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive',type=Path)
    args=parser.parse_args()
    direct(F('.2072'), F(1357,1875), 99, F('6e-96'), F('5e-205'))
    direct(F('.2084'), F(1354,1875), 193, F('6e-189'), F('5e-392'))
    direct(F('.2085'), F(361,500), 230, F('7e-227'), F('5e-467'))
    if args.archive:
        archived(args.archive)
    for t in (T0,T1,T2):
        overflow(t)
    check_records(load())
    compare(); polynomial()
    print('Corrected archived intervals and both Gaussian simulations pass')
    print('Radau loss / 10^-188 <=',radau(),'< 2.02')
    finite()
    print('Conditional on the two spectral inputs: q =',Q,'; Q > 7e-393')
    print('No 1080-dimensional eigenspectrum is recomputed by this checker.')

if __name__=='__main__':
    main()
