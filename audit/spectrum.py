"""Interval calculation for finite Fock combs; requires python-flint 0.9.0.

Uses a PSD Ritz lower spectrum and total trace deficit. No eigenvector
returned by the approximate solver is trusted. See notes/spectrum.md.
"""
import json
from time import monotonic
from flint import arb_poly, arb as R, arb_mat as Mat, acb_mat, ctx, __version__
from math import factorial

def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)

def offdiag_norm(M, subtract_identity=False):
    return sum(((M[i,j] - (1 if i == j else 0)).abs_upper() ** 2
                for i in range(M.nrows()) for j in range(M.ncols())
                if subtract_identity or i != j), R(0)).sqrt().upper()

def ritz(M, cut):
    vals, vecs = acb_mat(M.mid()).eig(right=True, algorithm="approx")
    ids = [i for i, v in enumerate(vals) if v.real > cut]
    r = len(ids)
    check(r > 0, "Empty basis")
    V = Mat([[vecs[i,j].real.mid() for j in ids] for i in range(M.nrows())])
    for j in range(r):
        norm = sum((V[i,j]**2 for i in range(M.nrows())), R(0)).sqrt()
        for i in range(M.nrows()):
            V[i,j] = (V[i,j]/norm).mid()
    for _ in range(10):
        gram = V.transpose()*V
        err = offdiag_norm(gram, True)
        if err < cut:
            break
        check(err < R('0.9'), 'Dependent eigenvectors')
        for i in range(r):
            gram[i,i] -= 3
        V = (V * gram * R('-0.5')).mid()
    else:
        raise ArithmeticError("Gram refinement failed")
    H = V.transpose()*M*V
    rad = offdiag_norm(H)
    low = [max(R(0), ((H[i,i] - rad)/(1+err)).lower()) for i in range(r)]
    print(f"dimension={M.nrows()}, retained={r}, gram<={err.str(6)}, residual<={rad.str(6)}",flush=True)
    return low

def low_rank(M, cut):
    """Approximate with a thin Gram factor, then certify its residual from scratch."""
    n = M.nrows()
    rows = [[] for _ in range(n)]
    diag = [M[i,i].mid() for i in range(n)]
    for _ in range(n):
        k = max(range(n), key=diag.__getitem__)
        if diag[k] < cut:
            break
        denom = diag[k].sqrt()
        prev = rows[k].copy()
        for i in range(n):
            col = ((M[i,k].mid()-sum((a*b for a,b in zip(rows[i],prev)),R(0)))/denom).mid()
            rows[i].append(col)
            diag[i] = (diag[i]-col*col).mid()
    check(rows[0], 'Empty factor')
    A = Mat(rows)
    E = M - A*A.transpose()
    bound = sum((E[i,j].abs_upper()**2 for i in range(n) for j in range(n)),R(0)).sqrt().upper()
    print(f"dimension={n}, factor rank={A.ncols()}, residual<={bound.str(6)}",flush=True)
    values = ritz(A.transpose()*A, cut*1000)
    return [max(R(0),(x-bound).lower()) for x in values]

def compute(t, mu, width, prior, N, D, cut, method=ritz, poly=False):
    # width is Henry's c, amplitude proportional to exp[-(n-mu)^2/(2 mu c^2)].
    # Work in each fixed output offset. No terms beyond N or D can feed back.
    T = 2*t*t/(1+t)
    inv = 2*t/(1+t)
    r = 1-inv
    f = [R(factorial(i)).sqrt() for i in range(max(N,D))]
    env = [(-((i-mu)**2)/(2*mu*width**2)).exp() for i in range(N)]
    scales = [(p/sum(v**2 for v in env[a::3])).sqrt() for a,p in enumerate([prior,1-prior])]
    a = [v*f[i]*scales[i%3] if i%3 != 2 else R(0) for i,v in enumerate(env)]
    # For offset d>=0 and logical index i, the right logical index is (i+d) mod 3.
    loss = [(1-T)**i/factorial(i) for i in range(N)]
    amp = [r**i/factorial(i) for i in range(D)]
    p = [(T*inv).sqrt()**i for i in range(2*N)]
    out = {}
    if poly:
        poly_loss, poly_amp = arb_poly(loss), arb_poly(amp)
        fact = [R(factorial(i)) for i in range(N)]
    for i in range(2):
        for d in range(min(D,N)):
            if (i+d)%3 == 2:
                continue
            if poly:
                v = arb_poly([a[j]*a[j+d] if j%3==i else R(0)
                              for j in reversed(range(N-d))])*poly_loss
                m = arb_poly([v[N-d-1-k]*inv*p[2*k+d]/(fact[k]*fact[k+d])
                              for k in range(min(N,D)-d)])*poly_amp
                out[i,d] = [f[j]*f[j+d]*m[j] for j in range(D-d)]
                if d%200==0:
                    print(f"offset {i}/{d}",flush=True)
                continue
            L = []
            for k in range(min(N,D)-d):
                s = sum((a[j]*a[j+d]*loss[j-k] for j in range(k+(i-k)%3,N-d,3)), R(0))
                L.append(s*inv*p[2*k+d]/(factorial(k)*factorial(k+d)))
            out[i,d] = [f[j]*f[j+d]*sum((amp[j-k]*L[k] for k in range(min(j+1,len(L)))),R(0))
                        for j in range(D-d)]
    def elt(i,j,k,l):
        if j>l:
            return elt(k,l,i,j)
        if l-j>=N or (i+l-j)%3 != k:
            return R(0)
        return out[i,l-j][j]
    print("Channel formed.", flush=True)
    ls = [[],[]]
    for c in range(3):
        J = list(range(c,D,3))
        K = [(i,j) for i in range(2) for j in range((c+i)%3,D,3)]
        B = Mat([[elt(0,j,0,l)+elt(1,j,1,l) for l in J] for j in J])
        RB = Mat([[elt(i,j,k,l) for k,l in K] for i,j in K])
        for z,M in enumerate([B,RB]):
            ls[z].extend(method(M,cut))
    intervals = []
    for z, spec in enumerate(ls):
        deficit = (1-sum(spec, R(0))).upper()
        check(0 < deficit and deficit < R('0.1'), "Invalid deficit")
        entropy = -sum((x*x.log() for x in spec if x>0), R(0))/R(2).log()
        d = (1+z)*(D+1)
        err = deficit*(R(d)/deficit).log()/R(2).log()
        # sum eta(lambda_i)-eta(l_i) in [-delta/ln2,delta log2(d/delta)].
        intervals.append(entropy + R(0,err.upper()))
        print("trace deficit <=",deficit.str(8),flush=True)
    return intervals[0]-intervals[1]

if __name__ == '__main__':
    from argparse import ArgumentParser
    parser = ArgumentParser()
    parser.add_argument("--case",choices=("2055","2072","2084","2085"),default="2055")
    case = parser.parse_args().case
    start = monotonic()
    if case == "2085":
        ctx.prec = 864
        q = "417/2000"
        value = compute(R(361)/500, R(960), R(97)/100*R(2).sqrt(), R(1)/2, 2100, 1950, R('1e-242'), low_rank, True)
        lower,upper = R(0),R('1e-215')
    elif case == "2084":
        ctx.prec = 736
        q = "521/2500"
        value = compute(R(1354)/1875, R(800), R(39)/40*R(2).sqrt(), R(1)/2, 1888, 1620, R('1e-201'), low_rank, True)
        lower,upper = R(0),R('1e-186')
    elif case == "2072":
        ctx.prec = 448
        q = "259/1250"
        value = compute(R(1357)/1875, R(410), R(7)/5, R(21)/40, 861, 864, R('1e-112'), low_rank)
        lower,upper = R('6e-96'),R('7e-96')
    else:
        ctx.prec = 256
        q = "411/2000"
        value = compute(R(726)/1000, R(210), R(152)/100, R(21)/40, 454, 453, R('1e-57'))
        lower,upper = R('3e-44'),R('4e-44')
    print(json.dumps(dict(flint=__version__, precision=ctx.prec, q=q,
                          Ic=value.str(32), positive=bool(value>0))),flush=True)
    print("Seconds:",round(monotonic()-start,1))
    check(value > lower and value < upper, "No tight positive certificate")
