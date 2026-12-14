"""Cross-check the 0.2084 state by two binomial translations.

This routine is independent of the factorial convolution in spectrum.compute.
It shares the certified thin-factor bound and Arb with the primary calculation.
Use python -m audit.shift from the repository root.
"""
import json
from time import monotonic
from math import comb
from flint import arb as A, arb_mat, arb_poly, ctx, __version__
from audit.spectrum import low_rank


def blocks(t, mu, sigma, p, n_in, n_out, progress=False):
    """sigma is the probability-width coefficient, c/sqrt(2)."""
    r = (1-t)/(1+t)
    a = 1-r
    T = t*a
    weights = [(-A((n-mu)**2)/(2*mu*sigma**2)).exp() for n in range(n_in)]
    multipliers = [pi/sum(weights[i::3]) for i,pi in enumerate((p,1-p))]
    v = [(w*multipliers[n%3]).sqrt() if n%3<2 else A(0)
         for n,w in enumerate(weights)]
    loss = arb_poly([1-T, T])
    gain = arb_poly([r, 1])
    diagonals = {}
    for d in range(min(n_in,n_out)):
        if progress and d % 200 == 0:
            print("difference", d, flush=True)
        m = n_out-d-1
        h = [A(1)]
        for k in range(1,max(n_in,n_out)-d):
            h.append(h[-1]*(k+d)/k)
        root = [z.sqrt() for z in h]
        choose = [A(comb(m,k)) for k in range(m+1)]
        common = a*(T*a).sqrt()**d
        for i in range(2):
            if (i+d)%3==2:
                continue
            # [x^k] F(1-T+Tx) implements loss.
            poly = arb_poly([v[n]*v[n+d]*root[n] if n%3==i else A(0)
                             for n in range(n_in-d)])(loss)
            # Reverse, translate by r, reverse again. Binomial scaling
            # changes choose(m-k,m-j) to choose(j,k).
            reflected = arb_poly([poly[k]*a**k*choose[k]/h[k]
                                  for k in reversed(range(m+1))])(gain)
            diagonals[i,d] = [reflected[m-j]*common*root[j]/choose[j]
                              for j in range(m+1)]

    def at(i,j,k,l):
        if j>l:
            return at(k,l,i,j)
        if l-j>=n_in or (i+l-j)%3!=k:
            return A(0)
        return diagonals[i,l-j][j]

    for c in range(3):
        J = list(range(c,n_out,3))
        K = [(i,j) for i in range(2) for j in range((c+i)%3,n_out,3)]
        yield arb_mat([[at(0,j,0,l)+at(1,j,1,l) for l in J] for j in J])
        yield arb_mat([[at(i,j,k,l) for k,l in K] for i,j in K])


def main():
    start = monotonic()
    ctx.prec = 752
    ctx.threads = 1
    levels = 1620
    data = (1-4*A(521)/7500, 800, A(39)/40, A(1)/2, 1888, levels)
    print("q=521/2500, binomial translations, 752 bits, cut=1e-202", flush=True)
    spec = [[], []]
    for index, matrix in enumerate(blocks(*data, progress=True)):
        # Reverse the basis to change the arithmetic path of the factorization.
        n = matrix.nrows()
        reversed_block = arb_mat([[matrix[n-1-i,n-1-j] for j in range(n)] for i in range(n)])
        spec[index%2].extend(low_rank(reversed_block, A("1e-202")))
    bounds = []
    for side, terms in enumerate(spec):
        deficit = (1-sum(terms)).upper()
        if not (0 < deficit < A(1)/10):
            raise ArithmeticError("Invalid trace deficit")
        entropy = sum(x*(1/x).log() for x in terms if x>0)
        upper = entropy + deficit*(A((1+side)*(levels+1))/deficit).log()
        bounds.append((entropy-deficit, upper))
        print("trace deficit <=",deficit.str(8),flush=True)
    lo = (bounds[0][0]-bounds[1][1])/A(2).log()
    hi = (bounds[0][1]-bounds[1][0])/A(2).log()
    print(json.dumps(dict(flint=__version__, precision=ctx.prec, q="521/2500",
                          lower=lo.str(22), upper=hi.str(22))), flush=True)
    print("Seconds:",round(monotonic()-start,1))
    if not (A("6.37e-189") < lo < hi < A("6.38e-189")):
        raise ArithmeticError("Inconclusive cross-check")


if __name__ == '__main__':
    main()
