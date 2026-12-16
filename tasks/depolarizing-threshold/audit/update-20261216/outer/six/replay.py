"""Reproduce the fixed-ray checks in this folder with Python 3.12 and requirements.txt.

Run python -B replay.py for the fixed proofs, add records to repeat the two
stored numerical populations. Regenerate searches in a separate copy with
python -B islands.py and python -B seeded.py as those overwrite the npz files.

A label subspace J is a sorted binary span. Its cosets have representatives
r with r=min(r xor J). They form a complementary span. For an input with
coefficients x on J, and a transition v on h xor J, take columns at r xor J
and rows at r xor h xor J. Entry (i,k) of C(v) in that block equals
sum over y in J of H_{h+i+k}(r+y) v_{i+y} conj(x_{k+y}), with binary sums.
Here H is the signed probability of a Pauli coset. The same formula at h=0
with v=x gives rho_r. For each h,r solve
    rho_{r+h} Y + Y rho_r = C(v)_{h,r}.
The sum over r of C^*Y is the h block of F. The exact code scales Phi by
D=(3 den(q))^6. The computed F is D times the desired F. Scaling x cancels.
Real symmetric matrices suffice for real data and apply to complex tests.
For complex data we use the real lift [Re -Im; Im Re] on all equations.

At a negative endpoint, in the designated h sector every single-coordinate
deletion of I/2-F is positive definite. The full block has a negative
principal minor. For the complex lift that minor omits just one imaginary
coordinate. Other sectors pass, removing only the known kernel x (and ix)
from the h=0 block. Therefore every violating v has all |J| coordinates in
that sector nonzero in this graph basis. At an upper endpoint all directions
pass. An additional direct integer lower check works on physical matrix
units and does not use this decomposition.

The fixed 4- and 8-label inputs have exactly 4 and 3 independent Pauli
stabilizers, respectively. A Pauli acts as a signed graph-label translation
up to a global phase. A nonzero translation pairs all equal magnitudes and
is impossible here because the set attaining the maximum has odd size.
The remaining diagonal characters must be constant on the full support J.

For near.py, J=(0,3,5,6,56,59,61,62), h=1, graph zero. Consider the
normalization of (2,2,2,2z,1,1,1,z+delta) in this basis. At z=z_star and
delta=0 it is locally unitarily equivalent to the critical triple tensored
with (2 |000> + |111>)/sqrt(5). Use the three-use enclosure
|z_star-.09639629766787|<2e-12 and the strict violation approaching q3 from
below in the four-use manuscript, section 2. At q=.22139 the exact code
proves H=I/2+uu*/2-F > 4e-6 I on all sectors except h=1 and on every single
coordinate deletion there, at the decimal center z and delta=0.

For a differentiable normalized ray u at this q, C(v)=Phi(vu*) contracts
in Hilbert-Schmidt norm and ||dC|| <= ||du||. Also ||dA|| <= 4 ||du||.
By Schwarz, ||C*W||^2 = ||Phi(W)u||^2 <= tr(rho W*W) <= <W,A W>, so F<=I.
The all-replacement term gives ||A^-1||<=50000. Hence ||A^-1 C||<=224.
Differentiate F=C* A^-1 C and use ||d(uu*/2)||<=||du|| to obtain
||dH|| <= (2*224 + 4*224^2 + 1) ||du|| < 202000 ||du||.
Change z along the straight segment to z_star and take 0<delta<1e-12.
The normalized path has length <1e-11, by differentiating normalization
and bounding the unnormalized norm below by 1. The strict margin persists.
Every fixed R(u,v) is nonincreasing with noise by Schwarz, so this also
holds above .22139. The correction uu*/2 can be removed since Fu=u/2 and
removing a coordinate in h=1 never removes any part of u.

For each q in [.22139,q3), strict violation at delta=0 follows by padding
the critical three-use operator and monotonicity. By continuity choose a
sufficiently small delta>0 (allowed to depend on q) to keep it. The cut
separating the two triples now has rank two. All other cuts were already
entangled and remain so for small delta. Thus for every such q there exists
a genuinely six-site entangled input requiring all eight transition
coordinates in this basis. This is not a violation at q3 or above it.
"""
import sys,subprocess
from pathlib import Path
if not __debug__:raise SystemExit('enable assertions')
if __name__=='__main__':
    todo=['blocks','exact_outer','eight','near','direct']
    if sys.argv[1:]==['records']:todo+=['review']
    elif sys.argv[1:]:raise SystemExit('Use no options or records')
    for s in todo:
        print(s,flush=True)
        subprocess.run([sys.executable,'-B',s+'.py'],cwd=Path(__file__).parent,check=True)
    print('PASS requested steps')
