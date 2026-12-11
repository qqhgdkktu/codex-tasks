# A height gap for the anchors −1 and 1

**Result.** In a rational Diophantine septuple containing both $-1$ and $1$,
at least two of the other five entries must have height **strictly greater
than** $10^{14}$. Height means the maximum of the absolute numerator and
positive denominator in lowest terms. This is a finite computation followed
by an elementary implication. No assumption is made on the heights of the
other two entries.

The zero square $1+(-1)\cdot1=0$ is allowed. Only this specific pair of
anchors is treated here. A general pair $a,-1/a$ does not reduce to this
case by changing scale: that operation changes other square conditions.

## Enumerating the vertices

A common neighbor $x$ has $1+x$ and $1-x$ rational squares. Excluding the
two anchors and zero gives $0<|x|<1$. Write $|x|=A/B$ in lowest terms.
Since both fractions $(B\pm A)/B$ are reduced, $B=k^2$ and
$B+A=r^2$, $B-A=s^2$ for positive integers $r>s$. They are coprime
and odd: an odd common prime would divide $A,B$, and if both were even
then $B=(r^2+s^2)/2$ would be even along with $A$.

The primitive right triangle with legs $(r+s)/2,(r-s)/2$ and hypotenuse
$k$ gives the unique parametrization

$$
k=m^2+n^2,\qquad |x|=\frac{4mn(m^2-n^2)}{(m^2+n^2)^2},
\qquad m>n>0,\quad \gcd(m,n)=1,\quad m+n\text{ odd}.
$$

Indeed the legs in some order are $m^2-n^2,2mn$, and $A$ is twice their
product. Conversely the two integer squares are
$(m^2-n^2\pm2mn)^2$. No prime of the odd hypotenuse divides either leg.
Thus the fraction is reduced, and the cutoff is exactly $k\le10^7$.

## Checking pairs

Write $x=A/B>0$ and $|y|=C/D$. For different magnitudes test both
$BD+AC$ and $BD-AC$ for being integer squares, since $BD$ is a square.
The test for $x,-x$ always succeeds by $1-x^2=(1+x)(1-x)$.

[pairs.cpp](pairs.cpp) packs the possible partners into bit masks. For
each odd prime it retains $y$ when $1+xy$ is a square residue, including
zero. This is necessary at every prime not dividing $BD$. The default
primes are all 3 modulo 4 and cannot divide either hypotenuse. In the
alternate build a nonunit denominator receives a zero placeholder that
retains every partner at that prime. Intersect the masks, then perform
an integer binary square-root test on **every** survivor. The implementation
permits $k\le10^8$, so $BD\pm AC<2\cdot10^{32}$ fits in 128 bits, and
$2^{57}$ is a strict upper bound on the root.

The [edge list](edges-10000000.txt) contains the four signed integers
`A B ±C D` for one representative under simultaneous negation, with the
magnitudes ordered by denominator and then numerator. Opposite pairs
are implicit. [check.py](check.py) checks every row with rational
arithmetic, adds the reflected edges and opposite pairs, and intersects
neighbor sets. An omitted vertex can be adjacent only to its own negative
and cannot belong to a triangle. Completeness of the list relies on
running the C++ enumeration, not just validating the recorded hits.

| Count at the inclusive cutoff | Value |
|---|---:|
| Positive magnitudes | 1,591,579 |
| Signed vertices | 3,183,158 |
| Pair tests before sieving, up to simultaneous negation, different magnitudes | 2,533,122,121,662 |
| Surviving tests in the default build | 14,986,133 |
| Successful signed representatives of different magnitudes | 5,343 |
| Edges with both signs and opposite pairs restored | 1,602,265 |
| Triangles, counting both signs | 2,198 |
| Triangles with nonzero $x+y+z+xyz$ | 0 |

## From triangles to the height gap

Every triangle in this graph satisfies $x+y+z+xyz=0$. One example is
$(-50160/58081,35880/72361,14280/22201)$. For given $x,y$ this fixes
$z=-(x+y)/(1+xy)$, since $|xy|<1$. Hence two triangles cannot share
an edge, and the graph has no clique on four vertices. Of the five extra
entries of any septuple, at most three can lie in the graph.
[Lean](../formal/Septuple.lean) checks the general uniqueness implication.
It does not certify the C++ enumeration.

For the parametrization, regular triangles and earlier smaller experiments,
see the [rStation discussion on product-minus-one pairs](https://rstation.ai/r/diophantine_septuple/posts/1).
The separate [rank test](../obstruction/) also rules out all fifth entries
for some specific opposite pairs without any height bound.

## Reproduce from the repository root

Use GCC or Clang with C++17 and unsigned 128-bit integers, plus Python 3.10+.
A quick test scans all fractions through denominator 625 and compares every
signed pair through $k=13{,}000$ at selected cutoffs including a block boundary.

```sh
mkdir -p build
c++ -O3 -std=c++17 anchors/pairs.cpp -o build/pairs
python3 anchors/check.py --test build/pairs --edges anchors/edges-10000000.txt
build/pairs 10000000 > build/edges.txt
cmp anchors/edges-10000000.txt build/edges.txt

# Cross-check with disjoint prime moduli, different blocks and a second numerator formula.
c++ -O3 -std=c++17 -DSECOND_PASS anchors/pairs.cpp -o build/alternate
build/alternate 10000000 > build/alternate.txt
LC_ALL=C sort build/edges.txt > build/primary-sorted.txt
LC_ALL=C sort build/alternate.txt > build/alternate-sorted.txt
cmp build/primary-sorted.txt build/alternate-sorted.txt
```
