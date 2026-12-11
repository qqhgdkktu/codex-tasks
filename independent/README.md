# Independent checks of the rank and height calculations

These checks use separate implementations of the arithmetic in
[the Konavle bound](../families/), [the four-entry obstruction](../obstruction/),
and [the search for seventh entries](../height/).
They read the published certificates and tables. They do not import the primary
implementations. They test finite parts of the arguments and make no claim
about unrestricted rational Diophantine septuples.

Run from the repository root with Python 3.10 or later and a C++17 compiler.
The extension check requires signed 128-bit integers (GCC or Clang).
Keep Python and C++ assertions enabled. No third-party packages are required.

```sh
mkdir -p build
python3 independent/basis.py
python3 independent/rank.py
c++ -O3 -std=c++17 independent/grid.cpp -o build/direct-grid
python3 independent/grid.py build/direct-grid
c++ -O3 -std=c++17 independent/extensions.cpp -o build/direct-extensions
python3 independent/extensions.py build/direct-extensions
```

## Konavle basis

[basis.py](basis.py) checks the two residue lists at 256 using all
primitive pairs of squared residues. It tests the common roots of both
duplication polynomials directly modulo the four prime powers. For the group
calculation it changes coordinates to $z=X-8$ and works on

$$
y^2=z^3-1596z-12256.
$$

Five abscissa-only duplications give weighted bit lengths 3,231, 1,969
and 1,346. The resulting Gram bounds are $1681/2048$ and $8626/2048$.
In the saturation box $|N|,32b^2\le 2^{14}$ for $X=N/b^2$, the scan
finds 115 affine points with 58 distinct abscissas. It recovers both
signs with coefficients of magnitude at most three and optional translation
by the point of order two. It also checks the parameter at all eight boundary
vectors and their translates. The reason this box is sufficient is in
[the height argument](../families/README.md#3-why-the-basis-is-complete).

## Direct three-dimensional sieve

[grid.py](grid.py) reads [the prime list](../families/primes.json),
checks the sequence of multipliers, and compares the entire output trace.
[grid.cpp](grid.cpp) checks primality, the reduction of each generator,
and annihilation by the new modulus. It tests lifts directly by adding
points. In the first phase it stores all multiples of the three individual
generators. The surviving counts are

```text
8  64  512  7400  88898  140688  37724  1232  72  24
```

The projection at 55,440 gives the same eight representatives as the primary
calculation. For a vector $v$ representing one of them, each subsequent
stage tests the points

$$
S_v+[i]MP+[j]MQ+[k]MR,\qquad 0\le i,j,k<q.
$$

It computes prefix sums once and visits every triple. A lift is rejected
as soon as one witness prime gives a nonsquare. Each chart with an
unusable denominator is handled as in the [main proof](../families/).
No discrete logarithms, subgroup indices, or bit masks are needed.
Across the 29 second-phase steps, the program visits 162,672,472 triples
including the origin for each representative. Each representative has
exactly one surviving lift per step, the origin. Both phases together use
736 distinct primes. The final modulus is

```text
240351519614380561620221595159598561376792031676810394160
```

The eight classes still contain infinitely many coefficient vectors.

## Split descent

[rank.py](rank.py) uses the classes of $x$ and $x+m^2$ on the model
$y^2=x(x+m^2)(x+n^2)$. It specializes the odd-prime constraints of
[the descent proof](../obstruction/README.md#4-how-the-rank-zero-certificates-work)
according to which of $m,n,m^2-n^2$ is divisible by the prime.

At 2 it probes $4x$ near each scaled root. A nonzero product of the
three differences is a local square exactly when the three square classes
sum to zero. Each such sample gives an actual point over $\mathbb Q_2$.
The program stops at eight distinct images and fails if it cannot find
that many. Three auxiliary variables express the image in a basis.
The resulting system is reduced by column-by-column elimination over
$\mathbb F_2$.

Why are eight enough? Put $G=E(\mathbb Q_2)$. The formal group gives a
finite-index subgroup $U$ isomorphic to the additive group $\mathbb Z_2$,
as in [these notes on elliptic curves and modular forms, p. 42](https://www.math.columbia.edu/~woodbury/research/ecnotes.pdf#page=42).
Hence $[U:2U]=2$, and the four rational points killed by two have trivial
intersection with $U$ except for the identity. The induced map
$G/U\to 2G/2U$ has kernel of order four. Thus
$[G:2G]=2[G:U]/([G:U]/4)=8$. The split descent map kills doubles,
so eight distinct images exhaust its local image. This gives a separate
way to check the dyadic calculation.

The program compares all 1,146 excluded ratios among 3,043 inputs and
every entry of the 1,000-row symmetric table. For the latter it enumerates
the possible square denominators and smaller square roots directly.
There are 136 zero bounds in that table. A positive upper bound leaves
the rank undetermined by this test.

## Seventh entries of height at most $10^{12}$

[extensions.py](extensions.py) reads the [signed sextuples](../height/census-5000.txt)
and pairs them by simultaneous negation. [extensions.cpp](extensions.cpp)
tests one of each pair. The two programs share the input census with
the primary calculation. This check does not establish that the census
is complete.

Use the same [local denominator conditions](../height/README.md#1-sieve-denominator-classes)
for $y=n/(Dm^2)$ in lowest terms with $D$ squarefree. Each prime dividing
$D$ must divide the numerator or denominator of **every** known entry.
Indeed an entry of valuation zero at that prime would make $1+xy$ have
negative odd valuation. Thus the program starts from the common divisor
of all six numerator-denominator products.

Write $B$ for the height cutoff. For each candidate pivot $A/b$, write
$bD=CR^2$ with $C$ squarefree. The symbol $R$ here denotes the square part's
root. A square for this pair implies

$$
An=C(t^2-R^2m^2), \qquad 0\le t\le
\left\lfloor\sqrt{(b+|A|)B/C}\right\rfloor.
$$

Choose the pivot with the smallest upper bound. For each auxiliary prime
$p$ coprime to $ADm$, enumerate $j=t/m$ modulo $p$ and compute
$z=C(j^2-R^2)/A$. This is $n/m^2$ modulo $p$. Each known entry $a/b'$
requires $b'D(b'D+az)$ to be a square residue, allowing zero. Combine
the allowed $j$ by summing Chinese remainder idempotents. Stop once the
modulus exceeds the full upper bound on $t$. Then each residue multiplied
by $m$ gives at most one candidate $t$. Recover $n$ by exact division
and test all six pairs and the domain conditions.

The check omits the primary program's compulsory numerator factors,
prime-power sign congruences, and tighter real inequalities. It uses
64-bit integers for the sieve and signed 128-bit integers for final
square tests. The known numerators and denominators have magnitude at most
5,000, so $D\le 5000^2$, $t\le 10^8$, and $m\le 10^6$.
The CRT modulus is at most $257\cdot10^8$.
Both $Ct^2$ and $CR^2m^2$ are at most $10^{16}$. The final square test
has magnitude at most $2(5000\cdot10^{12})^2$. Initial square-root
estimates are corrected using exact integer comparisons.

For the 36 bases the run checked 805,229 denominator cases after local
sieving. There were 43,768,458 candidates for $t$ after the auxiliary
residue tests and 7,354,634 integer numerators before the remaining checks.
No extension survived. As a positive control the program removes each of
the six entries from each base in turn. It recovers all 216 removed entries
at the smaller cutoff 5,000.
