# A bounded search on the S3457 two-coverings

**Result.** In the 96 models specified in [models.json](models.json), the
Kummer quartic has no rational point of projective height at most 1,024.
In the same models there is no candidate for a rational lift of height at
most 2,048. The three representatives $\varepsilon_1$, $\varepsilon_2$ and
$\varepsilon_1+\varepsilon_2$ were tested to 4,096 on the quartic and to 8,192 for a lift. No new rational
divisor class was found. This finite search leaves the rank of the Jacobian
undetermined.

Here height is $\max_i |z_i|$ for a primitive integral vector representing
$[z_0:z_1:z_2:z_3]$ in the **specified model**. It depends on the basis.
It is neither the height of the seventh number nor the canonical height
of a divisor. The calculations give no uniform upper bound for the height
of a generator.

## Which classes are represented?

Use the basis of the S3457 `fast_cert.json` in the order
$T_1,T_2,T_3,T_4,D_0,\varepsilon_1,\varepsilon_2$. Number the bits from
zero at the low end. The first five classes span the known subspace,
including rational two-torsion. The masks 32 to 127 are its complement
in the seven-dimensional space from the descent. These 96 elements form
three nonzero cosets of 32 elements each. The independent square-class
test checks every nonempty product of the seven columns.

The stored `fast_cert_data.json` and `reverse_cert_data.json` both use
$\varepsilon_1$ on the left. To compare coordinates in the two orders,
append a sixth entry 1, reverse the six entries, and divide by the new
last entry. This represents the same degree-zero evaluation after changing
the reference branch point. The equality is checked modulo squares. The
class $\varepsilon_2$ is built separately, as mask 64.

A rational point of a covering would have a rational Kummer image.
The reverse implication requires additional equations. In the model
used here the six odd coordinates have products given by the matrix
$N=-f_6\bigwedge^2 B$, where $B=\Lambda H\Lambda^t$ as in
[verify_charts.py](verify_charts.py). In particular all its diagonal
entries must be rational squares, allowing zero. The program uses only
this necessary test and the quartic equation. Passing the test alone would
not certify a lift, a rational divisor class, or independence.

The accompanying Sage check reconstructs the six eigenlines of $GH$,
where $G$ is antidiagonal. It checks the Selmer labels through the ratios
of their quadratic weights, the quartic from $\operatorname{adj}(B)$,
and the six diagonal minors. It rescales each rational minor by the square
of a common denominator and checks the SHA-256 digest of every input.
The geometric convention is that of the accompanying genus-two
certificate generator. The search does not independently prove the
global Selmer bound.

## Enumeration

| Models | Height | Necessary conditions | Survivors |
| --- | ---: | --- | ---: |
| 96 primary models | 1,024 | Quartic | 0 |
| 96 primary models | 2,048 | Quartic and six square diagonals | 0 |
| 96 transformed models | 1,024 | Quartic | 0 |
| Masks 32, 64 and 96, plus the reversed model of 32 | 4,096 | Quartic | 0 |
| Masks 32, 64 and 96, plus the reversed model of 32 | 8,192 | Quartic and six square diagonals | 0 |

For each prime the sieve enumerates projective residues after normalizing
the first nonzero coordinate. It also retains the zero vector as a possible
residue. Homogeneity of degree four preserves the square test. For a fixed
first pair, a bit records whether a third coordinate admits any fourth
coordinate modulo that prime. Intersecting these masks rules out triples.
For every remaining triple the program tests every fourth coordinate
allowed by the first prime against the remaining tables. The set of
primes is selected by the fraction of surviving triples. Ties in that
ordering may depend on the C++ standard library. The height range,
including its endpoints, and the mathematical decision are unchanged.

The global sign convention takes the first nonzero coordinate positive.
Zero coordinates are permitted. Final primitive candidates are tested
by GMP. In the searches reported above the congruence filters alone leave
no primitive candidate. On a reducible control quartic of known zero set
at height 33, both signs and the coordinate hyperplanes are tested by
comparison with direct enumeration. The search recovers all 66,725
projective zeros and all 61 that pass the square test.

## Lattice refinement

A lift must reduce into the linear span of the locally admissible points
at each selected prime. Intersecting the inverse images of those subspaces
gives a lattice with a reduced column basis $M$. A primitive vector $z$
in this lattice satisfies $z=Mw$ with $w$ integral and primitive.
The process can be repeated after substitution, dividing the quartic by
its content and the diagonal forms only by square factors of their contents.

[restrictions.json](restrictions.json) records the spaces and all cumulative
basis matrices. [check_lattice.py](check_lattice.py) independently enumerates
the finite projective points with the **last** nonzero coordinate normalized.
For each step it checks containment and equality of the lattice index with
the product of the local indices. It checks all substitutions over the
integer simplex of total degree at most four after dehomogenization, an
interpolation set for quartics. The diagonal scaling factors are required
to be nonzero rational squares. The 96 models used 263 local subspace checks.

If $\lVert M^{-1}\rVert_\infty$ denotes the maximum absolute row sum,
a search through height 1,024 for $w$ excludes lifts in the original model
through height

$$
\left\lceil\frac{1025}{\lVert M^{-1}\rVert_\infty}\right\rceil-1.
$$

This exceeds 2,048 for 46 of the models. For instance the bounds are
348,737 for mask 96 and 116,097,543 for mask 88. The latter is
$T_4+D_0+\varepsilon_2$. Large values reflect the coordinates of the
starting model. The extra bounds apply to rational lifts because the
subspaces use the square test.

## Reproduction

Run the commands below in `rank3457/cover-search/`. Adjust
`BASE` to the directory containing `certificates` and `generator` if needed.
Use a fresh scratch directory. The checks were run with SageMath 10.10,
NumPy, a C++17 compiler and GMP including its C++ interface. Keep Python
and C++ assertions enabled. Supply the GMP include and library paths
explicitly if they are outside the compiler search path.

```sh
set -eu
BASE=../../unbounded/genus2
WORK=$(mktemp -d)
mkdir "$WORK/core" "$WORK/alternate"
cp models.json "$WORK/core/manifest.json"
cp restrictions.json "$WORK/alternate/manifest.json"
sage -python verify_charts.py "$BASE" models.json "$WORK/core"
sage -python check_lattice.py "$WORK/core" "$WORK/alternate"
c++ -O3 -std=c++17 box.cpp -lgmpxx -lgmp -o "$WORK/box"
python3 control.py "$WORK/box"
python3 family_search.py "$WORK/box" "$WORK/core" raw 1024
python3 family_search.py "$WORK/box" "$WORK/core" lift 2048
python3 family_search.py "$WORK/box" "$WORK/alternate" raw 1024
for tag in fast reverse eps2 m096
do
  "$WORK/box" 4096 raw < "$WORK/core/$tag.in"
  "$WORK/box" 8192 lift < "$WORK/core/$tag.in"
done
```

[The logs](logs/) record the runs. In `raw` mode all quartic zeros are
reported. In `lift` mode the diagonal filters are applied during the sieve,
and `diagonal_pass` counts all primitive tuples passing the exact test.
A successful execution returning zero survivors verifies the indicated
finite range.

To regenerate the initial reductions and local lattices separately, use
the following optional commands. The reduction routines use PARI via
cypari2 and the accompanying genus-two generator. A different reduced
basis can change the coordinate heights. The fixed manifests above give
the reproducible models for the numerical statements.

```sh
mkdir "$WORK/regenerated"
sage -python family.py "$BASE" "$WORK/regenerated"
c++ -O3 -std=c++17 span.cpp -lgmpxx -lgmp -o "$WORK/span"
sage -python lattice.py "$WORK/span" "$WORK/regenerated" "$WORK/new-lattices"
```
