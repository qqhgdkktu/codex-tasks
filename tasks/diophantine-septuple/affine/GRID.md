# A lower bound on grid span

**Mikita Aharodni** · 14 December 2026 · Working note for technical review

[Product triples](README.md) · [Certificate](pairs.csv) · [Pure Python](spacing.py) · [Second enumeration](coverage.cpp)

**Proposition.** Let $S$ be a rational Diophantine septuple. If $S=dI$ for a nonzero rational $d$ and a set $I$ of seven nonzero integers, then

$$
\max(I\cup\{0\})-\min(I\cup\{0\})\ge81.
$$

Equivalently, no arithmetic progression of 81 rational positions can contain both zero and all members of a septuple. A given set can be normalized by taking a common positive denominator, then dividing the integers obtained by their positive common gcd. This choice minimizes the span. The bound concerns spacings relative to a common step. It places no fixed upper bound on the sizes of numerators or denominators.

## 1. Two products suffice for an obstruction

Suppose $i,j$ are distinct indices. From $1+d^2ij=r^2$ we obtain

$$
X=d^{-2}>0,\qquad X+ij=(r/d)^2 .
$$

Thus every pair of distinct product values $a,b$ gives a point on $E_{a,b}:Y^2=X(X+a)(X+b)$ with each factor a square. The same test applies if the products are $k^2a,k^2b$ for a common nonzero integer $k$, by dividing all three squares by $k^2$. No disjointness of the original pairs is required.

By [Dujella, Theorem 15.9](https://dujella.github.io/numbertheorybook.html), this point belongs to $2E_{a,b}(\mathbb Q)$. The criterion includes a zero square at a branch point. For instance, for a root $c$ with the other differences $s^2,t^2$, put $h=X-c$. The line $Y=(s+t)h$ has intersection polynomial $h(h-st)^2$. The construction for nonzero factors is in [Proposition 1](README.md#1-the-marked-point).

For 22,337 rows of [pairs.csv](pairs.csv), the group consists of its four points of order dividing two. Its double has no affine point. For the remaining row $(4,9)$ the group has eight elements and full rational two-torsion. Its double has two elements, the identity and $(0,0)$, since the differences 4 and 9 are squares. The latter has $X=0$, which cannot be $d^{-2}$. These arguments retain all admissible signs.

**Example.** In any rational rescaling of $\{1,4,9\}$, the products involving the first entry give the exceptional row. Thus no such rescaling is a Diophantine triple. This also explains the last eight configurations at span 72 in a preliminary search using only curves with four rational points. Those configurations were seven of the eight squares $1^2,\ldots,8^2$. Each contains either $2^2,3^2$ or $4^2,6^2$. Pair these with another square in the set. The two products have the form $4k^2,9k^2$.

## 2. Rank and torsion certificates

The [split descent](descent.py) uses integer arithmetic and binary linear algebra. The [PARI replay](pari_check.py) checks the rank bounds and torsion orders independently. The list is a sufficient set of obstructions. It is not a classification of all obstructing curves.

**Global variables.** Sort the roots $r<s<t$ of $X(X+a)(X+b)$. The split two-descent map sends a point to the square classes of $X-r,X-s,X-t$, with product one modulo squares. At a root replace the zero coordinate by the product of the other two. At infinity take three units. The first two coordinates determine the third. For clarity, this map is multiplicative by the chord law. Evaluating the monic intersection polynomial of a line with the cubic at a root gives the product of three corresponding differences as a square. If the line goes through the root, differentiation there gives the product of the other two differences as $(r-s)(r-t)$, with the analogous rule at $s,t$. Vertical lines give the identity directly. The kernel is $2E(\mathbb Q)$ by the halving criterion.

At primes outside the two differences from a given root, that coordinate has even valuation. Indeed a negative valuation is shared by the three factors and must be even. A positive one outside those differences occurs alone and is even as well. The first coordinate is positive over the reals, including the convention at the least root. Its support is contained in the primes dividing $(s-r)(t-r)$. The second coordinate is supported on $-1$ and the primes dividing $(s-r)(t-s)$.

**Local images.** At every prime $p$ in these supports, and at 2, the program encloses the local image as follows. A square class is specified by the valuation parity and the unit character for odd $p$, or the unit modulo 8 at 2. Put $e=1$ for odd $p$ and $e=3$ for $p=2$.

- For negative abscissa valuation the valuation is even. All three classes coincide, hence are trivial, except possibly at $p=2$ with valuation $-2$. In that case enumerate the four odd residues of $4X$ modulo 8.
- Otherwise choose a nearest root $c$, so $k=v_p(X-c)$ is maximal. Write $X=c+p^k u$. For $k<e+\max_{r_i\ne c}v_p(c-r_i)$ enumerate unit residues $u\bmod p^e$. Skip a representative only if some other root is closer, which is decided modulo $p^{k+1}$. On retained residues all three valuations are at most $k$, so the three classes are determined modulo $p^{k+e}$. Retain only triples with square product.
- In the remaining ball the two other classes are already the classes of $c-r_i$, and their product determines the third. This includes $X=c$.

For each prime take every binary linear functional vanishing on the resulting local pairs. Pull these constraints back to the global variables and eliminate over $\mathbb F_2$. The resulting nullity is two in all 22,338 cases. Since the elliptic group is finitely generated and has full rational two-torsion, the dimension of $E(\mathbb Q)/2E(\mathbb Q)$ equals the rank plus two. This proves rank zero.

**Torsion.** The torsion order divides the point count at each odd good prime [Dujella, Proposition 15.7]. The verifier obtains a power of two as the gcd of some of these counts. In the ordinary rows the largest root fails at least one of the two square-difference tests. Smaller roots have a negative difference. There is no rational point of order four, hence no higher two-power order. For $(4,9)$ the count at 7 is eight. The point $(0,0)$ has a half, giving the matching lower bound.

## 3. Covering the index sets

Expand the certified pairs by all positive square factors consistent with $|ij|\le80^2$. This gives 107,190 unordered pairs of forbidden product values before checking whether each value can occur. The exact number of index sets is

$$
\binom{80}{7}+80\binom{79}{6}=25\,413\,731\,200 .
$$

All-positive sets account for the first term. Otherwise fix the least entry $-m$ with $1\le m\le80$ and choose six of the 79 nonzero positions strictly above it through $80-m$. During enumeration reject a prefix as soon as its products contain a forbidden pair. All its completions are counted by the corresponding binomial coefficient. No quotient by sign, reflection or common gcd is taken.

| First rejected prefix size | Number of full sets covered |
|---:|---:|
| 3 | 15,411,839,533 |
| 4 | 9,121,893,343 |
| 5 | 857,717,574 |
| 6 | 22,106,357 |
| 7 | 174,393 |
| Surviving sets | 0 |

The [C++ check](coverage.cpp) partitions instead by the greatest positive entry or its absence. It builds the relation by testing common square divisors of possible products and uses the same certificate file. Both enumerations give the same total and zero survivors.

## 4. Reproduction

From the problem directory run the following. The third command verifies just the enumeration. The fourth checks the same curve list by another implementation, using a Sage-enabled Python with cypari2.

```sh
python3 affine/spacing.py
c++ -O3 -std=c++17 affine/coverage.cpp -o build-coverage
./build-coverage affine/pairs.csv
"$SAGE_PYTHON" affine/pari_check.py
```

The [main driver](verify.sh) uses a temporary binary. The rank proof above relies on the stated descent and torsion theorems. Neither the integer calculation nor the enumeration is formalized in Lean. In particular removing the span bound requires a separate argument. The earlier unanchored [progression observation](CLASSES.md#3-five-points-and-two-laws) has different hypotheses.
