# Quadratic fields of rational divisor classes on the S3457 Jacobian

**Mikita Aharodni**

16 December 2026 · Research note for technical review

**Can one find a second independent rational divisor class on this Jacobian?** The search has not produced one. For each class outside the known subspace modulo two, the quadratic field of its reduced pair has squarefree radicand of absolute value at least 4,523,473,849. This restriction holds at every coefficient height. A separate computation gives lower bounds on the height of the pair and of its translates. The rank remains between one and three.

[Preprint](fields.pdf) · [LaTeX](fields.tex) · [Field calculation](fields.json) · [Twist certificate](twist.json) · [Support calculation](supports.json) · [Checks](verify.sh) · [Run record](audit.log) · [Lean 4](Field.lean) · [По-русски](#по-русски)

## 1. Statement

Let $a_1,\ldots,a_6$ be the six entries of [S3457](../unbounded/S3457.csv) in their recorded order. Write

$$
C\colon Y^2=F(X)=\prod_{i=1}^6(X-a_i),\qquad J=\operatorname{Jac}(C).
$$

This is the model obtained from $y^2=\prod_i(1+a_i x)$ by $X=-1/x$ and $Y=X^3y$. Put $O=(a_6,0)$ and let $P_0$ denote the point at infinity corresponding to $(x,y)=(0,1)$. Write $D_0=[P_0-O]$ and $V$ for the image of $\langle D_0,J[2]\rangle$ in $J(\mathbb Q)/2J(\mathbb Q)$.

**Proposition.** Suppose $D\in J(\mathbb Q)$ has image outside $V$. The unique effective representative of $D+2O$ consists of conjugate points $P,\bar P$ with distinct finite abscissae. Let $U(X)=AX^2+BX+C_0$ be their primitive integral support polynomial. Write $K=\mathbb Q(\sqrt d)$ for its splitting field, with $d$ a signed squarefree integer. Then

$$
|d|\ge 4\,523\,473\,849,\qquad H(U)=\max(|A|,|B|,|C_0|)>10^{42}.
$$

For some $T\in J[2]$, the support of $D+T$ has height greater than $10^{61}$. The first inequality concerns the field only. In the full range $0<|d|\le 10^{10}$ the only pairs of descent mask and radicand left by these tests are $(107,4523473849)$, $(96,5150040289)$ and $(116,9553716649)$. No divisor is asserted to exist in any of these fields. The second uses this specific coordinate $X$.

**Scope.** The inputs are the [certified two-descent](../unbounded/genus2/certificates/fast_cert.json) and the [rational-point and divisor argument](../rank3457/divisors/DIVISORS.md). Riemann–Roch gives the degree-two representative. Its uniqueness fails only in the canonical class. The earlier argument places every rational point image in $V$, so reducible supports, double points, branch points and fibres cannot supply $D$. A generator independent of $D_0$ could itself have image in $V$. If the rank exceeds one, some rational class must have image outside $V$, since the rational torsion is $J[2]$ and $V$ has dimension five. Conversely, a class outside $V$ would be independent of $D_0$ modulo torsion. Indeed, a primitive dependence $mD=nD_0$ modulo torsion would force $m$ odd because $D_0$ is nonzero modulo twice the free group. Reduction modulo two would then put $D$ in $V$.

The general question of a rational Diophantine septuple requires seven distinct nonzero rationals with all 21 products plus one rational squares, including zero. See [Dujella, Problem 3.2](https://dujella.github.io/pdf/open2.pdf#page=9) and [FrontierMath](https://epoch.ai/frontiermath/open-problems/diophantine-septuple). Neither that question nor the extension of S3457 is decided here.

## 2. Norms and the field of the pair

Write $a_i=n_i/b_i$ in lowest terms with $b_i>0$. Put $L_i=An_i^2+Bn_ib_i+C_0b_i^2$. The ordered descent basis is $T_1,\ldots,T_4,D_0,\varepsilon_1,\varepsilon_2$ with $T_i=[(a_i,0)-O]$. We encode a sum by a mask with these bits in increasing weight. The 96 masks $32\le k\le127$ are precisely the complement of $V$ in the two-Selmer group. Write $\delta_i$ for the squarefree signed representative of coordinate $i$ and append $\delta_6=1$.

For $\theta=X(P)$ the split descent gives, modulo rational squares,

$$
\delta_i=\frac{L_i}{L_6}
=\frac{U(a_i)}{U(a_6)}
=N_{K/\mathbb Q}\left(\frac{\theta-a_i}{\theta-a_6}\right).
$$

Indeed $U(X)=A(X-\theta)(X-\bar\theta)$, and the factors $b_i^2$ do not affect square classes. Thus every $\delta_i$ must be a norm $s^2-dt^2$. The signs must be positive for $d<0$.

At any odd prime $p$ with $p\nmid d$ and $d$ nonsquare modulo $p$, a nonzero norm has even valuation. Divide $s,t$ by a common power of $p$ to make them integral and primitive at $p$. Their norm then has nonzero reduction. Consequently, if any $p\mid\delta_i$, the residue of $d$ must be square or zero. At an odd prime dividing $d$, the valuations of $s^2$ and $dt^2$ have opposite parity when both are nonzero. The unit part of the norm is therefore a square modulo $p$ in even valuation and $-d/p$ times a square in odd valuation. This test includes primes outside the initial support.

For the dyadic test take $s,t$ primitive at 2. If $d\equiv1\pmod8$, impose no restriction. Otherwise the norm has valuation at most two. This follows by reducing odd squares modulo eight, with even $d$ of valuation one treated separately. Its valuation parity and odd unit modulo eight are determined by $s,t$ modulo 32.

[The integer sieve](fields.cpp) intersects periodic bit sets for the small odd primes and uses modular exponentiation for the large primes. It skips positive squares and multiples of four. [The norm check](fields.py) then tests squarefreeness, the dyadic condition and the ramified odd primes, in that order. Across 120 admissible choices of mask and sign with $0<|d|\le10^{10}$, the first pass retains 521 entries. Of these, 127 fail squarefreeness, 321 fail at 2 and 66 fail at ramified odd primes. [A second check](audit.py) tests the retained squarefree entries by Hilbert symbols. A [separate GMP enumeration](field_replay.py) forms cyclic bit sets from Jacobi symbols, reconstructs the active primes directly from the seven descent vectors and [compares all 120 lists](field-replay.log). Seven cases remain after the norm tests.

| Mask | Squarefree radicand | Further test |
|---:|---:|---|
| 52 | 60,838,489 | [Nonzero pairing](twist.json) |
| 127 | 138,625,999 | Discriminant at 2 |
| 52 | 2,008,984,849 | [Nonzero pairing](twist-2008984849.json) |
| 52 | 3,309,603,529 | [Nonzero pairing](twist-3309603529.json) |
| 107 | 4,523,473,849 | [Zero pairing row](twist-4523473849.json), unresolved |
| 96 | 5,150,040,289 | Unresolved |
| 116 | 9,553,716,649 | Unresolved |

For mask 127 the first and sixth branch arguments reduce to $(0:1)$ and have determinant of valuation five at 2. The second and fourth reduce to $(1:0)$ and have determinant of valuation six. In both pairs the ratio of the two descent coordinates has dyadic unit class 5. If either common argument were not a zero of the reduction of $U$, the ratio of its two values would be a unit square by congruence modulo eight, a contradiction. Hence $A,C_0$ are even and $B$ is odd. The discriminant $B^2-4AC_0$ is 1 modulo eight, whereas $138625999$ is 7 modulo eight.

[The Lean calculation](Field.lean) checks reduction of the binary quadratic modulo eight and the final discriminant contradiction over the integers. Its hypotheses are primitivity at 2 and the following two consequences of the descent data. When both evaluations in either of the indicated pairs are odd, their product is 5 modulo eight. This follows from the unit ratio because an odd square is 1 modulo eight. The [axiom report](lean.log) uses only standard Lean axioms.

## 3. The anti-trace on quadratic twists

Suppose $P=(\theta,Y)$ is defined over $K$ with $Y^2=F(\theta)$. Its coordinates do belong to $K$ because the two points in the rational pair have distinct abscissae. The quadratic twist

$$
C_d\colon Z^2=d F(X)
$$

has the rational effective divisor consisting of $(\theta,\sqrt d\,Y)$ and $(\bar\theta,-\sqrt d\,\bar Y)$. Subtract twice the sixth branch point. Under the isomorphism over $K$ the resulting class is $[P-\bar P]$. Its descent vector on the twist is again $(\delta_i)$, since the two abscissae have not changed. In a monic odd-degree model the function $w-W_i$ is a rational constant times $(X-a_i)/(X-a_6)$. The two evaluations of the constant multiply to a square.

For $d=60838489$, the twist has a two-Selmer group of dimension eight. Its ordered basis in [the certificate](twist.json) is $T_1,\ldots,T_4,e_1,e_2,e_3,e_4$. These labels are local to the twist. The vector for mask 52 on the original curve is exactly $e_2$ on the twist. In multiplicative notation the two verified values are

$$
\langle e_2,e_1\rangle_{\rm CT}
=\langle e_2,e_3\rangle_{\rm CT}=-1.
$$

The rational Mordell–Weil image pairs trivially with every Selmer class. Either value rules out the required divisor on the twist. The next table gives the analogous computations for all four twists tested. The mask in the third column records the required class in the **twist** basis, with the four torsion bits first. The fourth column names the right argument in that basis. Each sign is the product over all places. The last column is the minimum precision margin in the replay.

| Radicand | Selmer dimension | Twist mask | Right argument | Sign | Margin |
|---:|---:|---:|---|---:|---:|
| 60,838,489 | 8 | 32 | $e_1,e_3$ | $-1,-1$ | 66 |
| 2,008,984,849 | 6 | 32 | $e_1$ | $-1$ | 65 |
| 3,309,603,529 | 7 | 95 | $e_2$ | $-1$ | 62 |
| 4,523,473,849 | 6 | 41 | $e_1,e_2$ | $+1,+1$ | 53 |

Thus all three instances of mask 52 are excluded, independently of the size of the support polynomial. For mask 107 the tested row vanishes on the whole two-Selmer group since torsion pairs trivially. This leaves the class unresolved. There is no finiteness hypothesis on the Tate–Shafarevich group.

**Verification of the pairing.** The [generator](twist.py) uses the [preceding implementation](../unbounded/genus2/generator/) with its [attribution and licence](../unbounded/genus2/generator/vendor/THIRD_PARTY.md). [The arithmetic replay](verify_twist.py) uses the separate geometry and linear algebra checks of [Sections 7–8 of the preceding paper](../unbounded/extensions.pdf). The split model and the divisor argument there apply to the twist after multiplying the sextic leading coefficient by $d$. No rational nonbranch base point is required. The replay verifies the change of model, the torsion vectors, the local Selmer witnesses and the four independent coordinates of the left class. In the order of the four rows, the reduction orders at 29 and 31 are $(1136,656)$, $(1136,1424)$, $(1136,656)$ and $(656,656)$. The last case also uses order 1248 at 37.

The six eigenlines give the prescribed class. The replay reconstructs the quartic and all 36 products of odd coordinates and verifies the 16 norm identities of Lemma 4 of that paper. For each common-locus test the degree-six matrix has rank 28 over $\mathbb F_{139}$ on the plane $x_3=x_0+x_1+x_2$. This identifies the half-divisor classes, a step the norm identities alone would not ensure.

After adding rational two-torsion to the right arguments, all four characters in each calculation are positive. The adjustment masks, in row order, are $(2,10)$, $2$, $0$ and $(10,10)$. The real contribution is trivial. There are 90 retained finite places on each twist. The Hensel and odd-coordinate checks have the margins shown above. Both choices of the odd sign agree at each place. The four hyperplane choices give the same global sign for each target. The support argument and the geometric interpretation follow [Fisher and Yan](https://arxiv.org/abs/2306.06011), [Yan](https://arxiv.org/abs/2109.08258) and the preceding paper. These signs concern the twist alone.

## 4. The independent bound on support coefficients

The [earlier construction](../rank3457/divisors/divisors.py) divides the 96 masks into 1,194 lattices, with $U(a_6)>0$. For each lattice there are signed integers $h_i$ such that $L_i/h_i$ must be positive integer squares. This sign choice loses no support. The following refinements precede the search of the coefficient boxes.

**Valuations.** Let $e=v_p(n_ib_j-n_jb_i)$. For different local square classes $h_i,h_j$, both evaluations must have valuation at least $e$ for odd $p$ and at least $e-2$ at 2. Indeed the two arguments are proportional by a unit modulo $p^e$, so any smaller valuation would be shared and the quotient would be a square modulo $p$ after removal of its valuation, or a unit square modulo eight in the dyadic case. Round each lower bound up to the prescribed parity and impose the resulting linear congruence. For mask 38, lattice 11, this step multiplies the index by 313600.

**Simple roots.** If the reduction of $U$ has a simple projective root $(r:s)$, lift it over $\mathbb Z_p$ in a unit chart and write $U(X,Y)=(sX-rY)M(X,Y)$. The class of

$$
\left(\prod_i b_i\right)\prod_i(rb_i-sn_i)
$$

must be square since the pair lifts to $C$. At a branch argument not reducing to the root, compute its unit factor directly. At one reducing to the root, the complementary linear factor $M(n_i,b_i)$ is a unit. The class of $rb_i-sn_i$ then equals that of $-h_i M(n_i,b_i)$. Reduction modulo $p$ for odd primes or modulo eight at 2 suffices for the unit tests. Multiple roots are retained without this test.

**Enumeration.** [The driver](search.py) bounds each lattice coordinate by Cramer's rule, checks small boxes directly or by the earlier sieve, and passes larger boxes to [the projected sieve](sieve.cpp). A line through the origin contains only two possible primitive lattice vectors. For a three-dimensional box, each local table records all admissible triples. A pair of coordinates is allowed if the third has some residue. Chinese remaindering combines the first projected tables and bit intersections impose the others. For each surviving pair the program lifts the third coordinate by successive coprime congruences, including every allowed residue. Exact integer tests follow. Neither a real approximation nor a probabilistic filter enters this search.

Of the 1,194 lattices, 619 vanish under the initial coefficient bound and 108 after refinement. There are 186 line cases, 49 direct boxes, 87 smaller sieves, 115 local exclusions and 30 projected sieves. The latter retain 46,888,730 pairs of coordinates and no triples.

For a surviving irreducible support put $W=F(\theta)$ and $q=\sqrt{N(W)}$. A square $W=Y^2$ would give $\operatorname{Tr}(W)+2N(Y)=\operatorname{Tr}(Y)^2$, with $N(Y)=\pm q$. Both trace expressions fail the rational square test for each of the 12 supports that reach this step. The [Sage check](audit.py) tests nonsquareness directly in each quadratic field. Earlier filters can discard supports that pass the norm test alone. The count 12 refers to this computation.

The larger bounds apply to one mask in each block. Translation by rational two-torsion allows every mask of the same block.

| Mask range | Tested mask | Excluded through height |
| --- | ---: | ---: |
| 32–47 | 35 | $10^{64}$ |
| 48–63 | 60 | $10^{66}$ |
| 64–79 | 72 | $10^{61}$ |
| 80–95 | 87 | $10^{62}$ |
| 96–111 | 106 | $10^{61}$ |
| 112–127 | 118 | $10^{62}$ |

## 5. Reproduction and limits

Keep the neighbouring directories in place. Use a C++17 compiler and the Python interpreter distributed with SageMath. The reference environment was SageMath 10.10, Python 3.13.18, Apple Clang 21 and Lean 4.36.0 with Std. Keep assertions enabled.

~~~sh
sh verify.sh
lean -j1 Field.lean
python3 -B field_replay.py
sh verify.sh full
~~~

The first command checks the stored ledgers, the four twists, the field enumeration and the controls. The Lean command prints the theorem type and axiom dependencies. The third command runs the separate GMP enumeration with gmpy2. The final command additionally regenerates the support ledger, which takes substantially longer. The recorded search was run in two disjoint parts, mask 38 and the other 95 masks. The full command combines them in increasing mask order. To regenerate the four twist rows separately, run the following in this directory.

~~~sh
work=$(mktemp -d)
for n in 60838489 2008984849 3309603529 4523473849; do
    python3 -B twist.py "$work/$n.json" "$n"
    python3 -B verify_twist.py "$work/$n.json"
done
~~~

The [checksums](SHA256SUMS) cover this directory. The [controls](controls.py) produce 22 rational pairs by intersecting the curve with interpolating cubics. Their 616 local checks include all primes used by the search. Twenty small congruence searches are compared with direct enumeration, with further tests of large signed endpoints and an empty rule. The field sieve has eight independent small-range comparisons. These checks do not replace the full enumeration.

This is a computer-assisted partial result. The previous descent and the cited geometric interpretation are inputs. The arithmetic replay shares the recorded models and witnesses with the generator. The field enumeration, pairing and support search are outside the Lean formalization. AI tools assisted with analysis, implementation, checks and writing. No external peer review has taken place.

## По-русски

Пусть класс рационального делителя на якобиане S3457 по модулю 2 лежит вне подпространства, порождённого $D_0$ и рациональным 2-кручением. Тогда поле сопряжённой пары имеет вид $\mathbb Q(\sqrt d)$, где $d$ бесквадратно и $|d|\ge 4\,523\,473\,849$. Это верно без ограничения высоты. До $10^{10}$ остались три возможных поля с $d$ равным 4 523 473 849, 5 150 040 289 или 9 553 716 649. В первом случае вычисленная строка спаривания на твисте нулевая. Во всех трёх случаях существование делителя не установлено. Отдельно исключены носители с высотой коэффициентов до $10^{42}$ в указанной модели. Нового независимого класса не найдено. Ранг исходного якобиана остаётся в пределах от 1 до 3.
