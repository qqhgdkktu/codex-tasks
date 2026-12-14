# Product triples and affine obstructions for rational Diophantine septuples

**Mikita Aharodni** · 14 December 2026 · Working note for technical review

**Does a rational Diophantine septuple exist? The question remains open.** A septuple would consist of seven distinct nonzero rationals $a_i$ with $1+a_i a_j$ a rational square for $i<j$. Both signs and a zero square are allowed. See [Dujella, Problem 3.2](https://dujella.github.io/pdf/open2.pdf#page=9) and the [FrontierMath problem](https://epoch.ai/frontiermath/open-problems/diophantine-septuple).

[Русское изложение](RESULT-RU.md) · [Grid proof](GRID.md) · [Affine classes](CLASSES.md) · [Checks](#reproduction) · [Tracking issue](https://github.com/qqhgdkktu/mathematical-proofs/issues/1)

**Abstract.** We associate a marked elliptic curve to three distinct pair products, with zero permitted as an additional label. A point on this curve has finite order precisely when three reciprocal square roots, or their squares, satisfy an additive relation. Consequently any septuple would give at least 120 triples with an infinite-order point. For an extension of S3457 the count would be exactly 1,539 out of 1,540. We also exclude all seven-element configurations on a common rational grid of span at most 80 steps including the origin, and exhibit 71 affine classes of six points admitting no common nonconstant affine map to rational squares. The latter two conclusions use finite computations. No claim of priority or external peer review is made.

## 1. The marked point

For a candidate set $S$, define its labels by

$$
L=\bigl(\{0\}\cup\{ab:a,b\in S,\ a\ne b\}\bigr)\setminus\{-1\}.
$$

Repeated products give a single label. The extra zero imposes no condition on $S$. A product of $-1$ is omitted here only to avoid a vanishing denominator. For $u\in L$ put $z_u=1/\sqrt{1+u}$, using the positive root. For distinct $u,v,w\in L$ consider

$$
E:\quad Y^2=(X+u)(X+v)(X+w),\qquad
P=\left(1,\frac{1}{z_u z_v z_w}\right).
$$

**Proposition 1.** The point $P$ has order three exactly when one of the three positive numbers $z_u,z_v,z_w$ is the sum of the others. It has order four exactly when this holds for their squares. In every other case $P$ has infinite order.

**Proof.** The curve has full rational two-torsion. Each factor at $P$ is a square, so $P\in 2E(\mathbb Q)$ by the halving criterion [1, Theorem 15.9]. In particular the implication needed here also follows from the identity

$$
\prod_{r\in\{r_1,r_2,r_3\}}(h+r^2)-
\big((r_1+r_2+r_3)h-r_1r_2r_3\big)^2
=h\big(h-r_1r_2-r_1r_3-r_2r_3\big)^2
$$

with $h=X-1$ and $r_i$ the positive square roots at $P$. The line through $-P$ is tangent at the second, rational intersection. If $P$ is torsion so is its half. By Mazur's theorem [1, Theorem 15.8] the torsion subgroup has type $(2,2k)$ with $1\le k\le4$. Its double is cyclic of order $k$. The point $P$ is affine with nonzero ordinate, so only orders three and four are possible.

Write $a=1+u$, $b=1+v$, $c=1+w$. The tangent formula gives

$$
4abc\,(X(2P)-1)=F=(ab+bc+ca)^2-4abc(a+b+c).
$$

For order three one needs $X(2P)=1$, since $2P=P$ is impossible. Dividing $F$ by $(abc)^2$ gives $(z_u^2+z_v^2+z_w^2)^2-4(z_u^2z_v^2+z_v^2z_w^2+z_w^2z_u^2)$. This factors as the product of the sum of the three positive numbers and the three expressions obtained by giving two terms a negative sign. Its vanishing is the first condition. For order four one needs $2P$ to be a nonidentity two-torsion point. At $X(2P)=-u$ the equation is $F+4abc\,a=(ab+ac-bc)^2=0$, or $z_u^2=z_v^2+z_w^2$. Permuting the labels finishes the proof. ∎

The polynomial identities used here are checked in [Lean](Affine.lean).

## 2. A necessary condition without a height bound

**Corollary 2.** If $m=|L|$, at least $\binom{m-1}{3}$ label triples have a marked point of infinite order. In a septuple $m\ge11$, so the lower bound is at least 120. These counts refer to labelled triples. Curves may be isomorphic and no independence of points on different curves is asserted.

**Proof.** Order the $m$ distinct positive reciprocal roots. For a fixed largest one $c$, in position $j\ge3$, join two smaller ones $x,y$ when $x+y=c$ or $x^2+y^2=c^2$. Each rule gives a matching. The two matchings are disjoint since $xy>0$. An alternating cycle is impossible. A linear step followed by a quadratic step takes $x$ to $\sqrt{c^2-(c-x)^2}>x$. Thus the union is a forest with at most $j-2$ edges. Summing gives at most $\binom{m-1}{2}$ torsion triples.

If all seven numbers have the same sign, their ordered magnitudes give at least eleven distinct products by successively taking pairs $(1,2),\ldots,(1,7),(2,7),\ldots,(6,7)$. With two signs, the larger sign class has size $k\ge4$ and supplies at least $2k-3$ positive products. Products across the two classes give at least six negative values by increasing one magnitude at a time through the two lists. Adding zero and possibly deleting $-1$ gives $m\ge11$ in either case. ∎

## 3. The extension problem for S3457

**Proposition 3.** If a seventh number extends [S3457](../unbounded/S3457.csv), all 21 products are distinct and none is $-1$. Of the $\binom{22}{3}=1540$ triples in $L$, precisely one has a torsion marked point. Its labels are

$$
\frac{33}{16},\quad -\frac{275}{324},\quad -\frac34.
$$

They are the three pair products of $-55/36,-27/20,5/9$. The reciprocal roots satisfy $4/7+2=18/7$. Thus the order is three. Each of the remaining 1,539 triples forces positive rational rank. In particular all 210 triples containing the auxiliary zero have infinite-order marked points.

**Proof by finite certificates.** Write $x$ for the extension, $T$ for the six fixed values. The old labels are zero and the 15 products within $T$. The six new labels are $xt$ for $t\in T$. The following three calculations are exact.

**Step 1.** For a new label to coincide with an old nonzero label, or equal $-1$, there are only finitely many $x$ to test. Two new labels cannot coincide. For a triple containing the auxiliary zero and one old nonzero label with reciprocal root $z$, Proposition 1 permits only $1+z$, $|1-z|$, $\sqrt{1+z^2}$ or $\sqrt{|1-z^2|}$ as the new reciprocal root. Keep positive rational values $w\ne1$, put $x=(1/w^2-1)/t$ and check the remaining equations. [products.py](products.py) finds no admissible candidate. The same script checks triples consisting of zero and two new labels by reduction. The equations for $u=tx,v=sx$ are

$$
(1-uv)^2=4(1+u)(1+v),\quad uv=1,\quad
1+2u+uv=0,\quad 1+2v+uv=0.
$$

At a prime $p\ge5$ where all six entries are units, these polynomials have unit leading coefficient and nonzero constant modulo $p$. Hence a rational root can have neither a pole nor zero reduction there. For S3457 the primes 43 and 47 suffice together.

**Step 2.** Among the 560 old triples the sole exception is the displayed one. For each of the 980 remaining triples, write $a,b,c$ for the three radicands as linear or constant functions of $x$. Form the four polynomials $F, ab+ac-bc, ab+bc-ac, ac+bc-ab$. The first may equally be written $(ab+ac-bc)^2-4a^2bc$. Clear denominators, remove the content and divide out powers of $x$ since $x\ne0$. All 3,920 polynomials are nonzero. For each, [triples.py](triples.py) finds a prime at most 61 where the leading coefficient is a unit, the six entries are integral and no root satisfies all six square conditions modulo that prime. This includes zero residues and square roots of zero. The unit leading coefficient rules out a pole by valuation. The prime can vary with the polynomial.

**Step 3.** A [second calculation in SageMath](sage_triples.py) uses the tangent formula directly and tests $F$ and $F+4abc\,d$ for each $d\in\{a,b,c\}$. It also tests coincidences and zeros. The 4,037 nonconstant polynomials have 3,609 distinct rational roots in total. None is a valid seventh entry. Sage independently returns order three for the point $(1,49/144)$ on the exceptional curve. ∎

This **does not give a contradiction**. One would still have to rule out the simultaneous occurrence of these points, or construct the required $x$. The earlier [rank interval from one to three](../rank3457/) is for a different object, the genus-two Jacobian.

### A catalogue check

The same [pair calculation](products.py) was applied to the [4,485 sextuples up to overall sign](../last-pair/tables/screen.csv) of [the last-pair study](../last-pair/last-pair.pdf). Each has 15 distinct products. In every row a hypothetical extension has six new distinct products, all different from the old products and from $-1$. All triples containing zero and at least one new product, with any old product $-1$ omitted, would have infinite-order marked points. There were 1,236,000 candidate tests before discarding repeated entries. The largest prime used for the two-new-label test was 127.

| Old products other than $-1$ | Old pairs of order 3 with zero | Old pairs of order 4 with zero | Sextuples |
|---:|---:|---:|---:|
| 15 | 0 | 0 | 3,407 |
| 15 | 1 | 0 | 1,076 |
| 14 | 0 | 0 | 1 |
| 15 | 0 | 3 | 1 |

The denominator shortcut in this check is exact. Two reduced positive rationals whose sum or difference is one have equal denominators. Applying this also to their squares proves the same statement for the second criterion. The 1,540-triple calculation was performed for S3457 alone.

## Reproduction

Run inside `tasks/diophantine-septuple/` with assertions enabled. Use Python 3.10 or later, a C++17 compiler, SageMath 10.10, PARI 2.17.4 and Lean 4.36.0. Set `SAGE_PYTHON` to the Sage-enabled Python and `LEAN` to the Lean executable if needed. The [driver](verify.sh) uses no network. See the [verification record](verification.txt).

```sh
sh affine/verify.sh
```

For the order calculations alone use `python3 affine/products.py` and `python3 affine/triples.py`, then run `affine/sage_triples.py` under SageMath's Python. The [grid](GRID.md) and [affine](CLASSES.md) notes specify their own checks. The optional progression-table calculation is separate. The [Lean audit](audit.py) checks nine declarations, covering rational identities, the transfer to affine laws and the construction of the point. It does not formalize Mazur's theorem, the ranks, the graph count or the searches. Only `propext`, `Classical.choice` and `Quot.sound` occur in the reports.

## References

1. A. Dujella, [*Number Theory*](https://dujella.github.io/numbertheorybook.html), Školska knjiga, Zagreb, 2021. Problem background on p. 459, Theorem 15.3 on p. 486, Proposition 15.7 on p. 490, Theorems 15.8 and 15.9 on pp. 493 and 497, §15.5 and §16.7, especially pp. 578–580.
2. A. Dujella, M. Kazalicki, M. Mikić and M. Szikszai, [*There are infinitely many rational Diophantine sextuples*](https://web.math.pmf.unizg.hr/~duje/pdf/infsextuples.pdf), Int. Math. Res. Not. 2017, 490–508. The use of a point of order three for an induced triple is classical. Here the three labels need not be the edges of a single triangle.
3. M. Aharodni, [*Local and global obstructions to extending rational Diophantine sextuples*](../unbounded/extensions.pdf), preprint, 2026, sections 3, 6–8. The earlier twist criterion and genus-two calculations are used within their stated scope.

AI tools assisted with derivation, implementation and exposition. Independent implementations check arithmetic steps and share some inputs. The note has not been externally reviewed.
