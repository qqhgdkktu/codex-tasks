# A bound for the forcing primes of six rational numbers

Mikita Aharodni, 14 December 2026. Supplement to the [numerator test](../last-pair/last-pair.pdf#page=2).

Cinna Davis [checked the first lemma and the original table](https://github.com/1337isnot1337/solved-conjectures/pull/1303#issuecomment-7707160375). Her [research note](https://github.com/1337isnot1337/solved-conjectures/tree/c66ed1ca156a43e4305d33e5a704882df877987e/research/diophantine-septuple-forcing-primes) gives a uniform bound of 10169 and a rule for the orbit family. The argument below lowers the bound to **9643**, treats the prime 7 for every member, and records a separate calculation of the family table. No optimality claim is made. The [eight-descent](mixed.pdf) does not depend on these results.

## The local test

Let $T$ consist of six rational numbers. The test is defined at an odd prime $p$ dividing none of their denominators. Write $c_1,\ldots,c_k$ for the distinct nonzero residues. A prime is *forcing* when both quadratic characters occur among these residues and $u=0$ is the only residue for which every $1+c_i u$ is a square or zero.

If $x=N/d$ is in lowest terms and all $1+ax$ for $a\in T$ are rational squares, a forcing prime divides $N$. Indeed, if $p$ divided $d$, the quotient of two such expressions at entries of opposite character would be a unit of nonsquare residue. Hence $x$ is integral at $p$ and reduction gives the assertion.

## A sharper upper bound

**Proposition.** For $k=2,3,4,5,6$ a forcing prime is at most $3,13,107,1187,9643$, respectively.

**Proof.** Extend the quadratic character $\chi$ by zero. Under the forcing hypothesis the product below vanishes for every nonzero $u$, even at the roots of the factors. Thus

$$
2^k=\sum_{u\in\mathbb F_p}\prod_{i=1}^{k}(1+\chi(1+c_i u)).
$$

For a nonempty subset $I$ put $f_I(u)=\prod_{i\in I}(1+c_i u)$. Let $t_I$ be $p+1$ minus the point count on the smooth completion of $y^2=f_I(u)$. These polynomials are squarefree. For odd degree the character sum is $-t_I$. In even degree the two geometric points at infinity contribute the correction $-\chi(\prod_{i\in I}c_i)$ to that sum. The sum of the leading characters over **all** even subsets is zero, since it is half the sum of $\prod_i(1+\chi(c_i))$ and $\prod_i(1-\chi(c_i))$. Removing the empty subset leaves $-1$. The curves of degrees one and two have trace zero. Therefore

$$
p+1-2^k=\sum_{|I|\ge3}t_I.
$$

Put $E=\binom{k}{3}+\binom{k}{4}$ and $G=\binom{k}{5}+\binom{k}{6}$, with out-of-range coefficients zero. The [Weil bound](https://www.mathe2.uni-bayreuth.de/stoll/teaching/ArithHypKurven-SS2019/Skript-ArithHypCurves-pub-screen.pdf#page=15) gives an upper bound $(2E+4G)\sqrt p\le98\sqrt p$. For $p\ge9730$ this contradicts the preceding identity, since

$$
(p-63)^2-98^2p=p(p-9730)+3969>0.
$$

For degrees three and four all four branch points are rational. Taking a branch point as origin gives an elliptic curve with all its two-torsion rational. Its order is divisible by four. For degrees five and six the six branch points are rational, and all other rational points occur in pairs under the involution. Hence the genus-two trace is even.

Write $h=\lfloor2\sqrt p\rfloor$ and let $h_E$ be the greatest integer at most $h$ congruent to $p+1$ modulo four. Thus $t_I\le h_E$ in genus one and $t_I\le2h$ in genus two. The necessary inequality $p+1-2^k\le E h_E+2G h$ gives the five stated bounds by trial division and integer square roots in [ceiling.py](ceiling.py). The case $k<2$ fails the first condition by definition. ∎

## The orbit family and the prime 7

For odd $|n|\ge3$, the [family in Section 4](../unbounded/extensions.pdf) consists of the anchors $-55/36,-27/20,5/9$ and the three values $X(nP+jS)/1485$ for $j=0,1,2$ on

$$
Y^2=(X+2673)(X-972)(X-1100),\qquad P=(0,53460),\quad S=(1296,15876).
$$

**Lemma.** No member of this family has 7 as a forcing prime.

**Proof.** A denominator divisible by 7 excludes the test. Otherwise the anchor $a=-55/36$ is 1 modulo 7. Taking $u=1$ works for each other entry by its pair condition with $a$. It also works for $a$ itself since $1+a^2$ reduces to $2=3^2$ in $\mathbb F_7$. Thus a nonzero admissible residue always exists. ∎

The same self-pair observation at any odd prime discards a residue $c\ne0$ whenever $1+c^2$ is a square or zero. Using only the anchors first, [forcing_check.py](forcing_check.py) applies this filter before tracing the odd coset by adding $2P$ from $P$ until the orbit returns. For $p\ge13$ the curve has good reduction and 1485 is a unit. The points at infinity on the orbit or at either translate give poles and are excluded. The two translated abscissae are computed directly from the slopes of the chords to $S$ and $-S$. The table lists exactly the successful primes at least 13, with a modulus for odd indices.

| Prime | Modulus | Successful odd classes |
|---:|---:|---|
| 13 | 6 | All |
| 31 | 18 | All except multiples of 3 |
| 37 | 18 | All except multiples of 3 |
| 59 | 12 | All |
| 73 | 12 | All |
| 239 | 38 | 5 and 33 |

For 11, Davis uses the reduction of $4P$ to the identity. More explicitly, its abscissa has negative valuation by the tangent law. Translation by a formal point of parameter $z\in11\mathbb Z_{11}$ sends any integral point $(X,Y)$ to one with abscissa $X+2Yz+O(z^2)$, by the chord law with parameter $-X/Y$ at infinity. The series has integral coefficients. The ordinates of $P,P+S,P-S$ are all multiples of 11. Thus translation by **any** multiple of $4P$ preserves these abscissae modulo 121. Negation interchanges the two translates as sets of abscissae. Dividing by 1485 leaves the three residues $0,1,10$ modulo 11. With the anchors $0,8,3$, they pass the forcing test. Finally 2, 3 and 5 divide anchor denominators.

For S3457, which is $V_5$, this accounts for all seven primes of the original test. Larger primes may still constrain the denominator or enter a sieve that uses additional conditions. In particular this bound does not limit the separate [elliptic sieve](../torsion3457/orbits.pdf).

## Independent sample calculation

Both commands use the Python standard library. Run them in this directory.

~~~sh
python3 -B ceiling.py
python3 -B forcing_check.py
~~~

The second program checks all fifteen squares for each of the [4,485 original rows](../last-pair/tables/screen.csv) with exact fractions and uses the new upper bound. It reproduces all primes below 368 and finds 373 for S0435 and 541 for S1913. The lists contain 62 distinct primes, and 2,468 rows have a nonempty list. This agrees with the separate computation in Davis’s note. The proofs, input dependencies and review status for the genus-two calculation are recorded in the [audit](AUDIT.md).

AI tools assisted with the argument, implementation and exposition. The supplement has not undergone external peer review.
