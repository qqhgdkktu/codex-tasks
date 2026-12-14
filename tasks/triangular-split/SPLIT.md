# Triangular pairs with split prime factors

A triangular $`D(n)`$-tuple is a set of distinct positive integers such that $`xy+n`$ is triangular for each pair of distinct entries. Let $`p\gt1`$ be odd and put $`n=(p^2-1)/8`$. Call an odd prime **split** if it is $`1`$ or $`7`$ modulo $`8`$, and **inert** otherwise. These are the two behaviors in $`\mathbb Q(\sqrt2)`$. Write $`\Omega_s(m)`$ for the number of split prime factors of $`m`$, **with multiplicity**.

**Theorem.** For almost all primes $`p\equiv1\pmod8`$, and separately for almost all primes $`p\equiv7\pmod8`$, the following holds simultaneously for every positive integer $`x`$.

```math
n(x+1),\ n(2x+1)\ \text{both triangular}
\quad\Longrightarrow\quad p^2\mid x. \tag{1}
```

Here “almost all” means that the proportion among the primes in that class up to $`X`$ tends to one as $`X\to\infty`$. More generally fix positive integers $`k,h`$ and put $`p=m^h`$. The proportion satisfying (1) tends to one as $`X\to\infty`$ in each of these families.

- Take $`m=ab`$, where $`a`$ is odd with only inert prime factors (possibly $`1`$), and let $`b\le X`$ range over products of exactly $`k`$ split primes. The convergence is uniform in $`a`$.
- Let $`m\le X`$ range over **all odd integers** with $`\Omega_s(m)=k`$. The inert part can vary without restriction.

**Consequence.** For each parameter satisfying (1), the triangular $`D(n)`$-pair $`\{n,2n\}`$ cannot extend to a quadruple. In fact $`2n^2+n=(2n)(2n+1)/2`$ is triangular, and both additional entries would be divisible by $`p^2`$, contrary to the [theorem of the composite supplement](https://github.com/1337isnot1337/solved-conjectures/blob/2dbd8356e3eab94f37dd48f97c65e424c2f6cf8d/results/filipin-fujita-jurasic-triangular-dn-quadruples/INERT.md). This last implication is the only use of that theorem.

Together with the inert cases this excludes extensions to quadruples for **almost all primes** and, for each fixed $`h`$, for almost all $`h`$th powers of primes. The split prime cases lie outside [Filipin, Fujita and Jurasić, Conjecture 1.3](https://arxiv.org/abs/2611.25270v1). There is no upper bound on $`x`$ in (1). The density is over the indicated parameters. The proof keeps $`k`$ fixed. The question for every split prime remains open here.

## A finite test for an infinite set of entries

Set $`R=\mathbb Z[\sqrt2]`$, with conjugation denoted by a bar, and $`\epsilon=1+\sqrt2`$. Since $`8v+1`$ is a square precisely when the positive integer $`v`$ is triangular, a candidate entry gives

```math
S^2=(p^2-1)x+p^2,\qquad T^2=2(p^2-1)x+p^2,\qquad
N(T+S\sqrt2)=-p^2. \tag{2}
```

The ring of integers $`R`$ is Euclidean for absolute norm. Rounding the two rational coordinates of a quotient to nearest integers leaves errors $`u,v`$ with $`|u^2-2v^2|\le1/2`$. Its units are $`\pm\epsilon^j`$, $`j\in\mathbb Z`$. Indeed a unit $`w`$ strictly between $`1`$ and $`\epsilon`$ would have $`|\bar w|=1/w`$ and its integral second coordinate would lie strictly between zero and one, since $`w+1/w\lt2\sqrt2`$. Scale any positive unit by a power of $`\epsilon`$ to reduce to this interval or its left endpoint. The signs of $`-1,\epsilon`$ also allow a generator of any nonzero ideal to be chosen positive at both real embeddings.

For each distinct split prime $`r_i`$ of $`p`$, choose a totally positive generator $`\pi_i`$ of one prime above it, so $`N\pi_i=r_i`$. Indeed $`X^2-2`$ has two distinct roots modulo precisely the split odd primes by the supplementary law for $`2`$. Write $`h_i=v_{r_i}(p)`$. Unique factorization gives

```math
T+S\sqrt2 = w p\prod_i(\pi_i/\bar\pi_i)^{e_i},
\qquad Nw=-1,\quad w\in R^\times,\quad |e_i|\le h_i. \tag{3}
```

Each inert factor occurs with its exponent in $`p`$, and the two exponents over $`r_i`$ sum to $`2h_i`$, so they are $`h_i+e_i,h_i-e_i`$. Thus all $`e_i`$ vanish exactly when $`p\mid T,S`$. By (2) and $`\gcd(p,p^2-1)=1`$ this is equivalent to $`p^2\mid x`$.

Fix an odd prime $`\ell`$. Use auxiliary primes $`q`$ with a choice $`t_q\in\mathbb F_q`$ such that

```math
q\equiv1\pmod\ell,\qquad t_q^2=2,\qquad
(1+t_q)^{(q-1)/\ell}=1\ \text{in }\mathbb F_q. \tag{4}
```

Choose an additive identification of $`\mathbb F_q^\times/(\mathbb F_q^\times)^\ell`$ with $`\mathbb F_\ell`$, denoting classes by $`[z]_q`$. For $`\pi=A+B\sqrt2`$ of norm prime to $`q`$ define

```math
\chi_q(\pi)=\left[\frac{A+B t_q}{A-B t_q}\right]_q.
```

Both evaluations of every unit belong to $`(\mathbb F_q^\times)^\ell`$. This follows from (4), $`1-t_q=-1/(1+t_q)`$ and oddness of $`\ell`$. In particular $`\chi_q`$ is independent of the chosen generator. Conjugating one generator negates its column, and changing a root $`t_q`$ negates its row.

**Certificate.** Retain rows $`(\chi_q(\pi_i))_i`$ for which $`q\mid p^2-1`$. If they have full column rank over $`\mathbb F_\ell`$ and $`\ell\gt\max_i h_i`$, then (1) holds.

To prove this, reduce (3) at $`\sqrt2=t_q`$. Since $`p\equiv\pm1\pmod q`$, equation (2) gives $`S,T\equiv\pm1\pmod q`$ with a possibly different sign for each coordinate. Thus the left side reduces to one of $`\pm(1+t_q),\pm(1-t_q)`$, all of trivial class. The same holds for $`wp`$, and every denominator in (3) is invertible. Consequently

```math
\sum_i e_i\chi_q(\pi_i)=0\quad\text{in }\mathbb F_\ell.
```

Full column rank forces every $`e_i`$ to be divisible by $`\ell`$. The strict exponent bound then forces equality to zero in the integers.

## Why the rows are plentiful

We use the prime ideal theorem in strict ray classes for **fixed** fields and moduli, in the form of [Pollack and Troupe, Theorem 2.1](https://doi.org/10.1017/S0004972716001325). Each strict ray class contains asymptotically the same number of prime ideals of norm at most $`Y`$, with total asymptotic to $`\mathrm{Li}(Y)`$. Over $`\mathbb Q`$ this includes the prime number theorem in fixed progressions.

First, the set of primes in (4) has divergent reciprocal sum. Take the splitting field of $`Z^{2\ell}-2Z^\ell-1`$ over $`\mathbb Q`$. Its roots are the $`\ell`$th roots of $`1\pm\sqrt2`$, so it also contains $`\sqrt2`$ and the $`\ell`$th roots of unity. Every completely split prime outside the finite set dividing $`2\ell`$ or the discriminant satisfies (4). In this fixed Galois field of degree $`D`$, prime ideals of residue degree at least two contribute $`O_D(\sqrt Y)`$ up to norm $`Y`$. Each unramified prime with a degree-one ideal splits completely and contributes $`D`$ ideals. The prime ideal theorem therefore counts $`\sim\mathrm{Li}(Y)/D`$ such rational primes, which suffices by partial summation.

Now fix **any finite set** $`Q`$ of primes as in (4). An oriented split prime is a split prime $`r`$ with one of its two prime ideals chosen. For $`r\notin Q`$ write $`\pi`$ for a totally positive generator of that ideal. As $`r\le Y`$ varies with both orientations counted, the labels

```math
\bigl(r\bmod q,\chi_q(\pi)\bigr)_{q\in Q}
\quad\text{are equidistributed in}\quad
H_Q=\prod_{q\in Q}(\mathbb F_q^\times\times\mathbb F_\ell). \tag{5}
```

Here is the independence argument. Use the strict ray group of $`\mathbb Q(\sqrt2)`$ for finite modulus $`M R`$, $`M=\prod_{q\in Q}q`$, including both real places. For an ideal prime to the modulus, use its norm and the ratios of the two evaluations of its totally positive generator. These labels give a homomorphism on the ray group. Units have trivial ratio class and totally positive units have norm one. A totally positive principal multiplier congruent to one at the modulus changes neither label. One can equivalently work with fractional generators that are units at all primes over $`Q`$.

The homomorphism is onto. In $`R/qR\simeq\mathbb F_q\times\mathbb F_q`$, prescribe the two residues $`(z,N/z)`$ for desired norm $`N`$. Their ratio has class $`2[z]_q-[N]_q`$, which can be prescribed arbitrarily since $`2`$ is invertible modulo $`\ell`$. Lift simultaneously by the Chinese remainder theorem and add a large positive multiple of $`M`$ to make both embeddings positive. The resulting principal ideal has the requested labels. Equal fibers and the strict ray theorem give (5) after discarding the ramified prime and the $`O(\sqrt Y)`$ inert prime ideals of norm at most $`Y`$.

## Products under a single cutoff

Count ordered $`k`$-tuples of oriented split primes with product at most $`Y`$, allowing repetitions. The count satisfies

```math
N_k(Y)\asymp_k \frac{Y}{\log Y}(\log\log Y)^{k-1}. \tag{6}
```

For $`k=1`$ this follows from the prime number theorem in progressions. For $`k\ge2`$, choose the first $`k-1`$ primes up to $`Y^{1/(2(k-1))}`$ each. The last cutoff is at least $`\sqrt Y`$. Summing the lower prime count over the first primes gives the lower bound by partial summation, since the reciprocal sum of split primes up to $`z`$ is asymptotic to $`\frac12\log\log z`$. For the upper bound, products up to $`\sqrt Y`$ give at most $`2^k k!\sqrt Y`$ tuples by unique factorization. Each remaining tuple has some coordinate exceeding $`Y^{1/(2k)}`$. Designate that coordinate, fix the rest with product $`b'`$, and count at most $`O_k(Y/(b'\log Y))`$ choices because $`Y/b'\ge Y^{1/(2k)}`$. Summing over the other primes gives (6).

In particular, a coordinate bounded by any fixed $`R_0`$ occurs in $`o(N_k(Y))`$ tuples by (6) with $`k-1`$ (directly for $`k=1`$). This discards primes in $`Q`$. The joint labels of the $`k`$ slots tend to the uniform law on $`H_Q^k`$, even with the product cutoff. To impose the label of one slot, fix the other slots, with any labels already imposed. For $`Y/b'\ge R_0`$, (5) gives the desired fraction $`1/|H_Q|`$ up to any prescribed additive error once $`R_0`$ is large enough. Smaller cutoffs force a bounded coordinate. Summing over the other slots gives an error $`o(N_k(Y))`$ by taking the prescribed error arbitrarily small. Repeat for the finitely many slots.

Choose a fixed odd prime $`\ell\gt h`$. Write $`m=ab`$ as in the first family, with $`b=\prod_{i=1}^k r_i`$. Form the matrix on **slots** using just the rows from $`Q`$ with

```math
a\prod_i r_i\equiv\pm1\pmod q. \tag{7}
```

These rows are available since $`p=m^h`$. Full column rank implies the primes in the slots are distinct, because repeated primes would have equal or opposite columns. Thus the split exponents in $`p`$ are then all $`h`$, and the certificate applies. No squarefreeness assumption was made in counting tuples.

Fix a nonzero vector $`e\in\mathbb F_\ell^k`$. In the limiting uniform distribution at $`q`$, the probability of (7) is $`2/(q-1)`$, since $`q`$ is split and cannot divide $`a`$. Independently, the row pairs nontrivially with $`e`$ with probability $`1-1/\ell`$. Different $`q`$ use independent components of (5). A union bound over the nonzero kernel vectors gives the following upper bound on the limiting upper proportion of tuples for which the selected matrix fails to have full column rank.

```math
(\ell^k-1)\prod_{q\in Q}
\left(1-\frac{2(1-1/\ell)}{q-1}\right). \tag{8}
```

The estimate is uniform in $`a`$, since for fixed $`Q`$ only finitely many residue vectors of $`a`$ occur. Forgetting ordering and orientation costs at most a factor $`2^k k!`$ in a proportion, since every product has between one and that many representations. Every product failing (1) fails the rank test for all its representations. Take the upper limit as $`Y\to\infty`$ first, then enlarge the fixed finite sets $`Q`$. The divergent reciprocal sum makes (8) arbitrarily small. This proves the first family. For $`a=k=h=1`$ the two split residue classes each have positive relative density among split primes, proving the separate prime assertions.

## Allowing the inert part to vary

It remains to justify summing over $`a`$. Let $`f`$ be the indicator of positive odd integers with only inert prime factors, including $`1`$. Put $`A(X)=\sum_{d\le X}f(d)`$ and $`H(X)=\sum_{d\le X}f(d)/d`$. We need only the elementary bounds

```math
H(X^{3/4})\gg H(X), \qquad A(X)\asymp XH(X)/\log X. \tag{9}
```

Write $`\Psi(z)=\sum_{r^j\le z}\log r`$, summing over inert primes $`r`$ and $`j\ge1`$. By the prime number theorem modulo eight and the negligible contribution of higher powers, $`\Psi(z)\sim z/2`$. Partial summation gives $`\sum_{r^j\le X}(\log r)/r^j\sim\frac12\log X`$. Expanding the logarithm over prime powers gives

```math
\begin{aligned}
\tfrac34(\log X)(H(X)-H(X^{3/4}))
&\le \sum_{d\le X}\frac{f(d)\log d}{d}
\\&=\sum_{r^j\le X}\frac{\log r}{r^j}H(X/r^j)
\\&\le (\tfrac12+o(1))(\log X)H(X).
\end{aligned}
```

This proves the first bound. Likewise $`\sum_{d\le X} f(d)\log d=\sum_{u\le X}f(u)\Psi(X/u)`$. The right side is $`O(XH(X))`$, and restricting to $`u\le X^{3/4}`$ gives a lower bound $`\gg XH(X^{3/4})`$. Bound $`\log d`$ above by $`\log X`$ for the lower estimate of $`A(X)`$. For the upper estimate, separate $`d\le\sqrt X`$ and use $`\log d\ge\frac12\log X`$ on the rest. This proves (9).

Let $`B_k`$ be the products of exactly $`k`$ split primes, and $`M_k(X)=\sum_{b\in B_k,\ b\le X}A(X/b)`$. This counts the second family by unique decomposition. For each fixed $`b`$, (9) gives $`A(X/b)\gg A(X)/b`$ for all sufficiently large $`X`$, with an absolute implied constant since eventually $`X/b\ge X^{3/4}`$. The sum of $`1/b`$ over $`B_k`$ diverges, already on $`b=7^{k-1}r`$ with $`r`$ split prime. Taking arbitrarily large finite subsums proves $`A(X)=o(M_k(X))`$.

For any $`\delta\gt0`$ the first family gives a cutoff $`Y_0`$ beyond which the exceptional proportion is at most $`\delta`$, uniformly in the inert part. Summing first over $`a`$ with $`X/a\ge Y_0`$ gives at most $`\delta M_k(X)`$ exceptions. The other terms all have $`b\lt Y_0`$ and contribute $`O_{Y_0}(A(X))=o(M_k(X))`$. Letting $`\delta`$ decrease to zero proves the second assertion.

## An exact test for individual parameters

There is a complementary finite decision procedure for (1). For a nonzero allocation $`e`$ in (3) take $`w=\epsilon`$ and work modulo $`p^2-1`$. Iterate

```math
(T,S)\longmapsto(3T+4S,2T+3S)
```

until the initial pair returns. This is multiplication by $`\epsilon^2`$, invertible even at this composite modulus. Test $`S^2\equiv T^2\equiv1\pmod{p^2-1}`$ using squares, since square roots of one need not be signs. All units of norm minus one are covered up to a common sign, which has no effect on the test. If a cycle hits, the same congruences recur at arbitrarily large positive indices. The real embedding of the seed is positive and grows without bound, while its conjugate tends to zero. Consequently $`x=(S^2-p^2)/(p^2-1)`$ gives arbitrarily large positive integers satisfying (2) with $`p^2\nmid x`$. Conversely any failure of (1) gives such a hit by (3). Thus (1) is equivalent to no hits over the finitely many nonzero allocations.

For a split prime there are just two nonzero allocations, exchanged by conjugation up to a unit. One cycle suffices, starting with $`\epsilon\pi^2`$ for $`N\pi=p`$. The [replay](check_split.py) compares this exact test with the certificate restricted to $`\ell=3`$, trying every possible auxiliary prime in that test since any such prime divides $`p-1`$ or $`p+1`$.

| Primes up to 2000 | Total | Satisfy (1) | Certified by cubic characters |
|---|---:|---:|---:|
| 1 modulo 8 | 68 | 25 | 2 |
| 7 modulo 8 | 78 | 33 | 5 |

This small range illustrates why (8) gives no useful small cutoff. For the 88 primes failing (1) there are infinitely many exceptional third entries. This says nothing by itself about the existence of a fourth.

## Examples and a limitation of congruence tests

The [exact replay](check_split.py) checks the following certificates. In each row a pair $`(A,B)`$ represents $`A+B\sqrt2`$. The last column lists the ratios raised to $`(q-1)/\ell`$ in the indicated finite field, in factor order. The first four parameters take $`h=1`$.

| $`p`$ | (A, B) | $`\ell`$ | $`(q,t_q)`$ | Powers |
|---|---|---|---|---|
| 617 | (25, 2) | 3 | (103, 38) | 56 |
| 631 | (27, 7) | 3 | (79, 9) | 23 |
| 205 = 5 × 41 | (7, 2) | 3 | (103, 38) | 46 |
| 32777 = 73 × 449 | (9, 2), (29, 14) | 3 | (241, 22) | 15, 225 |
| same | same | 3 | (607, 194) | 1, 210 |
| $`617^2`$ | (25, 2) | 3 | (103, 38) | 56 |
| $`1201^4`$ | (43, 18) | 5 | (601, 222) | 432 |

For $`32777`$, taking $`15`$ and $`210`$ as the respective generators of the cube roots of unity yields rows $`(1,2)`$ and $`(0,1)`$. Neither alone suffices. The replay also multiplies out each possible factor allocation in (3) and checks whole cycles under $`3+2\sqrt2`$ modulo the indicated primes, independently of the character calculation. This excludes 26 unbalanced orbits across the six examples.

There are genuine exceptions to (1). For $`(p,n,x)=(7,6,5)`$ and $`(17,36,322)`$ we obtain triples with $`p^2\nmid x`$. For instance the three required values for the first are $`78,36,66`$. Neither triple by itself gives a quadruple.

There is also a reason a fixed list of congruences on the **last** pair cannot finish these cases. Fix any actual third entry $`c`$ and any modulus $`M\ge1`$. There are arbitrarily large distinct positive entries $`d`$ satisfying both triangularity tests with $`n,2n`$ exactly and with $`8cd+p^2`$ a square modulo $`M`$. Indeed choose arbitrarily large $`j`$ for which $`(3+2\sqrt2)^j`$ is one modulo $`(p^2-1)M`$ in $`R`$, possible by finiteness of the unit group of the quotient. Write

```math
U+V\sqrt2=\epsilon(3+2\sqrt2)^j,\qquad
d=p^2\frac{V^2-1}{p^2-1}.
```

Then $`V\equiv1\pmod{(p^2-1)M}`$, so $`M\mid d`$. The norm equation gives (2) with $`x=d`$, $`S=pV`$, $`T=pU`$, and $`8cd+p^2\equiv p^2\pmod M`$. This leaves the actual square condition over the integers unresolved.

## Scope and prior work

- **Attribution.** [Conjecture 1.3, p. 2](https://arxiv.org/pdf/2611.25270v1#page=2) concerns odd indices and prime parameters in the inert classes. The [original proof](https://github.com/1337isnot1337/solved-conjectures/blob/2dbd8356e3eab94f37dd48f97c65e424c2f6cf8d/results/filipin-fujita-jurasic-triangular-dn-quadruples/PROOF.md) and [review](https://github.com/1337isnot1337/solved-conjectures/blob/2dbd8356e3eab94f37dd48f97c65e424c2f6cf8d/results/filipin-fujita-jurasic-triangular-dn-quadruples/REVIEW.md) cover that problem. [@orda-aska’s supplement](https://github.com/1337isnot1337/solved-conjectures/blob/2dbd8356e3eab94f37dd48f97c65e424c2f6cf8d/results/filipin-fujita-jurasic-triangular-dn-quadruples/INERT.md) in [PR 2147](https://github.com/1337isnot1337/solved-conjectures/pull/2147) excludes two entries divisible by the parameter squared, for any odd parameter. The additional results here are the character test, the density statements for split factors, the period test and the limitation of a fixed final-pair sieve. The analytic input is Landau’s equidistribution theorem as stated by [Paul Pollack and Lee Troupe](https://doi.org/10.1017/S0004972716001325).
- **Bounded search, 14 December 2026.** A search by arXiv identifier, author names, triangular pairs, extendibility, split factors and density in the repository, GitHub issues and PRs, arXiv, DataCite, OpenAlex, Crossref and web indexes found no earlier proof of these density statements. The cases $`n=10,28`$ cited on page 1 of the source correspond to $`p=9,15`$, both inert products. [The FIGURATE survey](https://grandchallenge.github.io/MATH-PROGRAMME/campaigns/FIGURATE_PILOT_001/) distinguishes triangular outputs from tuples whose entries are triangular. Only the former apply here. This search cannot certify priority.
- **Nearby computations and bounds.** The [cooldma search](https://github.com/cooldma/Math/tree/main/TriangularDn-2611.25270) targets the original odd-index prime cases. [Corollary 3(iii) in Dugongue’s note](https://github.com/Dugongue/MathProofs/tree/8d40efc3a6aac7e033b65344b4b432a81cb97575/PerturbedQuadraticValueSetsAreMultiplicativelyPrimitive) gives a logarithmic upper bound on the number of third entries up to a cutoff for a fixed pair. That bound allows infinitely many exceptions to divisibility. The quantifiers in (1) range over every third entry, varying the parameter in the density estimate.
- **Verification.** Written self-audit, exact examples and a finite census of split primes through 2000. A [second enumeration](check_periods.py) uses reduced Pell representatives and a direct search over small entries. Neither computation verifies the density argument or the cited theorem on two divisible entries. No independent review, external refereeing or Lean verification of this supplement is claimed.
