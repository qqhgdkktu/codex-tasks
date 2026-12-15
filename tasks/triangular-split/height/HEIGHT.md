# How often can a triangular pair extend?

**Research note · 15 December 2026.** Proposed results submitted for review. [Scope and credits](README.md) · [Audit and related work](AUDIT.md) · [Reproduction](README.md#reproduction)

## Statements

Let $`p\gt 1`$ be odd, $`D=p^2-1`$ and $`n=D/8`$. An extension means four distinct positive integers $`n,2n,c,d`$ with $`c\lt d`$ such that each product of distinct entries plus $`n`$ is triangular. The pair itself works since $`2n^2+n`$ is triangular.

**Proposition A.** In any extension, $`T=\sqrt{2Dc+p^2}\lt p^{20}`$. This assertion places no restriction on the factorization of $`p`$ or on the size of $`d`$.

**Proposition B.** For any fixed $`K\gt 1`$ and $`\eta\gt 0`$, the number of odd $`p\le H`$ admitting even one positive third entry $`c`$ for $`\{n,2n\}`$ with $`T\lt p^K`$ is $`O_{K,\eta}(H^{2/3+\eta})`$. Among primes it is $`O_{K,\eta}(H^{1/2+\eta})`$. This proposition is elementary and does not use A.

**Consequence.** The same estimates bound the numbers of parameters admitting a quadruple, by A with $`K=20`$. In particular the exceptional parameters have density zero among **all** odd integers, without bounding the number of split prime factors. They allow infinitely many exceptions. They do not prove non-extendibility for every split prime. They do not assert divisibility of arbitrarily large third entries.

**Proposition C, with computation.** There is no extension for any odd $`3\le p\le2000`$. The finite part uses the integral calculations supplied with this note. Its coverage of unbounded entries depends on the estimates below.

In [Filipin, Fujita and Jurasić, Conjecture 1.3](https://arxiv.org/pdf/2611.25270v1#page=2), $`n=2k^2\pm k`$ with $`k`$ odd and $`p=4k\pm1`$ prime. Such $`p`$ are $`3,5\bmod8`$. We allow every odd $`p\gt 1`$, including composite parameters and primes $`1,7\bmod8`$. The analytic input here comes from [Cinna Davis’s project, Proposition 5.1 and Lemma 7.1](https://github.com/1337isnot1337/solved-conjectures/blob/2dbd8356e3eab94f37dd48f97c65e424c2f6cf8d/results/filipin-fujita-jurasic-triangular-dn-quadruples/PROOF.md). See also [the composite supplement by orda-aska](https://github.com/1337isnot1337/solved-conjectures/blob/2dbd8356e3eab94f37dd48f97c65e424c2f6cf8d/results/filipin-fujita-jurasic-triangular-dn-quadruples/INERT.md). We use the original unscaled entries. This permits $`p\nmid c`$ and $`p\nmid d`$.

## 1. Candidates and seeds

A positive integer $`v`$ is triangular exactly when $`8v+1`$ is a square. Thus we need positive integers satisfying

```math
S^2=Dc+p^2,\qquad T^2=2Dc+p^2,
```

```math
X^2=Dd+p^2,\quad Y^2=2Dd+p^2,\quad Z^2=8cd+p^2.
```

Put $`\epsilon=1+\sqrt2`$, $`\beta=\epsilon^2=3+2\sqrt2`$. Both $`a=T+S\sqrt2`$ and $`b=Y+X\sqrt2`$ have norm $`-p^2`$. Multiplying by an integral power of $`\beta`$ places either in the unique interval representative $`A=t+s\sqrt2`$ with $`p/\epsilon\lt A\le p\epsilon`$. Indeed

```math
t=(A-p^2/A)/2,\qquad s=(A+p^2/A)/(2\sqrt2).
```

Hence $`p/\sqrt2\lt s\le p`$ and $`t^2=2s^2-p^2`$, keeping both signs except $`(-p,p)`$. Conversely they give exactly this interval, since $`s\le p`$ is equivalent to $`p/\epsilon\le A\le p\epsilon`$ for positive $`A`$ and the discarded point is the lower endpoint. For a positive third or fourth entry the exponent in $`A\beta^j`$ is $`j\ge1`$. Both coordinates increase after the first step, which sends $`(t,s)`$ to $`(3t+4s,2t+3s)`$ with positive first coordinate and larger second coordinate. In particular $`T\lt p^K`$ forces $`j=O_K(\log p)`$ since $`a\lt 4T`$ and $`A\gt p/\epsilon`$.

## 2. Counting parameters with a small third entry

Here we prove B before using any simultaneous approximation. Fix a seed and write $`h=\gcd(t,s)`$, $`m=p/h`$, $`t_0=t/h`$, $`s_0=s/h`$. The norm equation gives $`h\mid p`$ and all these integers are odd. In fact $`t_0`$ is odd and $`2s_0^2\equiv 2\pmod8`$. Also $`\gcd(t_0,m)=1`$, since any odd prime dividing both would divide $`s_0`$.

The two nonnegative coprime integers $`(m+t_0)/2,(m-t_0)/2`$ have sum of squares $`s_0^2`$. Parametrize this primitive right triangle, allowing the degenerate pair $`(1,0)`$. For coprime integers $`u\gt v\ge0`$ of opposite parity and a sign $`\sigma`$ one has

```math
m=u^2-v^2+2uv,\quad s_0=u^2+v^2,
```

```math
t_0=\sigma(u^2-v^2-2uv),\qquad 4hu^2=2s+p+\sigma t.
```

In particular $`u^2\le m`$. We use the elementary divisor bound $`\tau(N)\ll_\delta N^\delta`$ for every $`\delta\gt 0`$. To see it, for primes $`r\ge 2^{1/\delta}`$ use $`e+1\le 2^e\le r^{\delta e}`$, absorbing the finite supremum of $`(e+1)/r^{\delta e}`$ for each remaining prime into the constant. Thus a nonzero integer of polynomial size in $`H`$ has $`H^{o(1)}`$ positive divisors, uniformly for fixed $`K`$.

**Small common factor.** Fix $`h\le H^{1/3}`$, $`1\le j\ll_K\log H`$, $`\sigma`$ and $`u\le \sqrt{H/h}`$. For each of the eight triples $`z,x,y\in\{-1,1\}`$ write

```math
U_{xy}+V_{xy}\sqrt2=(x+y\sqrt2)\beta^{-j},
```

```math
F_{zxy}=4hu^2-2V_{xy}-z-\sigma U_{xy}.
```

These integers are determined without $`p`$ or $`v`$. Since $`p^2,T^2,S^2\equiv1\pmod D`$, modulo each odd prime power exactly dividing $`D`$ the three roots are individually signs. At $`2^e\Vert D`$, $`e\ge3`$, a root is a sign modulo $`2^{e-1}`$ because one of the two neighboring even factors has valuation one. Taking the appropriate signs locally and multiplying back by $`\beta^{-j}`$ gives $`t\equiv U_{xy},s\equiv V_{xy}`$ at that modulus. The identity for $`4hu^2`$ yields

```math
D/2\ \mid\ \prod_{z,x,y} F_{zxy}.
```

The signs may differ at every prime. If the product is nonzero it has polynomial size in $`H`$, so only $`H^{o(1)}`$ values of $`D/2`$ and hence of $`p`$ are possible. If it is zero (for instance at $`p=7,c=5`$), for fixed $`h,j,\sigma`$ there are at most eight possible positive values of $`u`$. For each such value simply count all $`v\lt u`$, at most $`\sqrt{H/h}`$ choices, each determining $`p`$. This branch occurs in the data. Both branches together give

```math
H^{o(1)}\sum_{h\le H^{1/3}}\sqrt{H/h}\ \ll\ H^{2/3+o(1)}.
```

**Large common factor.** If $`h\gt H^{1/3}`$ then $`m\lt H^{2/3}`$. Now enumerate $`u,v,\sigma`$ and $`j`$ first, at most $`O_K(H^{2/3}\log H)`$ choices. The coefficient $`S_0`$ of $`\sqrt2`$ in $`(t_0+s_0\sqrt2)\beta^j`$ satisfies $`S=hS_0`$ and $`S_0\gt m`$ because $`c\gt 0`$. Since $`\gcd(h,D)=1`$,

```math
D\mid h^2(S_0^2-m^2)\quad\Longrightarrow\quad D\mid S_0^2-m^2.
```

This last integer is positive, independent of $`h`$ and of polynomial size in $`H`$. It gives $`H^{o(1)}`$ possible $`p`$. For prime $`p`$, the alternatives are just $`h=1`$ and $`m=1`$. The first count becomes $`H^{1/2+o(1)}`$ and the second $`H^{o(1)}`$. This proves B.

## 3. Simultaneous approximation at a rational argument

Set $`q=TX`$, $`P=4nZ`$, $`U=SY`$, $`x=p^2/T^2`$, $`\theta_\pm=\sqrt{1\pm x}`$, $`\delta_-=\theta_--P/q`$ and $`\delta_+=\theta_+-U/q`$. Direct expansion gives

```math
q^2\theta_-^2-P^2=p^2(T^2-p^2-16n^2),
```

```math
q^2\theta_+^2-U^2=p^2 S^2.
```

Assume $`T^2\gt 27p^6`$. Then $`x\lt 1/49`$, both errors are positive and $`U^2-q^2=p^2(X^2-S^2)\gt 0`$. Dividing the differences of squares by the sums and using $`\theta_-\gt 1/2`$ gives

```math
0\lt \delta_-+\delta_+\lt 4p^2T^2/q^2.
```

In addition $`\delta_-/\delta_+\gt (T^2-p^2-16n^2)/S^2\gt 3/2`$. Indeed $`\theta_++U/q\gt 2\gt \theta_-+P/q`$, $`2S^2=T^2+p^2`$ and $`T^2\gt 7p^2+64n^2`$.

**The denominator change.** The cited Proposition 5.1 uses $`M=1/x`$ integral. We specify which steps persist for rational $`M`$. Its degree-$`\le k`$ residue polynomials $`p_{ij}`$ satisfy $`2^{3k-1}p_{ij}\in\mathbb Z[x]`$, and their determinant is a nonzero constant times $`x^{3k}`$. These are polynomial statements. For $`L_i=p_{i0}+p_{i1}\theta_-+p_{i2}\theta_+`$ the unscaled bounds of its proof are

```math
|p_{ij}(x)|\le \sqrt{\frac{1+1.43x}{1-x}}
\left(\frac{3\sqrt3}{2}(1+1.43x)\right)^k\,(j=1,2),
```

```math
|L_i(x)|\le\frac{27}{64(1-x)}
\left(\frac4{27(1-x^2)}\right)^k x^{3k}.
```

The appendix proves these estimates for real $`x`$ and supplies the polynomial and determinant arguments for every order. The first uses the Cauchy circle of radius $`1-1/\sqrt3`$ about each of $`-1,1`$. The second follows by bounding the branch-cut integral on $`0\lt w\lt 1`$ using $`w^2(1-w)\le4/27`$. The bounds require only real $`0\lt x\le1/49`$. Here use the integer matrix $`B_{ij}=2^{3k-1}T^{2k}p_{ij}(p^2/T^2)`$. In particular no division by a power of $`p`$ is assumed. The bounds become

```math
|B_{ij}|\lt (22T^2)^k\ (j=1,2),\qquad
|2^{3k-1}T^{2k}L_i|\lt \left(\frac{6p^6}{5T^4}\right)^k.
```

Some row has nonzero integer product with $`(q,P,U)^t`$. Therefore

```math
1\le q\left(\frac{6p^6}{5T^4}\right)^k+
\frac{4p^2T^2(22T^2)^k}{q}.
```

The following closed intervals are excluded, since on each the right-hand side is at most $`1/2`$.

```math
\left[16p^2T^2(22T^2)^k,\ \frac14\left(\frac{5T^4}{6p^6}\right)^k\right].
```

For any positive integer $`k_0`$ with

```math
\left(\frac{5T^2}{132p^6}\right)^{k_0}\ge1408p^2T^4, \qquad (1)
```

the upper endpoint for each $`k\ge k_0`$ reaches at least the next lower endpoint. Such a $`k_0`$ exists since $`T^2\gt 27p^6`$. Consequently

```math
X\lt 16p^2T(22T^2)^{k_0}. \qquad (2)
```

## 4. A uniform cutoff for the smaller entry

Suppose $`T\ge p^{20}`$. Then (1) holds for $`k_0=4`$ since $`T^4\ge 1408(132/5)^4p^{26}`$. We first exclude nearby entries, then bridge to (2).

**Nearby entries.** Suppose $`X\le16p^2T`$. Define $`R=b/a`$, $`u=p^2/a^2`$, $`v=p^2/b^2`$, and the integer $`I=2TX-SY-4nZ`$. Both $`Y\gt T`$ and $`X\gt S`$, so $`1\lt R\lt 100p^2`$ by $`b\lt 3X`$ and $`a\gt T`$. By the expressions for the coordinates in terms of $`a,b`$,

```math
8Dc=a^2(1-6u+u^2),\qquad 8Dd=b^2(1-6v+v^2),
```

```math
2TX-SY=\frac{ab}{4\sqrt2}(1+3v-3u-uv),
```

```math
P=\frac{ab}{4\sqrt2}\sqrt{F},
```

```math
F=(1-6u+u^2)(1-6v+v^2)+\frac{8D^2p^2}{a^2b^2}.
```

With $`G=1-3u-3v-uv\gt 1/2`$ one has

```math
F-G^2=-8(u-v)^2+4uv-12uv(u+v)+\frac{8D^2p^2}{a^2b^2}.
```

Thus $`|F-G^2|\lt 100p^6/a^4`$ since $`0\lt v\lt u\lt 1/100`$ and $`D\lt p^2`$. Subtracting $`G`$ from $`\sqrt F`$ and using $`abv=p^2/R`$ gives

```math
\left|I-\frac{3p^2}{2\sqrt2 R}\right|\lt \frac{100p^6R}{T^2}.
```

In particular $`|I|\lt 3p^2`$. Put $`J=2\sqrt2 RI-3p^2`$. It cannot vanish, because $`R`$ has norm one and $`\sqrt2 R`$ has negative norm, whereas a nonzero rational has positive norm. Even though $`R`$ need not be integral, $`p^2R=-b\bar a`$ is integral. Hence

```math
N(J)=9p^4-8I^2-6I\sqrt2\,p^2(R-1/R)\in\mathbb Z,
```

since $`p^2/R`$ is conjugate to $`p^2R`$. Explicitly $`\sqrt2 p^2(R-1/R)=4(SY-TX)`$. But $`|\bar J|\lt 12p^2`$ and $`|J|\lt 300p^6R^2/T^2`$, so $`0\lt |N(J)|\lt 36\,000\,000\,p^{-28}\lt 1`$. This excludes the nearby range.

**Four short forms.** The following table specifies $`f=A+B\theta_-+C\theta_+`$. The cited Lemma 7.1 gives $`0\lt \pm f\lt x^m`$ with the sign displayed, because $`x\le3^{-38}\lt 1/65918161`$. The two extra columns give a denominator exponent and an error constant.

| $`A`$ | $`B`$ | $`C`$ | sign of $`f`$ | $`m`$ | $`e`$ | $`L`$ |
|---|---|---|---|---|---|---|
| $`-2`$ | $`1`$ | $`1`$ | $`-`$ | 2 | 0 | 4 |
| $`-x`$ | $`-1`$ | $`1`$ | $`+`$ | 3 | 1 | 4 |
| $`-4x`$ | $`-2+x`$ | $`2+x`$ | $`+`$ | 5 | 2 | 12 |
| $`-64-40x^2`$ | $`32-34x+7x^2`$ | $`32+34x+7x^2`$ | $`-`$ | 8 | 4 | 160 |

Here is a short check independent of the full expansions. The first nonzero Taylor coefficients, at the degrees $`m`$ in the table, are respectively $`-1/4,1/8,1/32,-15/512`$ by the binomial series. Every later coefficient has absolute value at most 146, the largest sum of the absolute coefficients of $`B`$ and $`C`$ combined, since $`|\binom{1/2}{r}|\le1`$. After division by $`x^m`$ the tail is at most $`146x/(1-x)\le146/9999\lt 15/512`$ as $`x\lt 1/10000`$. This gives the asserted signs and upper bounds.

The quantity $`T^e(Aq+BP+CU)`$ is an integer. For the second row use $`Txq=p^2X`$. For the other rows $`T^e`$ clears every denominator. In each row $`-B\delta_--C\delta_+`$ has the sign of $`f`$, using $`\delta_-\gt 3\delta_+/2`$ for the middle rows. Hence the integer is nonzero. Since $`4\max(|B|,|C|)\le L`$, it satisfies

```math
1\le\frac{p^{2m}X}{T^{2m-e-1}}+\frac{Lp^2T^{e+1}}{X}.
```

This excludes the interval from $`4Lp^2T^{e+1}`$ to $`T^{2m-e-1}/(4p^{2m})`$, inclusive. The lower endpoints are $`16p^2T,16p^2T^2,48p^2T^3,640p^2T^5`$. The upper endpoints are

```math
T^3/(4p^4),\quad T^4/(4p^6),\quad T^7/(4p^{10}),\quad T^{11}/(4p^{16}).
```

They reach the next lower endpoints and finally the bound in (2), respectively, since

```math
T\ge64p^6,\quad T\ge192p^8,
```

```math
T^2\ge2560p^{12},
\quad T^2\ge64\cdot22^4 p^{18}.
```

All four follow from $`T\ge p^{20}`$ and $`p\ge3`$. This completes A.

## 5. Bounding the index for small entries

For C only, fix an actual enumerated $`p,c`$ with $`T^2\le27p^6`$. The checker verifies $`p\lt 2000`$, $`c\lt 10^{13}`$ and $`\Delta=cn\lt 10^{18}`$. Write $`b=A\beta^j`$ with the reduced seed for $`d`$. We show $`j\lt 10^{90}`$. This loose cutoff is used only for the congruence argument.

Set $`W=cX+\sqrt\Delta Z`$, $`N=cp^2(c-n)\ne0`$, $`V=cA/\sqrt2`$, $`V'=cp^2/(\sqrt2 A)`$. Directly,

```math
W(cX-\sqrt\Delta Z)=N,
```

```math
W+N/W=2cX=V\beta^j+V'\beta^{-j}.
```

Here $`0\lt |N|\lt 10^{34}`$, $`1/2\lt V,V'\lt 10^{18}`$, $`W\ge cX\gt V\beta^j/2`$ and $`W\le2cX+\sqrt{|N|}\lt 10^{20}\beta^j`$. The upper bound follows by solving the quadratic for $`W`$ or by $`\sqrt{c^2 X^2-N}\le cX+\sqrt{|N|}`$. If $`\Delta`$ is square, $`W`$ is a positive integer dividing $`N`$, giving the index bound immediately.

**A small enough unit when $`\Delta`$ is nonsquare.** An algebraic integer unit $`E\gt 1`$ of norm one in $`\mathbb Q(\sqrt\Delta)`$ exists with $`\log E\lt 10^{21}`$. Here is an elementary estimate. In the continued fraction of $`\sqrt\Delta`$ the complete quotients are $`\alpha=(\sqrt\Delta+P_0)/Q_0\gt 1`$, starting at $`(0,1)`$. For $`a_0=\lfloor\alpha\rfloor`$ the next pair is

```math
P_1=a_0Q_0-P_0,\qquad Q_1=(\Delta-P_1^2)/Q_0.
```

Inductively $`0\le P_i\lt \sqrt\Delta`$, $`1\le Q_i\lt 2\sqrt\Delta`$, $`Q_i\mid\Delta-P_i^2`$. Indeed $`P_1\gt \sqrt\Delta-Q_0`$, and when $`Q_0\gt \sqrt\Delta`$ use $`a_0\ge1`$ to get positivity. Divisibility follows by reducing $`P_1`$ modulo $`Q_0`$, and $`Q_1\lt \sqrt\Delta+P_1`$. Thus there are at most $`4\Delta`$ states. The product of digit matrices with rows $`(a_i,1),(1,0)`$ between two occurrences of a repeated state fixes that complete quotient as a fractional linear map. It has determinant $`\pm1`$ and eigenvector $`(\alpha,1)^t`$ with eigenvalue $`\lambda\gt 1`$ in the quadratic field. The bottom left entry is positive, so $`\lambda`$ is irrational. Each matrix has row sums at most $`2\sqrt\Delta+2`$. Taking $`E=\lambda^2`$ gives $`\log E\le8\Delta\log(2\sqrt\Delta+2)\lt 10^{21}`$. Its integer trace is at least three, so $`E\gt 2`$.

Write $`W=\gamma E^m`$ with $`m\ge0`$ integral and $`1\le\gamma\lt E`$. Both $`W`$ and $`\gamma`$ are algebraic integers in the quadratic field, and $`|\bar\gamma|=|N|/\gamma`$. We have $`m\le10(j+100)`$ and $`h(\gamma)\le\log E+\log |N|`$ for the absolute logarithmic height. Consider

```math
\Lambda=(\gamma/V)E^m\beta^{-j}-1.
```

If it vanished then $`N=VV'=c^2p^2/2`$, forcing $`c=2n`$, which is excluded. From $`W-V\beta^j=V'\beta^{-j}-N/W`$ we get

```math
0\lt |\Lambda|\le(V'/V+2|N|/V^2)\beta^{-2j}
\lt 10^{36}\beta^{-2j}.
```

**Explicit logarithmic estimate.** Apply [Bugeaud, Mignotte and Siksek, pp. 988–989, Theorem 9.4, real case](https://annals.math.princeton.edu/wp-content/uploads/annals-v163-n3-p05.pdf#page=21) (Matveev). The field $`\mathbb Q(\sqrt2,\sqrt\Delta)`$ is totally real of degree $`d_0\le4`$. Use the three positive numbers $`\gamma/V,E,\beta`$, with exponents $`1,m,-j`$. A trivial factor may be dropped. Valid bounds for $`\max(d_0 h(\alpha_i),|\log\alpha_i|,0.16)`$ are $`10^{22},10^{22},10`$. Indeed $`h(V)\lt 100`$ by the bounds on $`A`$ and its conjugate and $`V=cA/\sqrt2`$, and $`h(\gamma/V)\le h(\gamma)+h(V)`$. Also $`h(E)=\log(E)/2`$ and $`h(\beta)=\log(\beta)/2`$. For the logarithms use $`|\log(\gamma/V)|\lt 10^{21}+50`$, $`\log E\lt 10^{21}`$ and $`\log\beta\lt 2`$. With $`B=10(j+100)`$ the coefficient $`1.4\cdot30^6\cdot3^{4.5}\cdot 4^2(1+\log4)`$ is below $`10^{13}`$. Hence

```math
-10^{59}(1+\log B)\lt \log|\Lambda|\lt 100-2j.
```

For $`j\ge10^{90}`$ this is impossible, by checking the endpoint and differentiating $`2j-100-10^{59}(1+\log(10(j+100)))`$. This proves the index cutoff.

## 6. Exhaustive finite checks

The proof of C splits at the two cutoffs already justified. For each of the 999 odd parameters the computation enumerates the seeds of §1 and takes every positive index until $`T\ge p^{20}`$. It retains exactly the integral $`c=(S^2-p^2)/D\gt 0`$ distinct from $`n,2n`$. No condition $`c\gt 2n`$ is imposed. There are 2,631 seed occurrences and 963 retained $`(p,c)`$.

**Middle range.** In 915 cases $`T^2\gt 27p^6`$. The producer finds the first $`k_0`$ satisfying (1) by cross-multiplication. The maximum is 573, at $`p=1205`$. For every seed it enumerates all $`X`$ strictly below (2), filters for integral $`d\gt c`$ distinct from $`n,2n`$, and tests $`8cd+p^2`$ by integer square root. None of the 44,102 tests gives a square.

**Small range.** The 48 other cases have 130 possible pairs of a case and a seed for $`d`$. For a seed $`A`$ write $`X_j`$ for the second coordinate of $`A\beta^j`$. A necessary condition at an odd prime $`r\nmid D`$ is that

```math
D\big(8c(X_j^2-p^2)+Dp^2\big)
```

be a square modulo $`r`$, including zero. This is $`D^2 Z^2`$ for a solution. Whenever $`\beta^M\equiv\pm1`$ in $`(\mathbb Z/r\mathbb Z)[\sqrt2]`$, the condition is periodic modulo $`M`$ in the index. The test verifies this power directly, including when the ring splits.

* At period 5040 use the 58 odd primes below 40,000 with this power property, skipping divisors of $`D`$. For $`p=7`$ also require $`X_j^2\equiv p^2\pmod{48}`$, since $`\beta^{5040}\equiv1\pmod{48}`$. This last check matters, for example, for $`c=110`$. The index $`j=1`$ of the balanced seed would give $`d=49/2`$.
* Every seed except $`(p,p)`$ is eliminated. For that seed only $`j\equiv0,-1\pmod{2520}`$ remain. In the case $`(p,c)=(7,5)`$ all four lifts of those two residues to modulus 5040 survive, so using the smaller modulus is intentional.
* Starting at $`M=2520`$, take the 49 primes $`\ell`$ from 11 through 241 in increasing order. For each live case test $`j=iM`$, $`1\le i\lt \ell`$, by primes with verified period $`M\ell`$. The witness lists are in the receipt. Each such index is rejected by a nonsquare. The identity $`X_{-1-j}=X_j`$ for $`A=p\epsilon`$ handles the second residue family, since $`\epsilon/\beta=1/\epsilon`$. The separate replay checks both families explicitly, including the lifts $`-1+iM`$. Thus each step replaces $`M`$ by $`M\ell`$.
* The final modulus exceeds $`10^{99}`$. If $`j\equiv-1\pmod M`$, the index $`-1-j`$ is a multiple of $`M`$, so the symmetry also applies to negative lifts. The residues $`0,-1`$ modulo the final modulus contain no integer in $`1\le j\lt 10^{90}`$. The proof uses the bound of §5 here. A fixed finite congruence test by itself would still allow infinitely many indices.

**Reproduction.** Run [the three programs](README.md#reproduction) from this directory. The first generates a JSON receipt. The second verifies it. The third checks local identities and constants and can compare a bounded census to the definition of a triangular number.

The receipt records the small cases, the middle rows $`(p,c,T,k_0,\mathrm{count})`$, the base survivors and the lifting primes. The replay enumerates seeds from the primitive right triangles of §2. It uses $`S_{j+2}=6S_{j+1}-S_j`$, a companion matrix, direct sets of quadratic residues and modular division by $`D`$. It recomputes the cases and checks every needed overlap, period and elimination. These implementations were prepared by the same AI assistant. The analytic proofs remain written arguments.

**Link to the earlier census.** For the 146 primes $`p\le2000`$ congruent to $`\pm1\bmod 8`$, the replay tests nonbalanced seeds modulo $`D`$ until it finds a hit or exhausts their cycles. A hit repeats at unbounded positive indices. Since the step matrix is invertible modulo $`p`$, both coordinates cannot vanish there, so $`S^2\not\equiv0\bmod p`$ by the norm equation and $`p\nmid c`$. This recovers the 88 primes where the universal divisibility condition fails. Of the 963 retained cases, 15 small and 166 middle cases lie over these 88 primes, with 13,432 middle-range pairs. The range proof also covers exceptional primes with no retained third entry. The 88 are exceptions to a sufficient divisibility test. The question of a fourth entry requires the separate argument above.

## Appendix. Why the rational normalization works

For completeness we derive the three polynomial facts and the estimates used in §3. The starting construction is [Proposition 5.1 in the upstream proof](https://github.com/1337isnot1337/solved-conjectures/blob/2dbd8356e3eab94f37dd48f97c65e424c2f6cf8d/results/filipin-fujita-jurasic-triangular-dn-quadruples/PROOF.md). We give a coefficient proof of the small linear form and a rational antiderivative argument for the determinant.

Put $`a_0=0,a_1=-1,a_2=1`$ and $`Q(z)=z(z^2-1)`$. For $`k\ge1`$ define the residue of

```math
\frac{(1+xz)^{k+1/2}}{(z-a_i)Q(z)^k}
```

at $`a_j`$ to be $`\sqrt{1+a_jx}\,p_{ij}(x)`$. Use the branch positive on the real interval containing all three nodes. Write $`L_i`$ for the sum over $`j`$. For clarity, $`i,j`$ are row and column indices in this appendix.

**Polynomials.** At $`z=a_j+w`$ the pole order is $`k+[i=j]`$. In expanding the numerator, the term of order $`r`$ in $`w`$, after division by the displayed square root, is

```math
\binom{k+1/2}{r}x^r(1+a_jx)^{k-r}.
```

Here $`r\le k+[i=j]-1\le k`$, so the degree in $`x`$ is at most $`k`$. For $`r\ge1`$ multiplication by $`2^{2r-1}`$ clears the binomial denominator, since $`(1+4w)^k\sqrt{1+4w}`$ has even integral coefficients after the constant term. Indeed the coefficient of $`w^r`$ in the square root is $`2(-1)^{r-1}\binom{2r-2}{r-1}/r`$, twice a signed Catalan number.

The other factors contribute the coefficient of $`w^{k+[i=j]-1-r}`$ from the inverse powers at the two remaining nodes. Unit distances give integers. A distance of two, present only for $`a_j=\pm1`$, has exponent $`k+[i=\ell]`$ for the opposite node $`a_\ell`$. At worst its denominator divides $`2^{2k-r}`$ because $`[i=j]+[i=\ell]\le1`$. This gives the common multiplier $`2^{3k-1}`$, also when $`r=0`$.

**Small linear form.** For $`0\lt x\le1/49`$ expand the numerator on $`|z|=2`$, where the series is uniformly absolutely convergent. In the coefficient of $`x^s`$, the sum of the three residues of the rational part is the coefficient of $`z^{-1}`$ in its Laurent expansion at infinity. Since the denominator is monic of degree $`3k+1`$, this vanishes for $`s\lt 3k`$. At $`s=3k+r`$ the coefficient of $`L_i`$ equals

```math
\binom{k+1/2}{3k+r}[w^r]\frac{1}{(1-a_iw)(1-w^2)^k}.
```

The binomial equals $`(-1)^{r+1}\mathrm B(2k+r-1/2,k+3/2)/\pi`$, by the half-integer gamma formula (or directly by the ratio of successive terms). Substituting the beta integral and summing the absolutely convergent series at $`w=-xu`$ gives

```math
L_i(x)=-\frac{x^{3k}}{\pi}\int_0^1
\frac{u^{2k-3/2}(1-u)^{k+1/2}}
{(1+a_ixu)(1-x^2u^2)^k}\,du.
```

Use $`u^2(1-u)\le4/27`$ on $`k-1`$ factors, leaving the integral of $`u^{1/2}(1-u)^{3/2}`$, equal to $`\pi/16`$. This proves the second estimate of §3. For the first take the residue circle of radius $`\rho=1-1/\sqrt3`$ about $`a_j=\pm1`$. There $`|Q(z)|\ge\rho(1-\rho)(2-\rho)=2/(3\sqrt3)`$, $`|z-a_i|\ge\rho`$, and $`|1+xz|\le1+1.43x`$. Divide the contour bound by $`\sqrt{1+a_jx}\ge\sqrt{1-x}`$.

**Nonvanishing.** Add the radical multiples of columns 1 and 2 to column 0. Its entries are now $`L_i(x)`$, with the same nonzero leading coefficient at degree $`3k`$ in every row. The original determinant has degree at most $`3k`$. It remains to show that the matrix with rows $`(1,p_{i1}(0),p_{i2}(0))`$ is nonsingular.

Suppose a row relation has coefficients $`\lambda_i`$. Then $`\sum_i\lambda_i=0`$. Since the sum of the residues in each row at $`x=0`$ is zero, the rational function

```math
\sum_i\frac{\lambda_i}{(z-a_i)Q(z)^k}
=\frac{N(z)}{Q(z)^{k+1}}
```

has zero residues at all three poles. The quadratic term cancels, so $`\deg N\le1`$. Partial fractions give an antiderivative $`A(z)/Q(z)^k`$ vanishing at infinity, since there are no simple-pole terms. If $`A\ne0`$, its degree $`d`$ is less than $`3k`$. But $`N=A'Q-kAQ'`$ would have degree $`d+2`$, with leading coefficient $`(d-3k)`$ times that of $`A`$. Thus $`A=N=0`$. Evaluating $`N`$ at each $`a_i`$ now yields $`\lambda_i Q'(a_i)=0`$. This proves the required nonsingularity for every $`k`$, including $`k=1`$.
