# A height bound for the Konavle family

The [subsequent classification](../konavle/) excludes a genuine septuple in this family without a height bound. This page presents the earlier sieve and the original conditional reduction. For the full argument see [the arithmetic appendices](../konavle/#companion-proofs).

**Theorem (computer-assisted).** Suppose the seven functions of the
[Konavle construction, Paper 130 v2](https://rstation.ai/problems/diophantine_septuple/papers/130/v2)
give seven distinct nonzero rationals and all 21 products plus one are squares.
Write $u=a/b$ for its parameter, and $x_2$ for the second member in that paper.
For a reduced rational $A/B$ with $B>0$, set $H(A/B)=\max(|A|,B)$. Then

$$
H(u)>10^{10^{115}} \qquad\text{and}\qquad H(x_2)>10^{10^{115}}.
$$

In particular the numerator or denominator of the second member would need
more than $10^{115}$ decimal digits. The proof covers both signs and allows a
square root to be zero. It gives **a finite bound in one family**. Larger
points in the same family and septuples outside it remain possible. There is
no claim of priority or of a full Lean formalization of this proof.

## Reproduce the certificate

Run the following commands from the repository root with Python 3.10 or
later. The scripts use the standard library, integer arithmetic and exact
fractions. Assertions must be enabled.

```sh
python3 families/test_konavle.py -v
python3 families/verify.py
python3 families/dyadic.py
```

[arithmetic.py](arithmetic.py) checks the source identities, descent bounds,
height inequalities and small points. [verify.py](verify.py) checks every
prime in [primes.json](primes.json), the required group relations and the
sieve. The list supplies witnesses. Its selection need not be trusted, and
the proof does not assume that it contains all suitable primes.
[test_konavle.py](test_konavle.py) checks the example from the paper, the
degeneracies, both charts, direct enumeration against both compressed sieve
encodings in small grids, and rejection of invalid input primes.

The calculations below rely on standard theorems about elliptic curves.
The scripts verify the finite steps of the argument. They do not prove
those general theorems.

## 1. A necessary square

Use the affine chart $u=a/b$, $w=d/b$ of the source in Paper 130, §§1–2.
Here $w^2=129u^4+48u^2+48$. There are no rational points over $u=0$ or
infinity, since 48 and 129 are nonsquares. Set $t=u^2$ and let

$$
\begin{aligned}
p&=4-t, & q&=2+t, & s&=4+5t, & e&=1+t+t^2,\\
n&=4-21t-75t^2-52t^3, && g=8+42t+9t^2-107t^3-87t^4.
\end{aligned}
$$

The last pair is $x_{6,7}=24u^3q(3g\pm sew)/(pn^2)$. The second member
is $p^2/(12u q)$, which vanishes for $p=0$. A rational-square root $t$ of
$n(t)=0$ would have numerator dividing 4 and denominator dividing 52, both
squares. The possibilities $1/4,1,4$ all fail. Hence a genuine septuple
requires the square condition from §7 of Paper 130,

$$
\begin{aligned}
(pn)^2(1+x_6x_7) &= \psi(t),\\
\psi(t) &= 2704t^8-8t^7+37057t^6+85798t^5+47617t^4\\
 &\qquad+17200t^3-1184t^2-2816t+256.
\end{aligned}
$$

After clearing denominators the identity has degree at most 14 in $t$.
The verifier checks it at 15 distinct integers. We need only this necessary
condition and the stated member formulas.

## 2. Passing to an elliptic curve

The following four absolute parameter values cannot work. Changing the
sign of $u$ negates the members. Changing the sign of $w$ interchanges
members 3 and 4, and 6 and 7. The table uses positive $u,w$.

| $u$ | $w$ | Failure |
|---|---|---|
| $1$ | $15$ | $x_1=0$ |
| $2$ | $48$ | $x_2=0$ |
| $1/2$ | $33/4$ | $x_4=0$ |
| $1/5$ | $177/25$ | $x_5=x_6=85/132$ |

For the remaining points define

$$
X=\frac{15w+153u^2+72}{2(u-1)^2},\qquad
Y=\frac{(51u+24)X+936(u+1)}{5(u-1)}.
$$

Then $S=(X,Y)$ lies on $E:Y^2=X^3-24X^2-1404X$. To see this, put
$C=(u-1)^2X^2-(153u^2+72)X-1404(u+1)^2$.
Squaring the expression for $15w$ gives $C=0$, so $X\ne0$.
With $L=(51u+24)X+936(u+1)$ one has

$$
L^2-25(u-1)^2(X^3-24X^2-1404X)=-(25X+624)C.
$$

The two linear forms $A=5Y+24X+936$ and $B=5Y-51X-936$ satisfy
$A=uB$. Translation by $T=(0,0)$ takes $S$ to
$S'=(-1404/X,1404Y/X^2)$. At that point $A'=-uB'$ because
$(u-1)X^2(A'+uB')=-936C$. All the displayed polynomial identities are
checked in `check_identities` by interpolation after substitution.

This gives two charts. When $A=B=0$, we use $-A'/B'$. They cannot both
be indeterminate over the rationals. Otherwise $X=X'=-624/25$, contradicting
$XX'=-1404$. Translation therefore changes the sign of $u$ and preserves
the square test. In particular it suffices to sieve the free coefficients
of $S$ and ignore the choice of its torsion translate.

## 3. Why the basis is complete

We use the points

$$
P=(-27,27),\quad Q=(-26,52),\quad R=(-18,108),\quad T=(0,0).
$$

This basis was reported in [the discussion of the Konavle source](https://rstation.ai/r/diophantine_septuple/posts/128)
in the comment with attachment `konavle_source_basis.zip`. Here we give a
separate verification which avoids a dependence on a computer algebra
system's rank and saturation routines.

### Rank upper bound

For $y^2=x^3+ax^2+bx$ the
[2-isogeny descent formula, Dixit, Murty and Pathak, §2](https://www.imsc.res.in/~anupdixit/rankproblem.pdf#page=2)
gives $2^{r+2}$ as the product of the two image sizes for the models
$(a,b)=(-24,-1404)$ and $(-2a,a^2-4b)=(48,6192)$. A class is represented
by a signed squarefree divisor $d$ of the relevant constant $b$. It must
admit a solution with coprime $U,V$ to

$$
N^2=dU^4+aU^2V^2+(b/d)V^4.
$$

Indeed away from primes dividing $b$ the valuation of a nonzero
$x$-coordinate is even whenever it is nonzero. Substitution of
$x=dU^2/V^2$ gives the equation. The identity and the two-torsion point
give the classes of 1 and $b$, covered by allowing one coordinate to vanish.
The second model excludes $d<0$ over the reals since $a^2<4b$ there and
the quartic would be negative for any nonzero pair.

At least one coordinate is odd. Scale it to 1 modulo 256 and enumerate
the other. This gives the two upper lists

$$
\{-39,-26,-3,-2,1,6,13,78\},\qquad \{1,3,43,129\}.
$$

Thus $2^{r+2}\le 8\cdot4$, giving $r\le3$.

### A height comparison with explicit constants

Write $x=N/D$ in lowest terms, using $(N,D)=(1,0)$ at the identity.
Take $h=\log_2\max(|N|,32D)$ and let
$\lambda(S)=\lim_{k\to\infty}4^{-k}h(2^k S)$.
This is the full canonical $x$-height in bits. Multiplying $D$ by 32
changes the naive height by a bounded amount and leaves its limit
unchanged. We use the quadratic form and torsion properties of the
[canonical height, Genao, §8.9, Theorem 8.9.2](https://tylergenao.com/wp-content/uploads/2025/07/notes-on-the-arithmetic-of-elliptic-curves-july-6-2025.pdf#page=160),
with the corresponding constant change of normalization.

The duplication formula gives the unreduced pair

$$
F=(N^2+1404D^2)^2,\qquad G=4ND(N^2-24ND-1404D^2).
$$

Put $H=2^h$. Then $F\ge H^4$ and
$\max(F,32|G|)\le\max(1405^2,128\cdot1429)H^4<2^{30}H^4$.
Every prime dividing both $F$ and $G$ is in $\{2,3,13,43\}$.
It cannot divide $D$. If it divides $N$ it divides 1404. Otherwise, away
from 2 and 3, with $z=N/D$ modulo the prime we have
$z^2=-1404$ and $24z=-2808$. Thus it divides
$117^2+1404=15093=3^3\cdot13\cdot43$.

For each of those four primes the verifier lifts the common roots of
$F(z,1),G(z,1)$ one digit at a time. None survive modulo
$2^7,3^7,13^3,43^2$, respectively. The common divisor is at most
$2^6\cdot3^6\cdot13^2\cdot43=339049152<2^{30}$.
Consequently $|h(2S)-4h(S)|\le30$ and summing the geometric series gives
$|\lambda(S)-h(S)|\le10$.

### Independence and saturation

For each basis point and pairwise sum we perform five exact doublings.
If the resulting weighted maximum has bit length $k$, then
$4^5\lambda$ lies between $k-11$ and $k+10$. Polarization bounds each
off-diagonal entry of the Gram matrix. Subtracting and adding the sum of
the absolute off-diagonal bounds in each row places every eigenvalue in
$[1681/2048,8626/2048]$. In particular, for all real coefficient vectors
$v$ the extended form satisfies

$$
\tfrac12\Vert v\Vert^2 \le \lambda(v)\le \tfrac92\Vert v\Vert^2.
$$

This proves independence. By the rank bound and Mordell–Weil theorem,
every rational point has real coordinates in this basis modulo torsion.
Subtract integer multiples of $P,Q,R$ to place them in $[-1/2,1/2]^3$.
The remainder has $\lambda\le27/8$, so $h<14$.

An affine rational point has denominator $D=b^2$ since negative
valuations of $x$ are even. For all $32b^2\le2^{14}$ and $|N|\le2^{14}$
with $\gcd(N,b)=1$, test whether
$N(N^2-24Nb^2-1404b^4)$ is an integer square. All 58 resulting
$x$-coordinates occur among combinations of $P,Q,R$ with coefficients
from $-4$ through 4 and an optional $T$. The other sign of $y$ is covered
by negation. The identity is already in the subgroup, proving

$$ E(\mathbb Q)=\mathbb Z P+\mathbb Z Q+\mathbb Z R+\{O,T\}. $$

## 4. The sieve

For each witness prime $p$ the verifier checks primality and good
reduction directly. Primes $2,3,5,13,43$ are excluded. The discriminant
is $2^{12}3^8 13^2 43$. Reduction is a group homomorphism at a good prime.
The chart at a reduced affine point is used only when its denominator
is invertible. If both linear forms vanish we try the translated chart.
A vanishing denominator with no usable chart is always retained. At
the identity we retain the point as well. If a chart is valid, a rational
square must reduce to a square or zero. Hence rejecting a nonsquare unit
cannot discard a solution.

Write $v=(i,j,k)$ for the free coefficients. At modulus $M$ we lift each
survivor to $v+M(x,y,z)$ for $0\le x,y,z<q$. For every prime attached to
this step, $Mq$ annihilates each reduced generator, so this test applies to
the entire lifted class modulo $Mq$.

In the initial phase the verifier builds the finite subgroup generated
by the three reductions. A triangular coordinate table gives the index of
any linear combination. All transitions by each of the three generators
are checked against point addition. Each prime supplies a bit mask of the
$q^3$ acceptable lifts. Intersecting these masks gives the following counts.

| Modulus | Surviving classes |
| ---: | ---: |
| 2 | 8 |
| 4 | 64 |
| 8 | 512 |
| 24 | 7,400 |
| 120 | 88,898 |
| 840 | 140,688 |
| 1,680 | 37,724 |
| 5,040 | 1,232 |
| 10,080 | 72 |
| 110,880 | 24 |

Projecting to the divisor 55,440 leaves exactly the following eight
classes, represented by small triples. Projection is used only to obtain a
necessary condition. Each row represents an actual boundary point when the
triple is taken literally.

| Free coefficients $v$ | $u$ at $iP+jQ+kR$ |
|---|---|
| $(-1,-1,-1)$ | $-1/5$ |
| $(-1,-1,0)$ | $2$ |
| $(-1,-1,1)$ | $1$ |
| $(-1,0,0)$ | $1/2$ |
| $(0,-1,1)$ | $1/2$ |
| $(0,0,0)$ | $1$ |
| $(0,0,1)$ | $2$ |
| $(0,0,2)$ | $-1/5$ |

Now take each successive prime $q$ from 13 through 139. For the selected
witness primes $p$, the verifier checks that $U=MR$ has order $q$ after
reduction and finds $MP=aU$, $MQ=bU$ by enumeration. For each boundary
representative $v$ the test therefore depends on the lifts only through
$ax+by+z$ modulo $q$. A cyclic shift gives all admissible $z$ at once
for a fixed pair $(x,y)$. Intersecting over the primes leaves just the lift
$(0,0,0)$ for each boundary representative at every step. This considers
every lift and makes no distribution assumption about quadratic residues.

Across both phases there are 736 distinct witness primes. At the end,
the free coefficient vector is congruent to one of the eight rows modulo

```text
M = 240351519614380561620221595159598561376792031676810394160
```

### Six further lifts

[dyadic.py](dyadic.py) starts from this $M$ and the eight representatives.
For each step it tries shifts $b+N_j w$, with $N_0=M$, $N_{j+1}=2N_j$.
The shifts run over triples modulo $q$ with at least one odd component.
Each witness prime is used only after checking that $qN_j$ kills the
three reductions. With $q=4$ on the first five steps, 448 odd shifts
are excluded at each step. With $q=8$ on the sixth, all 3,584 odd shifts
are excluded. There are 52 distinct witness primes in this part.
Projection at each step proves the extra factor two. It would not by
itself justify an extra factor $q$.

```text
N = 64M = 15382497255320355943694182090214307928114690027315865226240
```

## 5. Converting the certificate to the stated bound

The eight exact vectors are degenerate even after adding $T$. Therefore
some coefficient has absolute value at least $N-2$, and the height
inequality gives $\lambda(S)\ge (N-2)^2/2$.

Write $u=a/b$ in lowest terms with $b>0$. Then $b^2 w$ is an integer,
since its square is integral, and $|b^2w|\le15H(u)^2$. In the displayed
formula for $X$ the unreduced numerator is bounded by $450H(u)^2$ and
32 times the denominator by $256H(u)^2$. Consequently
$\lambda(S)\le 2\log_2 H(u)+19$, and

$$
\log_2 H(u)\ge\frac{(N-2)^2-38}{4}>4\cdot10^{115}.
$$

Since $2^4>10$, the first claim follows. For the second, write

$$
x_2=\frac{(4b^2-a^2)^2}{12ab(2b^2+a^2)}.
$$

Put $J=4b^2-a^2$. Coprimality gives
$\gcd(J,b)=1$, $\gcd(J,a)\mid4$, and
$\gcd(J,2b^2+a^2)\mid6$. Cancellation is bounded by $12\cdot16\cdot36=6912$.
If $b\ge|a|$ the numerator is at least $9H(u)^4$. When $|a|>b$ and
$b\ge|a|/4$, the absolute denominator is at least $3H(u)^4$.
In the remaining case the numerator is at least $9H(u)^4/16$.
Thus $H(x_2)\ge H(u)^4/12288$, proving the second claim.

The eight residue classes still contain infinitely many integer vectors.
The sieve cannot distinguish the known boundary points from all of their
congruent lifts using just these primes. A proof for all heights would
need a further argument.

## 6. Conditional calculation on cover 849

The [argument in §6](../report/diophantine-septuple-en.pdf#page=13)
uses the [square-class support](https://rstation.ai/r/diophantine_septuple/posts/128#comment-gbicS3pbU9McFtwT),
the [full descent](https://rstation.ai/problems/diophantine_septuple/papers/138/v1)
and the [dyadic analysis, revision 14](https://rstation.ai/r/diophantine_septuple/posts/128#comment-BGzYAqCex9aE5i4I).
The numerical label refers to this specific ordered basis. Under the
support assertion, thirteen independent residue characters associate
the eight surviving coefficient classes to the four labels uniquely.
For 849 the two representatives are related by a reflection that fixes
the source parameter. After an optional torsion translation we have
$u\equiv1\bmod1024$ and $u^2\equiv1\bmod283$.

Given the Selmer and local inputs, the sum of signature bits 1, 6, 16
is the first-coordinate nonsquare character at the place above 283
where $\theta=264$. The character is zero on all 40 eligible reductions
among the 288 points. It would be one if the first two signs differed.
The same-sign argument is taken from the cited work. Conditional on it
and the other explicit inputs, this step leaves 561, 769 and 4096 with two
coefficient classes each before the subsequent analysis of 769 and 561. The height bound above does not use these data.

```sh
python3 families/mask849.py
mkdir -p build
curl -fL 'https://rstation.ai/api/v1/comments/BGzYAqCex9aE5i4I/attachment?revision=14' -o build/dyadic.zip
python3 families/mask849.py build/dyadic.zip
```

The first command is offline. The optional second run checks the ZIP
against SHA-256
`8d4fd65a3b4c674bffc3d029a39b368a36f98f2ead24db5dfdc6f2274e102041`
before reading its JSON tables. No code in the archive is executed.
The checks reconstruct the residues, the rank of the supplied matrix,
the prescribed quotient basis and its three localizations. They do not
establish the completeness of the Selmer constraints or regenerate the
class-group, local half-point or analytic certificates. The source of
those assumptions is specified in the preprint.

## 7. A common sign and the remaining quartics

The [supplement](../report/konavle.pdf) uses the source congruence, the
support and class assignment, and the inclusion of the global Kummer
image in the supplied seven-dimensional spaces. It uses an additional
isogeny pairing on 849 only. With those hypotheses the three local
signs agree on each of the four covers. The maximal division argument
leaves five necessary alternatives over $K=\mathbb Q(\beta)$ of degree
eight. The depth below is measured after orienting $u$ near its control.

| Cover | Control $u_0$ | Remaining representatives | Lower bound on $\operatorname{ord}_2(u-u_0)$ |
|---|---|---|---|
| 561 | $1/2$ | 32 | 13 |
| 769 | $2$ | 96 | 21 |
| 849 | $1$ | none after the pairing | — |
| 4096 | $1/5$ | 32, 80, 112 | 15 |

The [five equations](quartics.json) have the form
$Z^2=cX^4+A_0X^2Y^2+(B_0/c)Y^4$ with $XY\ne0$. All coefficients
use the power basis ordered by increasing exponent. The subsequent notes on
[769](../case769/konavle-769.pdf), [561](../case561/konavle-561.pdf)
and [4096](../case4096/konavle-4096.pdf) exclude all $K$-points on all
five quartics without a height bound. See the certificates and instructions
for [769](../case769/), [561](../case561/) and [4096](../case4096/).
The [classification](../konavle/konavle-exclusion.pdf) proves the descent inputs and
excludes word 32 on 849 by a sixth quartic without assuming a pairing row.
See the [reproduction guide](REPRODUCE.md) for the scope of the checks.
