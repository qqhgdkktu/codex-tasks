# A second computation of the S3457 numerator bound

**Scope.** Write $x=m/d$ with $d>0$ and $\gcd(m,d)=1$. For the six numbers in
record S3457 there is no $x$ satisfying all six square conditions and

$$
0<|m|\le 57862070734444345373810963.
$$

There is no bound on $d$. Both signs and squares equal to zero are allowed.
The calculation concerns this sextuple only. It leaves larger numerators open.
This is a computational cross-check using a second implementation, with the
same underlying substitution and prime sets as the first calculation.

## Rational and local conditions

The driver checks the six distinct nonzero entries and all fifteen original
pairs by rational arithmetic. The entry $5/9$ gives $y^2=1+5x/9$. Since
$x\ne0$, one has $y\ne\pm1$. Write $(y-1)/(y+1)=r/s$ in lowest terms.
Then $rs\ne0$, $r\ne s$, and

$$
5m(s-r)^2=36drs,\qquad rs\mid 5m.
$$

The divisibility follows from $\gcd(rs,s-r)=1$. Replacing $y$ by $-y$
exchanges $r$ and $s$ up to a common sign. No division by $y$ is needed.

For each entry $N/D$, the integer

$$
(5D)^2(s-r)^2+180ND rs
$$

is a square. Indeed it is the product of $(5D(s-r))^2$ with the rational
square $1+(N/D)x$, and a rational square in the integers is an integer square.
The second program tests these expressions at every nonzero point of
$\mathbb F_p^2$, keeping zero among the squares. The Python check uses the
original rational expressions at $(1,z)$ for $z\ne1$ and the leading
coefficients $(36/5)(N/D)$ at $z=1$. The pole is therefore covered.

For $11,13,31,37,59,73,239$ only the two axes survive. Exchange the
coordinates if necessary so that $11\mid r$. For $229,359,307,397,571,599$
the counts of nonzero finite slopes $s/r$ are respectively $4,6,6,8,10,12$.
The two axes are also possible at each of these primes.

Let $A$ and $B$ be the products of primes assigned to $r$ and $s$,
respectively. Let $R$ be the product of the remaining construction primes,
all assigned nonzero slopes. With $r=Ai$, $s=Bj$ and $z_p=s/r$ modulo $p$,
one obtains

$$
j\equiv wi\pmod R,\qquad
w\equiv\sum_{p\mid R}(z_p A B^{-1}\bmod p)
  \frac{R}{p}\left((R/p)^{-1}\bmod p\right)\pmod R.
$$

The formula is applied after the assignments of all primes. There are
$2^6\cdot 3^6=46656$ assignments and
$2^6\cdot6\cdot8^2\cdot10\cdot12\cdot14=41287680$ choices including the slopes. For every choice,

$$
P=ABR=578620707344443453738109633,\qquad
2AB|ij|=2|rs|\le10|m|\le P-3.
$$

In particular $2|ij|<R$. If $R=1$ the branch is empty. Otherwise $0<w<R$
and $\gcd(w,R)=1$. Normalize the common sign to take $i>0$ and allow either
sign for $j$.

The recursive version of the CRT changes $w$ to $pw$ modulo $R$ when
a new prime $p$ enters $A$, and to $p^{-1}w$ modulo $R$ when it enters
$B$. In the latter case its integer calculation chooses $z$ with
$p\mid w+zR$ and then divides by $p$. Adding a slope keeps the old
residue modulo $R$ and imposes $z_p A/B$ modulo the new prime. These
operations implement the same congruence as the displayed sum.

## Completeness of the interval search

Set $k=(wi-j)/R$. Then $0\le k\le i$, since a violation would give
$|j|\ge R$. The fraction $k/i$ is reduced because $\gcd(i,j)=1$.
Start with endpoints $a/l=0/1$, $b/u=1/1$ and keep the interval containing
$w/R$ by mediant subdivision. Until the target is hit, the endpoints
satisfy $bl-au=1$. Their positive errors are $L=wl-Ra$, $H=Rb-wu$, so
$lH+uL=R$.

Suppose $L\ge H$. The mediant lies at or to the left of $w/R$. A reduced
fraction strictly between the left endpoint and the mediant has its
denominator-numerator vector equal to a positive integral combination of
$(l,a)$ and $(l+u,a+b)$, since their determinant is one. Hence its
denominator is at least $l+u$ and its signed error is at least $L$.
Its denominator times its absolute error is at least $(l+u)L\ge R$.
It cannot be a sought point. The case $H\ge L$ is symmetric. The mediant
itself becomes an endpoint, or has zero error and is inadmissible. Thus
every sought point occurs as an endpoint.

The search accelerates repeated steps on one side. When $L>H$ it advances
the left endpoint by $\lfloor L/H\rfloor$ copies of the right endpoint.
At a skipped intermediate endpoint the denominator $d'=l+tu$ is at least
$u$ and the error $h=L-tH$ is at least $H$. Consequently
$R=d'H+uh\le 2d'h$. No qualifying point is skipped. The reflected update
is identical. The initial endpoints are tested separately. The process ends
at zero error or at $L=H$, when the next mediant is exact.

For comparison, the signed Euclidean chain uses the basis
$(0,-R),(1,w)$ with alternating errors $E_n$ of strictly decreasing
magnitude and positive nondecreasing first coordinates $Q_n$ from the
second vector on. Let $n$ be the first index with $|E_n|\le |j|$.
The two successive vectors form a lattice basis since their determinant has
magnitude $R$. In the expansion of $(i,j)$, opposite nonzero coefficients
would give $|j|\ge|E_{n-1}|$, as would a zero coefficient of the newer
vector. Thus $i\ge Q_n$, also when the older coefficient is zero. Now

$$
|iE_n-Q_n j|\le2i|j|<R.
$$

This determinant is divisible by $R$, so it vanishes. Primitivity of
$(i,j)$ and $0<Q_n\le i$ give equality of the vectors. The terminal zero
error cannot qualify. Taking the other common sign recovers the convention
$j>0$ of the first program.

## Numerical checks

The second run examined 1,010,336,044 endpoints, including the initial
$1/1$ even when $w/R<1/2$. Removing these redundant endpoints gives
989,692,841 vectors in the first convention. Exactly 715,088,868 passed
the strict product test. The additional prime filters gave

| Last prime used | Entries left |
| ---: | ---: |
| 103 | 25,329,957 |
| 71 | 1,298,782 |
| 199 | 36,453 |
| 191 | 992 |
| 151 | 37 |
| 109 | 2 |
| 107 | 0 |

Counts include nonprimitive representatives. They can enlarge the search
but cannot remove a primitive solution. As a positive control the driver
removes $-27/20$, drops all seven axis-only primes, and retains the first
three split primes. The 96 survivors reduce to $r/s=-3$ and $-1/3$ with
48 occurrences each, all giving $x=-27/20$.

For all 4,958 primitive slopes over moduli 1 through 127 the driver compared
direct enumeration with the interval algorithm and the signed remainder
chain. All three returned the same 13,278 primitive points in total.

For these data $R\le3427060282437601<2^{52}$. Denominators in the interval
algorithm never exceed $R$, by $lH+uL=R$ and the final exact update.
A CRT term before reduction is below $600R$, and a sum of reduced terms is
below $6R$. They fit in 64 bits. The products $2d'h$, $Ad'$ and $Bh$
fit within 128 bits. The signed Euclidean implementation has consecutive
absolute first coordinates at most $R$. The absolute value of a quotient
times the current first coordinate is at most the next first coordinate,
because their signs alternate. Every CRT update in that implementation
uses intermediate products or sums bounded by $600R+2\cdot600^2$ for the
current modulus $R$, excluding the 128-bit factors $A$ and $B$. These
quantities fit in signed 64 bits. The independent program produced the
same output under Clang with undefined-behaviour and unsigned overflow
checks. These estimates concern the specified inputs.

The Lean 4.36.0 replay of `SlopeTables.lean` checks two rational identities
and the 20 slope lists through modulus 107 in filter order. The identities
use `propext`, `Classical.choice`, and `Quot.sound`. The table declarations
report `propext`. The passage to primitive lattice points, the covering
argument and the exhaustive computation are outside these declarations.

## Reproduction

Use a C++17 compiler supporting unsigned 128-bit integers and Python 3.9
or later. Supply the original census CSV or the extracted S3457 row.
Keep assertions enabled.

```sh
c++ -std=c++17 -O3 s3457.cpp -o check3457
python3 s3457.py S3457.csv ./check3457 > replay.log
cmp replay.log s3457.log
```

With Clang, add `-fsanitize=undefined,unsigned-integer-overflow` and
`-fno-sanitize-recover=all` for the checked build.
