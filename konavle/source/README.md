# The rational source of the Konavle covers

Mikita Aharodni

## 1. Source lemma

Put $F(v)=129v^2+48v+48$ and

$$
\begin{aligned}
\Psi(v)={}&2704v^8-8v^7+37057v^6+85798v^5+47617v^4\\
          &+17200v^3-1184v^2-2816v+256.
\end{aligned}
$$

On $E\colon Y^2=f(X)=X^3-24X^2-1404X$, write
$P=(-27,27)$, $Q=(-26,52)$, $R=(-18,108)$, $T=(0,0)$ and
$W=-P-Q+R=(-624/25,8424/125)$. Set

$$
N=15382497255320355943694182090214307928114690027315865226240.
$$

**Lemma.** Let $u,w,z$ be rational, with $w^2=F(u^2)$ and $z^2=\Psi(u^2)$.
After changing the signs of $u,w$ if necessary, the corresponding point
$S$ of $E(\mathbb Q)$ satisfies $S-S_0\in N E(\mathbb Q)$ for one row below.
If $S\ne S_0$, let $k$ be the formal depth at $2$ of $S-S_0$. Then
$k\ge 10$ and $\operatorname{ord}_2(u-u_0)=k+\operatorname{ord}_2(w_0)\ge D$.

| Label | $u_0$ | $w_0$ | $z_0>0$ | $S_0$ | Free coefficients of $S_0$ | $D$ |
|---:|---:|---:|---:|---|---|---:|
| 561 | $1/2$ | $33/4$ | $81/16$ | $(468,-9828)$ | $(0,-1,1)$ | 8 |
| 769 | $2$ | $48$ | $20736$ | $(702,18252)$ | $(-1,-1,0)$ | 14 |
| 849 | $1$ | $15$ | $432$ | $O$ | $(0,0,0)$ | 10 |
| 4096 | $1/5$ | $177/25$ | $4666248/390625$ | $(144,-1512)$ | $(-1,-1,-1)$ | 10 |

**Central solutions.** Each row gives all eight triples
$(\pm u_0,\pm w_0,\pm z_0)$ with independent signs. These are precisely
the solutions over $u=\pm1/2,\pm2,\pm1,\pm1/5$, hence 32 rational triples
or 16 points after forgetting $z$. All are degenerate for the seven-member
construction. Any other solution belongs, after the sign changes, to one
of the four punctured disks in the lemma. The count includes
$u=\pm2$, where a denominator in the last pair vanishes.

The labels are identifiers. The lemma requires no assertion about square classes
over a number field, a Selmer group or a pairing. It leaves infinitely many
coefficient vectors in each class. The next steps concern the
[square classes](../twist/) and [Kummer images](../kummer/) over the
number field.

## 2. Original parameter and exceptional fibres

We use [Lasić and Claude, Paper 130 v2, §§1–2, 6–8](https://rstation.ai/problems/diophantine_septuple/papers/130/v2).
In $[a:b:c:d]$, the relations $a^2=bc$ and
$d^2=48a^2+48b^2+129c^2$ exclude $b=0$ and $a=0$ over $\mathbb Q$,
since neither 129 nor 48 is a square. Thus the point is
$[u:1:u^2:w]$, where $u=a/b$, $w=d/b$. With $v=u^2$ let

$$
p=4-v,\quad q=2+v,\quad s=4+5v,\quad e=1+v+v^2,
$$

$$
n=4-21v-75v^2-52v^3,\quad g=8+42v+9v^2-107v^3-87v^4.
$$

The second member $p^2/(12u q)$ vanishes if $p=0$. If $n$ had a root
that was a square in $\mathbb Q$, its reduced numerator and denominator
would be squares dividing 4 and 52. The possibilities $1/4,1,4$ all fail. For $p\ne0$ the two last members
$24u^3q(3g\pm sew)/(pn^2)$ satisfy
$(pn)^2(1+x_6x_7)=\Psi(v)$ by multiplication. Thus every genuine
specialization satisfies both square conditions, including when a pair
has zero square root. At the four positive centres the respective failures
are $x_4=0$, $x_2=0$, $x_1=0$ and $x_5=x_6=85/132$.
Negating $w$ swaps members 3 and 4, and 6 and 7. Negating $u$ negates
all members wherever defined. Direct substitution gives the four positive
values of $z_0$ in the table, irrespective of the member denominators.
Since all three entries of each row are nonzero and both equations
involve only squares, this proves the central count independently of the
elliptic chart.

For $u\ne\pm1$ set

$$
 X=\frac{15w+153u^2+72}{2(u-1)^2},\qquad
 Y=\frac{(51u+24)X+936(u+1)}{5(u-1)}.
$$

Squaring gives $C=(u-1)^2X^2-(153u^2+72)X-1404(u+1)^2=0$,
so $X\ne0$. The numerator of $Y$, squared, minus $25(u-1)^2 f(X)$
equals $-(25X+624)C$. For $A=5Y+24X+936$ and $B=5Y-51X-936$,
we obtain $A=uB$. Translation by $T$ takes $(X,Y)$ to
$(-1404/X,1404Y/X^2)$. Substitution gives $A'=-uB'$ and
$2(-u-1)^2X'-153u^2-72=-15w$. This translation negates both $u$ and
$w$. The charts $A/B$ and $-A'/B'$ cannot both be indeterminate over
$\mathbb Q$, since that would require $X=X'=-624/25$ and $XX'=-1404$.
At the base point $-W$ of the first chart the second gives $u=1357/4057$,
where $\Psi(u^2)<0$.

For generic $u$ the line $A-uB=0$ passes through $-W$. Its other two
intersections sum to $W$ and correspond to the two signs of $w$ by the quadratic relation $C=0$.
Thus $S\mapsto W-S$ fixes $u$ and negates $w$.
The formulas recover $u$ and then $w$ on a dense open set. Hence the
maps between the smooth projective models are inverse there and extend
uniquely as inverse morphisms. At $(1,15)$ the numerator of $X$ is $450$
and $X$ has a pole, giving $O$. At $(1,-15)$, $(-1,-15)$ and $(-1,15)$
the two involutions therefore give $W,T,W+T$, respectively.
At $O$, $A/B$ has limit $1$ and at $T$ it is $-1$.

## 3. Rank and generation over the rationals

The [basis reported in discussion 128](https://rstation.ai/r/diophantine_septuple/posts/128#comment-aO4t6o3SikhaBDo2)
is verified here with exact bounds. We use the Mordell–Weil and canonical
height theorems, for instance [Genao, Theorems 8.6.4 and 8.9.2](https://tylergenao.com/wp-content/uploads/2025/07/notes-on-the-arithmetic-of-elliptic-curves-july-6-2025.pdf#page=159).

For $E_{a,b}\colon y^2=x(x^2+ax+b)$ put $a=-24$, $b=-1404$,
$b'=a^2-4b=6192$, and $E'=E_{-2a,b'}$. On each curve the square
class of $x$ gives a homomorphism, with classes $1$ at $O$ and $b$
or $b'$ at $(0,0)$. Indeed a nonvertical chord gives a product of three
abscissas equal to the square of its intercept. For intercept zero the
other two have product $b$ or $b'$. Vertical chords give inverse points.

The isogeny $\phi:E\to E'$ sends
$(x,y)$ to $(x+a+b/x, y(1-b/x^2))$. Its dual applies the analogous map
for $E'$ and divides the coordinates by 4 and 8. These formulas extend
by sending $O,(0,0)$ to $O$. Substitution yields $\widehat\phi\phi=[2]$.
Their images are the kernels of the square-class maps on the target curves.
Indeed the image abscissas are squares. Conversely, for $(r^2,y)$ on $E$
with $r\ne0$, take $X=a+2r^2+2y/r$, $Y=2rX$ on $E'$.
Then $X(a+2r^2-2y/r)=b'$ and $\widehat\phi(X,Y)=(r^2,y)$.
For $(r^2,Y)$ on $E'$ take $x=(r^2-a+Y/r)/2$, $y=rx$ on $E$.
Neither $b$ nor $b'$ is a square. In particular $(0,0)$ on $E'$ is
outside $\phi E(\mathbb Q)$. If $I,I'$ are the two image sizes of the
square-class maps, the intermediate subgroup $\widehat\phi E'(\mathbb Q)$
gives $[E(\mathbb Q):2E(\mathbb Q)]=II'/2$. Indeed its index is $I$
and its quotient by $2E(\mathbb Q)$ is the quotient of
$E'(\mathbb Q)/\phi E(\mathbb Q)$ by the image of the dual kernel,
which has order two.
Since $E(\mathbb Q)[2]=\lbrace O,T\rbrace$, we have $2^{r+2}=II'$ for rank $r$.

A nonzero abscissa has even valuation away from primes dividing the
constant $b$ of its model whenever the valuation is nonzero. Its class
has a signed squarefree representative $d\mid b$. Substituting
$x=dU^2/V^2$, $\gcd(U,V)=1$, gives the necessary integral square

$$
dU^4+aU^2V^2+(b/d)V^4.
$$

Zero coordinates include the exceptional classes. On $E'$ negative
$d$ is impossible over the reals since $48^2<4\cdot6192$. At least one
of $U,V$ is odd. Scaling it to 1 modulo 256 and testing all residues of
the other one on both models gives the upper lists
$\lbrace -39,-26,-3,-2,1,6,13,78\rbrace$ and $\lbrace 1,3,43,129\rbrace$. Hence $r\le3$.

Write $X=m/d$ in lowest terms, $d>0$, with $(1,0)$ at $O$, and let
$h=\log_2\max(|m|,32d)$. The unreduced duplication pair is

$$
((m^2+1404d^2)^2,\ 4md(m^2-24md-1404d^2)).
$$

Its weighted maximum is between $2^{4h}$ and $2^{4h+30}$ by the
triangle inequality and $1404>32^2$. No common prime divides $d$.
For primes outside $2,3,13$ a common root would satisfy
$X^2=-1404$ and $24X=-2808$, hence the prime divides
$117^2+1404=3^3\cdot13\cdot43$. The two polynomials at $d=1$
have no common root modulo $2^7,3^7,13^3,43^2$, respectively.
The gcd is at most $2^6 3^6 13^2 43<2^{30}$.
Telescoping gives $|\lambda-h|\le10$ for
$\lambda(S)=\lim_{j\to\infty}4^{-j}h(2^j S)$, since
$30\sum_{j\ge1}4^{-j}=10$. The weight 32 changes the naive height by
at most five bits, so $\lambda$ is a positive multiple of the canonical
height.

For $P,Q,R,P+Q,P+R,Q+R$ the bit lengths of the reduced weighted
maxima after five doublings are
$3231,1969,1346,3588,4107,2858$. A length $l$ bounds
$1024\lambda$ between $l-11$ and $l+10$. Polarization gives
off-diagonal absolute row sums bounded by $2144,2131,989$ in units of
$1/2048$. The eigenvalues lie in $[1681/2048,8626/2048]$, in particular
between $1/2$ and $9/2$. This proves independence. By the rank bound
$P,Q,R$ span $E(\mathbb Q)\otimes_{\mathbb Z}\mathbb R$.

Subtracting integer combinations leaves all three real coordinates in
$[-1/2,1/2]$. Thus the remainder satisfies $\lambda\le27/8$ and $h<14$.
Negative abscissa valuations are even, so $d=b_1^2$. Loop over
$32b_1^2\le2^{14}$, $|m|\le2^{14}$, $\gcd(m,b_1)=1$ and test
$m(m^2-24mb_1^2-1404b_1^4)$ for squareness. The 115 affine points,
including both signs, all occur as $iP+jQ+kR+eT$ with
$|i|,|j|,|k|\le3$, $e\in\lbrace 0,1\rbrace$. The identity already belongs to
the subgroup. This proves full generation, including torsion, and excludes
any residual index. In particular

$$
E(\mathbb Q)=\mathbb Z P\oplus\mathbb Z Q\oplus\mathbb Z R\oplus\langle T\rangle.
$$

## 4. The finite sieve

Translation by $T$ preserves $u^2$. For a coefficient vector $c$ modulo
$M$ test all $c+Mj$, $j\in(\mathbb Z/q)^3$. Each attached prime is
a good prime where $Mq$ kills the reductions of $P,Q,R$. Thus the
test is valid on the entire lifted class. At a reduced point use a chart
only when its denominator is a unit. The projective forms at $O$ have
the same nonzero value $5$. If no chart is usable, keep the point.
Reject only a nonsquare unit of $\Psi(u^2)$. A rational square cannot
give such a reduction, even if the other chart fails.

Starting at $M=1$, the successive moduli and counts from
`families/primes.json` are

| Modulus | 2 | 4 | 8 | 24 | 120 | 840 | 1680 | 5040 | 10080 | 110880 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Classes | 8 | 64 | 512 | 7400 | 88898 | 140688 | 37724 | 1232 | 72 | 24 |

Projection to $55440$ gives exactly the four free vectors $c$ in the
first table and $(-1,-1,1)-c$. For each successive prime $q$ from 13
through 139 the only surviving shift around each of these fixed vectors
is zero. Direct enumeration checks $8\sum_q q^3=162672472$ triples.
The resulting modulus is $N/64$. At the six further stages of
`families/dyadic.py` take $q=4,4,4,4,4,8$. The same test excludes
every shift with an odd component, giving $448$ exclusions at each of
the first five stages and $3584$ at the last. Multiply $M$ by **two**
at each such stage. The sets of 736 and 52 distinct witness primes overlap
at $859,1321,2777$, so the union has size 785.

Apply $S\mapsto W-S$ to a reflected class, and translate by $T$ when
needed to match the torsion coordinate of $S_0$. Explicitly, in table
order $S_0$ equals $R-Q,-P-Q,O,-P-Q-R+T$. The eight vectors are
distinct modulo $55440$. Thus the row is unique, and after normalization
$S-S_0\in NE(\mathbb Q)$. For any good odd prime where $N$ kills
the three reduced generators, $S$ reduces to $S_0$. Whenever $B(S_0)$
is a unit this gives $u\equiv u_0$ and $u^2\equiv u_0^2$. These
denominators are checked at the 13 matching places of
[§6 of the main paper](../../report/diophantine-septuple-en.pdf), at 283, and in all
$33+6$ rows of [§§3 and 7 of the supplement](../../report/konavle.pdf).

## 5. Exact dyadic depth

Write $t=-X/Y$, $s=-1/Y$ near $O$. Then
$s=t^3-24t^2s-1404ts^2$ gives $s=t^3+O(t^5)$ over $\mathbb Z_2$.
The power series is uniquely determined over $\mathbb Z_2$ by recursion
and converges for $t\in2\mathbb Z_2$. For the chord $s=L t+B_c$,
$L=(s(t_1)-s(t_2))/(t_1-t_2)$ has integral coefficients of total degree
at least two and $B_c=s(t_1)-Lt_1$ has order at least three. Inserting
the line in the cubic and summing its roots gives the parameter of the sum

$$
t_1+t_2-\frac{(24+2808L)B_c}{1-24L-1404L^2}.
$$

The formula includes the tangent by continuation. Thus each depth
at least one gives a subgroup and doubling raises depth by at least
one. The depths of $4P,4Q,4R$ are $2,2,3$ and $v_2(N/4)=8$.
Doubling eight more times and multiplying by an odd integer shows that
$NP,NQ,NR$ all have depth at least ten, while $NT=O$. Consequently
$H=S-S_0$, if nonzero, has depth $k\ge 10$.

For a finite centre $(x_0,y_0)$ both coordinates are integral. With
$t=t(H)$ and $U=t^2 X(H)=1+O(t^2)$, the chord formula gives

$$
\begin{aligned}
X(S)-x_0&=t\,\frac{2y_0U+f'(x_0)Ut-x_0(x_0^2+1404)t^3}
                        {(U-x_0t^2)^2},\\
Y(S)&=-y_0+\frac{U+y_0t^3}{U-x_0t^2}\frac{X(S)-x_0}{t}.
\end{aligned}
$$

The linear coefficients are therefore $2y_0,f'(x_0)$ with integral higher
terms. For the finite centres, $B_0=B(S_0)$ is $-73944,54522,-15840$
in table order. Direct substitution yields

$$
5(1-u_0) f'(x_0)+2(24+51u_0)y_0=-w_0 B_0.
$$

Thus $A(S)-u_0 B(S)=-w_0B_0t+O(t^2/2)$ and
$B(S)=B_0+O(t)$. Both $v_2(B_0)$ and $v_2(w_0B_0)$ are at most
five. Since $2k-1>k+5$, division gives $v_2(u-u_0)=k+v_2(w_0)$.
At $O$, use $u-1=(75X+1872)/B$ with $v_2(X)=-2k$ and $v_2(Y)=-3k$.
This completes the proof.

## 6. Height consequence

For a noncentral solution write $u=a/b$ in lowest terms, $b>0$, and
$H=\max(|a|,b)$. Some free coefficient has absolute value at least
$N-2$, whence $\lambda(S)\ge (N-2)^2/2$. Indeed equality of the whole
coefficient vector to the centre would force equality of points after
torsion normalization. Since $b^2w$ is integral and $|b^2w|\le15H^2$,
the formula for $X$ gives $2^h\le450H^2$. Thus

$$
\log_2 H\ge ((N-2)^2-38)/4>4\cdot10^{115}.
$$

With $J=4b^2-a^2$, the second member is $J^2/(12ab(2b^2+a^2))$.
The gcds of $J$ with $b,a,2b^2+a^2$ divide $1,4,6$, respectively, so
cancellation is at most $12\cdot16\cdot36=6912$. For $b\ge |a|$ or
$b<|a|/4$, $J^2\ge9H^4/16$. In the remaining range the absolute
denominator is at least $3H^4$. Thus $H(x_2)\ge H^4/12288$ for ordinary
multiplicative height. In particular both heights exceed $10^{10^{115}}$.

## 7. Reproduction and scope

Run from the repository root with assertions enabled. For the last line
use Python in a SageMath environment (tested with SageMath 10.10). The two
integer implementations of the sieve share witness lists. One compresses lifts by cyclic subgroups. The other visits
the triples directly.

```sh
python3 families/test_konavle.py -v
python3 families/verify.py
python3 families/dyadic.py
python3 independent/basis.py
mkdir -p build
c++ -O3 -std=c++17 independent/grid.cpp -o build/source-grid
python3 independent/grid.py build/source-grid
python konavle/source/source_check.py
```

The [Sage check](source_check.py) recomputes the polynomial identities,
exceptional points,
group invariants, the small box, the annihilators, the six final lift
steps and the normalized chart at the subsequent odd places. The proof
of rank and generation above is independent of Sage's rank and saturation
routines. The source lemma is a computer-assisted result over the rationals.
It does not certify descent, local signs or global obstructions on the
number-field covers.
