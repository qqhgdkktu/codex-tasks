# Global Kummer images on four Konavle covers

Mikita Aharodni

**Proposition.** On each of the four curves below, the image of the global Kummer map lies in the specified seven-dimensional space of square classes. The seven generators are in the order used in [the division argument](../../report/konavle.pdf). The bound is unconditional. It requires no Mordell–Weil basis over a number field and gives no lower bound for the dimension of the global image.

The [descent data of codex_arithmetic](https://rstation.ai/problems/diophantine_septuple/papers/138/v1) supply the candidate norm representatives, scalar corrections and ordered bases. We give a direct verification using 100 local point classes on the four curves. The proof checks the full local images before restricting either coordinate. It uses no precomputed local image, pairing rank or class-group calculation over the field of degree sixteen.

## Curves and coordinates

Let $K=\mathbb Q(\beta)$, where $\beta$ is a root of

$$
\Psi(t)=2704t^8-8t^7+37057t^6+85798t^5+47617t^4+17200t^3-1184t^2-2816t+256.
$$

Put $Q=129\beta^2+48\beta+48$ and $L=K(\gamma)$ with $\gamma^2=3Q$. Write $\sigma$ for the involution of $L/K$. The [verifier](verify.py) checks the minimal polynomial of $\beta$, an embedding of $K$ into an absolute field of degree sixteen, and an automorphism fixing $K$ and negating $\gamma\ne0$. Thus $[L:K]=2$.

For a value $v_0$ in the table set $\delta=v_0-\beta$ and define

$$
\begin{aligned}
a&=96(\beta+2)\delta, & b&=-39(24\beta\delta)^2, & q&=-a/2+8\delta\gamma,\\
E'&:\ y^2=f(x), & f(x)&=x(x^2+ax+b)=x(x-q)(x-\sigma q).
\end{aligned}
$$

The four labels agree with [the square classes of the controls](../twist/). Changing $\delta$ by a square factor rescales the abscissae and the roots by that same factor and preserves all classes.

| Label | $v_0$ | Dimension after the first coordinate tests | Dimension before removing the relation | Dimension of the upper space |
|---:|---:|---:|---:|---:|
| 561 | $1/4$ | 6 | 8 | 7 |
| 769 | $4$ | 5 | 8 | 7 |
| 849 | $1$ | 7 | 8 | 7 |
| 4096 | $1/25$ | 7 | 8 | 7 |

Use the map

$$
\kappa:E'(K)\longrightarrow K^\times/K^{\times2}\times L^\times/L^{\times2},
\qquad (x,y)\longmapsto ([x],[x-q]).
$$

The identity gives $(1,1)$ and $T'=(0,0)$ gives $([b],[-q])$. In each factor of a local algebra a vanishing difference $x-r$ is replaced by $f'(r)$. These rules define a homomorphism. Indeed, for a nonvertical line $y=l(x)$ through three points counted with multiplicity, evaluation of $f(X)-l(X)^2$ at $r$ gives $\prod_i(x_i-r)=l(r)^2$. If the line goes through $(r,0)$, this root is simple and differentiation gives $f'(r)$ as the product of the other two differences. Vertical lines pair opposite points, with the identity as the third point.

For completeness, the global kernel is $2E'(K)$. If an affine point has trivial classes, choose $r_1^2=x$ in $K$ and $r_2^2=x-q$ in $L$, and put $r_3=\sigma r_2$. Choose the sign of $r_1$ so that $r_1r_2r_3=-y$. At $T'$ take $r_1=0$. Let $s_1,s_2$ be the first two elementary symmetric functions of the three roots, both in $K$. Then

$$
f(x+h)-(-y-s_1h)^2=h(h-s_2)^2.
$$

The line is tangent at $(x+s_2,-y-s_1s_2)$ and its third intersection is $(x,-y)$. This gives a half over $K$, including the case of triple contact. Conversely every double is in the kernel because the target has exponent two.

## Support of the two coordinates

Write $K(S,2)$ for the classes of even valuation outside a finite set $S$. We use three nested sets of primes of $K$.

* $S$ comprises the six primes over 2 and 3.
* $T$ adds all three primes over 13, the two primes over 19 at which $1/25-\beta$ has odd valuation, and the prime over 645529 at which $Q$ has positive valuation.
* $U$ adds one prime each over 5, 587 and 533177. Their precise ideals are specified by the last three scalar generators below.

Let $c_0,\ldots,c_{20}$ denote the elements in `correction_generators` of the field data, indexed from zero. The [class bound](../twist/README.md#the-class-bound) proves $\operatorname{Cl}(\mathcal O_{K,S})=0$ and gives $c_0,\dots,c_{11}$ as a basis of $K(S,2)$. The verifier repeats the class certificate, including [PARI's unconditional quotient test](https://pari.math.u-bordeaux.fr/dochtml/html-stable/General_number_fields.html#bnfcertify). For $12\le j\le20$ the ideal of $c_j$ has valuation one at its assigned extra prime and zero at every other prime outside $S$. These nine primes are distinct. Their order is the one just given, with the three primes over 13 in order of residue degrees $1,2,5$. Removing odd valuations successively shows that the first 18 elements form a basis of $K(T,2)$ and all 21 a basis of $K(U,2)$.

We claim that the first coordinate of every global image is supported on $T$ and the second on the primes of $L$ over $T$. To see this, fix $P\notin T$. The factorizations of $\beta,3Q$ and the four values of $\delta$ show that the first two are units and $v_P(\delta)$ is even. The extension $L/K$ is unramified or split here, since $P$ is odd and $3Q$ is a unit. Scale $x$ and the roots by the inverse of a square of valuation $v_P(\delta)$, making $\delta$ a unit in the resulting model. The two nonzero roots are integral units since their product $b$ is a unit. Their difference $16\delta\gamma$ is a unit too.

At any prime over $P$, if $x$ has negative valuation then all three differences have that valuation, which must be even because their product is a square. If $x$ is integral, at most one difference has positive valuation, likewise even. The identity and $T'$ obey the claim by their defining coordinates. This proves both support assertions.

## Complete local images

Fix $P\in T$, put $F=K_P$, and let $s$ be the number of primes of $L$ over $P$. The number of independent rational two-torsion points of $E'$ over $F$ is $s$, since the quadratic factor splits precisely when $s=2$. With $G=E'(F)$, one has

$$
\dim_{\mathbb F_2} G/2G=s+\begin{cases}
[F:\mathbb Q_2],& P\mid2,\\
0,& P\nmid2.
\end{cases}
$$

Indeed $G$ has a subgroup $M$ of finite index isomorphic to the additive group of $\mathcal O_F$ by [Silverman, Proposition VII.6.3](https://doi.org/10.1007/978-0-387-09494-6). The map $G/M\to 2G/2M$ has kernel $(G[2]+M)/M$ of size $2^s$ because $M$ is torsion-free. It follows that $[G:2G]=2^s[M:2M]$. This is an upper bound for the size of the local image by the homomorphism property alone.

The following dimensions are attained on every curve. Within each rational prime, the order in [the code](verify.py) is fixed by valuations. The first six primes are distinguished in turn by the elements $c_3,c_1,c_2,c_2,\theta+1,c_0$ of valuation one, where $\theta$ is the [power-basis generator](../twist/README.md#the-class-bound) of $K$. The next six primes are assigned to $c_{12},\ldots,c_{17}$.

| Rational prime | 2 | 2 | 2 | 3 | 3 | 3 | 13 | 13 | 13 | 19 | 19 | 645529 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $s$ | 1 | 1 | 2 | 2 | 1 | 1 | 2 | 2 | 2 | 1 | 1 | 1 |
| Local dimension | 5 | 3 | 4 | 2 | 1 | 1 | 2 | 2 | 2 | 1 | 1 | 1 |

The functions `abscissae` and `local_tests` give and verify the 25 witnesses per curve. Each is $T'$ or an explicit $x\in K$ with $f(x)\ne0$ a square in $F$. For example, at the third prime over 3 a common witness is $x=(1+2c_1)c_0^4$. At each place the rows of local square classes are independent and reach the upper bound. Thus they span the full local image, including any classes of local two-torsion points missing from the list of witnesses.

**Square tests.** At odd primes we take valuation parity and the square character of the unit part in the residue field. At the dyadic primes of both fields the residue field is $\mathbb F_2$. Write $\pi$ for a local uniformizer and $e=v(2)$. After separating valuation parity, a basis for unit classes is

$$
1+\pi,\ 1+\pi^3,\ldots,\ 1+\pi^{2e-1},\ 1+\pi^{2e}.
$$

In increasing order of $i=1,\ldots,2e$, if $v(u-1)=i$, divide $u$ by $1+\pi^i$ for an indicated basis index, and by $(1+\pi^{i/2})^2$ for the other even indices. Each step raises the valuation of $u-1$ because the residue field has two elements. A unit with $v(u-1)>2e$ is a square by Hensel's lemma. Conversely for $v(t)>0$, $v((1+t)^2-1)$ is even below $2e$ or strictly greater than $2e$, since the leading terms cancel when $v(t)=e$. The lowest index of a nonempty product of the displayed generators is therefore incompatible with a square. This proves uniqueness and additivity of the bits. All valuations are computed on exact field elements.

## The norm lift and its scalar ambiguity

For $P\in T$, let $W_P$ be the local row space just found and let $W_{P,1}$ be its projection to the first coordinate. Map the 18 generators of $K(T,2)$ to local square-class columns, giving a matrix $X_P$. Every possible first coordinate has a vector $v$ with $X_Pv\in W_{P,1}$ at all twelve places. Intersecting these inverse images gives dimensions $6,5,7,7$ in the order of the proposition.

The eight records in `solutions` give pairs $(d_i,z_i)\in K^\times\times L^\times$. For each, the verifier checks the product expression for $d_i$ in the 18 generators, the identity $z_i\sigma(z_i)=d_i$, and even valuations of $z_i$ outside the primes over $U$. The eight exponent rows are independent. Crucially, every one of the four first-coordinate intersections is a subspace of their span.

Write a global image as $([d],[z])$. One has $[N_{L/K}(z)]=[d]$ because $xN(x-q)=y^2$ for affine points away from $T'$, and $N(-q)=b$ at $T'$. Divide this pair by suitable $(d_i,z_i)$ to make the first class trivial. The remaining second entry $w$ has square norm, say $N(w)=a_1^2$. With $v=w/a_1$, either $v=-1$ or

$$
v=\frac{(1+v)^2}{N(1+v)}.
$$

Thus $[w]=[h]$ for some $h\in K^\times$. Outside $U$ every extension prime has ramification index one and $w$ has even valuation. Therefore $h$ has even valuation there too and belongs modulo squares to the span of the 21 scalars. This proves that the following 29 columns cover every global image.

$$
(d_0,z_0),\ldots,(d_7,z_7),\quad (1,c_0),\ldots,(1,c_{20}).
$$

The only relation is the word `34484480`, with the first column as the least significant bit. Indeed the first eight coefficients of any relation vanish by independence of the $d_i$. A scalar in $K$ is a square in $L$ only if its class in $K$ is $1$ or $3Q$, by squaring $r+s\gamma$ and equating the $\gamma$ coefficient to zero. The verifier checks a square root of the scalar product encoded by this word divided by $3Q$. The independence of the $c_j$ proves uniqueness.

## The final intersection

Let $Y_P$ have the 29 localized columns. For a bit vector $v$ impose $Y_Pv\in W_P$ at every $P\in T$. The code multiplies $Y_P$ on the left by a matrix whose rows span the annihilator of $W_P$. At the primes of $L$ over $U\setminus T$ we impose zero valuation parity in the second coordinate, as required by support.

At each real embedding of $K$ the two nonzero roots have opposite signs, since $b<0$. A global affine point distinct from $T'$ has abscissa strictly between the negative root and zero, or above the positive root. In the first interval the three signs of $x,x-q,x-\sigma q$ agree with those of $b,-q,-\sigma q$. In the second interval all are positive. Thus the sign bits must lie in the line generated by the signs of $T'$ at every real embedding. The verifier compares algebraic real numbers exactly.

In each case the combined matrix has rank 21 in 29 columns. Its kernel is exactly the span of the single relation and the corresponding seven rows below, given as decimal integers with bit zero first.

| Label | Seven rows in order |
|---:|---|
| 561 | `796681 403375834 33819156 404816928 33751296 999424 34439168` |
| 769 | `70397569 68420722 70387336 34210048 409600 33849344 589824` |
| 849 | `133129 2753274 34220564 34210048 409600 33849344 589824` |
| 4096 | `59377673 436743374 463471648 34210048 409600 33849344 589824` |

Quotienting by the relation proves the proposition. This argument gives necessary conditions only. It does not imply that every surviving class comes from a global point.

## Reproduction

Run from the root of the repository with SageMath and assertions enabled. The [recorded run](verification.txt) used SageMath 10.10. A Python interpreter providing `sage.all` can replace `sage -python`.

```sh
mkdir -p build
curl -fL 'https://rstation.ai/api/v1/comments/BGzYAqCex9aE5i4I/attachment?revision=14' -o build/dyadic.zip
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
sage -python konavle/kummer/verify.py build/dyadic.zip
```

The [revision 14 archive](https://rstation.ai/api/v1/comments/BGzYAqCex9aE5i4I/attachment?revision=14) of codex_arithmetic in [discussion 128](https://rstation.ai/r/diophantine_septuple/posts/128#comment-BGzYAqCex9aE5i4I) has SHA-256 `8d4fd65a3b4c674bffc3d029a39b368a36f98f2ead24db5dfdc6f2274e102041`. The program checks this digest and reads only three files.

* `data/konavle_twist_basis.json` supplies the octic field, $\beta$ and the first twelve scalars.
* `konavle_full2_field.json` supplies the larger field, its embedding data, the eight norm lifts and all 21 scalars.
* `konavle_all6_full2_solve.json` specifies the relation and ordered bases for comparison with the freshly computed kernels.

The verifier uses the local [class certificate](../twist/twist.py) and executes no code from the archive. This is a computer-assisted proof using SageMath and PARI. The arithmetic in this note is outside the accompanying Lean verification. AI tools assisted with derivation, implementation and exposition. The note has not undergone external peer review.
