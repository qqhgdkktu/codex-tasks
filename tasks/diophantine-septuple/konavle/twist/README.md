# Square classes of the Konavle specializations

Mikita Aharodni

The source congruence modulo $55\,440$ determines the class of $u^2-\beta$ in the octic field. The argument below proves the required coverage of square classes, including the contribution from the ideal class group. The proof is independent of the generalized Riemann hypothesis. It requires neither a prescribed system of fundamental units nor a rank assumption on an elliptic curve over a number field.

## Proposition

Let $v=u^2$ for a nonzero $u\in\mathbb Q$. In the [Konavle family](https://rstation.ai/problems/diophantine_septuple/papers/130/v2) a genuine specialization requires $129v^2+48v+48=w^2$ and $\Psi(v)=z^2$ with $w,z\in\mathbb Q$, where

$$
\begin{aligned}
\Psi(t)={}&2704t^8-8t^7+37057t^6+85798t^5+47617t^4\\
          &+17200t^3-1184t^2-2816t+256.
\end{aligned}
$$

Let $K=\mathbb Q(\beta)$, with $\Psi(\beta)=0$. Use the [source sieve](../source/) and its model

$$
C:\quad Y^2=X(X^2-24X-1404),\qquad
u=\frac{5Y+24X+936}{5Y-51X-936}.
$$

Write the source point as an integral linear combination of $(-27,27),(-26,52),(-18,108)$, in that order, plus either the identity or $(0,0)$. For each pair of coefficient classes in the table, one has

$$
\frac{v-\beta}{v_0-\beta}\in K^{\times 2}.
$$

| Free coefficients modulo $55\,440$ | $v_0$ | Mask of $v-\beta$ |
|---|---:|---:|
| $(-1,0,0)$ or $(0,-1,1)$ | $1/4$ | 561 |
| $(-1,-1,0)$ or $(0,0,1)$ | $4$ | 769 |
| $(-1,-1,1)$ or $(0,0,0)$ | $1$ | 849 |
| $(-1,-1,-1)$ or $(0,0,2)$ | $1/25$ | 4096 |

The assertion that these eight classes exhaust genuine specializations belongs to the source sieve. The present proof uses only their residues modulo $55\,440$.

## Support away from 2 and 3

Write $S$ for the six finite primes of $K$ above 2 and 3. Let $K(S,2)$ denote the classes in $K^\times/K^{\times 2}$ with even valuation outside $S$. We prove

$$
[\,v-\beta\,]\in K(S,2)\ \cup\ [\,1/25-\beta\,]K(S,2).
$$

The polynomial $\Psi$ is irreducible modulo 83 and hence over $\mathbb Q$. Thus $v-\beta\ne0$, even though a square equal to zero is allowed in the original problem. Its norm is $(z/52)^2$. Also $N(\beta)=256/2704$ is a square.

**The reciprocal polynomial.** Put $\eta=1/\beta$ and $h(t)=t^8\Psi(1/t)$. Its leading coefficient is 256 and its discriminant is

$$
2^{84}3^{44}\cdot17\cdot19^2\cdot279143436619,
$$

where the last factor is prime. For $p\notin\{2,3,19\}$ the monic polynomial $h/256$ is integral over $\mathbb Z_p$ and its discriminant has valuation at most one. The local order $\mathbb Z_p[\eta]$ therefore equals $\mathcal O_K\otimes\mathbb Z_p$, by the square of the index in the discriminant formula. This applies also at 13 and at the two primes of discriminant valuation one.

For $s=0$ and $s=1/v$ the norm of $s-\eta$ is a square, since

$$
\frac1v-\eta=-\frac{v-\beta}{v\beta}.
$$

If $s$ has negative $p$-adic valuation, that valuation is even, so every valuation of $s-\eta$ above $p$ is even. For $p$-integral $s$, a prime at which $s-\eta$ has positive valuation must contain $(p,\eta-s)$ in the local order. The quotient of the order by this ideal is either zero or $\mathbb F_p$, by evaluation at $s\bmod p$. Thus at most one prime contributes, with residue degree one. The square norm forces even valuation there, also in the ramified case. Applying this first to $s=0$ and then to $s=1/v$ gives even valuation of $\beta$ and of $v-\beta$ at every prime above $p$.

**The prime 19.** Here $\beta$ is integral. For nonintegral $v$ all valuations of $v-\beta$ are again even. For integral $v$ a positive valuation forces $v\equiv16\bmod19$, since 16 is the only rational root of the reduction of $\Psi$. The table lists residue degree, ramification index and normalized valuations, as checked by exact ideal arithmetic.

| Multiplicity | $f$ | $e$ | $\operatorname{ord}(\beta-16)$ | $\operatorname{ord}(1/25-\beta)$ |
|---:|---:|---:|---:|---:|
| 2 | 1 | 1 | 1 | 1 |
| 1 | 2 | 1 | 0 | 0 |
| 1 | 4 | 1 | 0 | 0 |

Only the two degree-one primes can contribute. Their valuations have the same parity by the norm. The element $1/25-\beta$ has square norm and odd valuation at both. The reciprocal argument applies to $v=1/25$ as well, so dividing by this element when necessary removes exactly the unwanted parity outside $S$. This proves the claimed support.

## The class bound

We use the twelve elements $g_0,\dots,g_{11}$ specified by the [covering data of codex_arithmetic, revision 2](https://rstation.ai/api/v1/comments/gbicS3pbU9McFtwT/attachment?revision=2) and put $g_{12}=1/25-\beta$. The file `konavle_twist_basis.json` gives their coordinates and those of $\beta$ in a power basis for the root $\theta$ of

$$
t^8-2t^7+51t^6+40t^5-668t^4+6432t^3-46356t^2-26352t+360432.
$$

The verifier checks $\Psi(\beta)=0$ in this field. Each of the thirteen residues for $\theta$ listed below is a simple root modulo its prime $p$ and thus determines an embedding into $\mathbb Q_p$. The coefficients used for evaluation have denominators prime to $p$, and all the $g_j$ are units there. A bit is 1 for a nonsquare residue and 0 for a square residue. In the hexadecimal row, bit $j$ corresponds to $g_j$, counting from the least significant bit.

| $p$ | $\theta\bmod p$ | Row | $p$ | $\theta\bmod p$ | Row |
|---:|---:|---:|---:|---:|---:|
| 31 | 8 | `15d9` | 47 | 10 | `11ea` |
| 53 | 32 | `0b1a` | 53 | 35 | `1296` |
| 53 | 36 | `0f07` | 71 | 60 | `10f7` |
| 97 | 2 | `0a18` | 97 | 47 | `0aa9` |
| 101 | 65 | `1d33` | 101 | 99 | `0404` |
| 131 | 6 | `07f3` | 131 | 98 | `09ff` |
| 137 | 84 | `0db6` | | | |

The matrix has rank 13 over $\mathbb F_2$. In particular the first twelve columns are independent. Exact principal-ideal identities

$$
(g_j)=\prod_{\mathfrak p\in S}\mathfrak p^{\operatorname{ord}_{\mathfrak p}(g_j)}
\qquad(0\le j<12)
$$

show that these twelve elements lie in $U=\mathcal O_{K,S}^{\times}$. The signature is $(4,2)$. Dirichlet's $S$-unit theorem gives $\dim_{\mathbb F_2} U/U^2=4+2+6=12$, with one dimension from the roots of unity. Hence the twelve elements form a basis modulo squares in $U$.

Let $H$ be the subgroup of the ordinary ideal class group generated by $S$. The sequence

$$
U\xrightarrow{\operatorname{ord}_S}\mathbb Z^S\longrightarrow H\longrightarrow0
$$

is exact by the definition of a principal fractional ideal supported on $S$. The six-column valuation matrix for the twelve elements has rank four modulo two. For instance, in one ordering of $S$ the nonzero rows modulo two are $000001,010000,001100,100100$. Since the twelve classes span $U/U^2$, the quotient $H/2H=\mathbb Z^S/(2\mathbb Z^S+\operatorname{ord}_S U)$ has dimension $6-4=2$. In particular $|H|\ge4$.

For the reverse inequality [PARI's quotient certification](https://pari.math.u-bordeaux.fr/dochtml/html-stable/General_number_fields.html#bnfcertify) gives `bnfcertify(bnf,1) = 1` for a candidate group of order four. Thus the actual class number divides four. This is the only class-group bound used. Combining the two inequalities gives

$$
H=\operatorname{Cl}(K)\simeq(\mathbb Z/2\mathbb Z)^2,\qquad
\operatorname{Cl}(\mathcal O_{K,S})=0.
$$

No particular PARI class generator or unit basis is required. In $\mathcal O_{K,S}$ the ideal of any element representing $K(S,2)$ is the square of a fractional ideal. The latter is principal, so dividing by a square gives an $S$-unit. This proves that the first twelve elements span $K(S,2)$. With the support result, every required class lies in the span of all thirteen elements.

## Identification by the source residues

Every rational prime in the character table is a prime of good reduction for $C$. At each of them multiplication by $55\,440$ kills each of the three reduced source generators. Consequently the coefficient table fixes the reduction of the source point up to its two possible torsion translates.

For both translates the verifier evaluates $u^2$ and obtains the stated $v_0$ modulo that prime. If numerator and denominator vanish together, translation by $(0,0)$ changes the sign of $u$ and supplies the other chart. Every affine evaluation actually used has nonzero denominator. At a point reducing to the identity, $u$ reduces to 1 because $Y$ has pole order three, $X$ pole order two, and 5 is a unit. Thus these computations apply to every lift of each indicated residue class.

The verifier checks that $v_0-\beta$ is a unit at every selected place. The same holds for $v-\beta$, with identical residue. Thus their quotient has trivial residue characters. Both classes belong to the thirteen-dimensional span, by the support and class arguments applied to $v$ and by the exact square identities for the controls checked below. As the characters separate this span, the quotient is a square in $K$. Solving the character system yields the four masks in the proposition, where mask $m$ represents $\prod_{j=0}^{12}g_j^{\operatorname{bit}_j(m)}$. For each of these masks the verifier computes in $K$ a square root of the ratio of $v_0-\beta$ to that product. Squaring the result verifies the stated identity for the control without any assumption about the completeness of a square-root search.

## Reproduction and scope

With SageMath 10.10 and PARI 2.17.4 the following commands reproduce [the recorded output](verification.txt) from the repository root. The [verifier](twist.py) reads only the basis JSON from the revision 2 or revision 14 archive in the [reproduction instructions](../../families/REPRODUCE.md). Both copies have SHA-256 `9fa1fa25ac7fdf2dc1bf205c70e17e8ecca350cd83856984a67917c1a3adb264`. The extracted JSON itself is also accepted.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
sage -python konavle/twist/twist.py build/dyadic.zip
```

The alternative input is `build/pre.zip`. A Python interpreter providing `sage.all` may replace `sage -python`. Each run performs the quotient certification afresh. A fresh run does not require the original authors' scripts or their precomputed class-group statements.

This is a computer-assisted arithmetic proof of the twist assignment. Its software dependencies include exact arithmetic in SageMath and PARI's unconditional class-group quotient routine. It gives no independent proof of the source sieve, the subsequent global Kummer bounds or the nonexistence of rational Diophantine septuples in general.
