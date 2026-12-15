# A shifted eight-cover and intermediate norm equations for S3457

**Mikita Aharodni**

15 December 2026 · Research note for technical review

**Abstract.** We construct relative equations for an eight-cover over the shifted four-cover of S3457 and align them on seven fields of degree 32. For each of the 28 required norm classes we give an explicit representative in a quartic subfield and prove that it comes from the full field modulo squares. For the resulting 168 quadrics every rational point over the base field must have all four coordinates nonzero. The representatives in the full fields and the next Cassels–Tate value remain unknown.

## 1. The pairing

Use the basis and Jacobian of the [four-descent](../rank3457/descent.pdf), the torsor $V$ of the [eight-descent](../mixed3457/mixed.pdf) and the notation of the [multinorm reduction](../higher3457/NOTES.md). Write $A$ for the 2-primary part of the Tate–Shafarevich group. The inputs include $2[V]=e_2$, $A[4]=2A[8]$ and orthogonality of $A[4]$ to $A[2]$. Put $[V']=[V]+e_1$ and choose $2b'=[V']$. For any $4b=e_2$,

$$
\langle b,e_1\rangle=\langle b',e_1+e_2\rangle .
$$

Indeed $b-b'$ belongs to $A[4]$ and alternation gives $\langle b',4b'\rangle=0$. The target on the right is represented by mask 112. Its coordinates below are Kummer evaluations. To obtain coefficients of the torsion basis for a Brauer class, multiply the other three coordinates in each position, using the Weil matrix of the eight-descent.

Let $K=K_l$ be one of the two quadratic fields, with $l=0,1$. For a mask $m$ let $a_j=\alpha_{lj}\delta_{mj}$, with the representative of $\delta$ chosen by [rational.py](rational.py). The fifth entry is the product of the first four. We use $m=32$ and the seven marked charts

| Field | Masks |
| --- | --- |
| $K_0$ | 47, 50, 38 |
| $K_1$ | 34, 37, 43, 42 |

For each marked chart define $F=K(\sqrt{a_1})$ and $E=K(\sqrt{a_1},\ldots,\sqrt{a_4})$. Their absolute degrees are 4 and 32 by the independence test in the multinorm reduction.

## 2. A common shifted lift

**Proposition 1.** The constants in [solution.json](data/solution.json) and [aligned.json](data/aligned.json) define the restrictions of one everywhere locally soluble eight-cover over $V'$.

**Proof.** In both charts of $V$ multiply the four radicands by the coordinates of $\epsilon_1$. This twists by the same rational two-torsion cocycle in each chart. The bridge and descent multipliers of the eight-descent are unchanged since the common factors cancel in their defining ratios. The local point construction on the new charts checks these same transitions.

For each index $i$ supplement the factors of equation (5) in the eight-descent by rational norms. With $j$ ranging over the four indices other than $i$, a factor of mask $M$ has the form $p^2-q^2D_M$, where $D_M$ represents the product of the differences $w_i-w_j$ selected by $M$. The product of the factors containing $j$, times the square of the supplied scale, equals $\delta_{mi}\delta_{mj}$. [shift.py](shift.py) checks the merged identities exactly. There are 9, 10, 9 and 10 new factors at mask 32. The norm calculation also proves independence of the four new radicands since multiplication by rational numbers leaves their norms unchanged modulo squares.

Outside the 76 small primes the added norms and $D_M$ are units. With $h$ the common positive denominator, the two conjugate factors $h(p\pm q\sqrt{D_M})$ have product of valuation $2v(h)$ and at least one is a unit by primitivity. Both valuations are even. Equation (14) of the eight-descent therefore gives the original vertical parities. The computed signs at infinity and the parities at all 76 primes agree with those of the original chart norms. Thus the original [norm corrections](../higher3457/norm.json) apply to the shifted charts.

Write $G_i$ for the normalized function of the chart. As in the multinorm reduction, an existing half of $[V']$ gives four functions over the rational torsor with the same divisor labels as $G_i$. Their ratios are constants times squares. The norm square class of each constant is fixed by the preceding calculation. Two choices with the same norm square class differ by a rational factor modulo squares, by Hilbert 90. For the support of that rational factor one needs individual valuations. Write $G_i=\lambda_i^0 h_i$ modulo squares, where adjoining a root of $h_i$ gives the corresponding character of an existing locally soluble lift. For a prime outside the 76 small primes and the ramification of $K_l$, choose a rational local point on that lift off the relevant divisors. At its image each $h_i$ is a square. Thus at every place above this prime the valuation of $\lambda_i^0$ has the same parity as that of $G_i$. The factor $B(x+y\sqrt{k})$ in the earlier [norm calculation](../higher3457/NOTES.md) corrects precisely these individual parities. The remaining rational factor has even valuation because $K_l$ is unramified there. This confines its square class to the claimed support. The equations for these rational factors require a common local Kummer vector in both charts. The matrix has 776 rows, 632 columns and rank 617, unchanged on augmentation. The seven diagonal Selmer vectors and the eight individual changes by the defining radicand of $K_l$ exhaust the kernel. Changes by the defining radicand are trivial over the corresponding field. The diagonal changes twist the existing lift by a two-Selmer class. Each local twist comes from a rational local divisor under the Kummer map and preserves local solubility. Existence of one compatible half therefore proves compatibility of the computed solution.

For the other labels translate the base by the rational divisor $4D_0$ plus the sum of the known divisors selected by $m$ XOR 32, with the sign of $D_0$ fixed by [marks.py](marks.py). Its Mumford polynomial $U$ gives rational multipliers satisfying

$$
\eta_j^2=U(w_j)\delta_{32,j}/\delta_{m,j},
\qquad \prod_j\eta_j=N\delta_{32,5}/\delta_{m,5}.
$$

Equation (9) of the eight-descent transports the point. Pulling back $G_i$ from this chart preserves its half-divisor label. Its ratio to the original shifted function on the same field is a constant times a square. Its norm is a square by the matching norm calculation, so Hilbert 90 makes it rational modulo squares. At each place outside the support, compare the two functions at a local point and its transported point. Their individual valuation parities agree by the vertical calculation. The rational ratio therefore has the same support bound. Matching the two evaluations gives 79 columns, rank 78 and the single kernel generator defining $K_l$. The first field gives 253 equations and the second 250. The direct projector formula at a second choice of local points checks all eight initial constants against the local equations at the 77 places. Solving again for the seven sets of ratios gives the same constants. This proves the proposition. ∎

Taking $Y=4D_0$ in each marked chart now gives an $E$-point of $V'$ by the doubling cubic of [models.py](../higher3457/models.py). The values $G_i/\lambda_i$ there give the four relative Kummer constants for the eight-cover over $E$. [seven.py](seven.py) computes their coefficients in the 16 radical monomials over $K$. Two evaluators check their square classes at 38 split specializations. Each of the seven binary matrices has rank four. These are models over the indicated fields. We have not calculated transition multipliers on the new square roots themselves.

## 3. Intermediate elements

**Proposition 2.** For each of the seven fields and $j=1,\ldots,4$ the certificates specify $h_{mj}\in K^\times$ and $u_{mj}\in F^\times$ satisfying

$$
\prod_m N_{K_l/\mathbb Q}(h_{mj})\equiv\delta_{112,j},\qquad
N_{F/K}(u_{mj})\equiv h_{mj},\qquad
u_{mj}\in N_{E/F}(E^\times)F^{\times2}.
$$

Here the product uses the indicated base field for each label and congruence means equality modulo squares.

**Quadratic fields.** The first equality is checked directly in [midcheck.py](midcheck.py). The search used a binary norm matrix with 1,906 rows and 731 columns of rank 713, unchanged after the four targets were appended. The certificate consists of products of factors $x+y\sqrt{k}$ with $x^2-ky^2=c z^2$, where $K=\mathbb Q(\sqrt{k})$. Outside ramification and the primes of $c$ and $\gcd(x,y,z)$ the valuations of each factor are even. At a split prime at most one conjugate vanishes after reduction, and an inert divisor would divide both coefficients. This proves the stated support bound without factoring $z$. The checker verifies $(h_{mj},a_i)=1$ at every remaining place, including the dyadic and real places, with 29,888 local tests. The radicands have even valuations away from the original support and ramification.

**Quartic fields.** For each $h=h_{mj}$ and each of the four $a=a_i$, [simpleconics.py](simpleconics.py) checks an exact identity $x^2-a y^2=h$ over $K$. There are 112 identities. To find the points, [conic.py](conic.py) takes the coefficient of $\sqrt{k}$ in $ahX^2-hY^2-aZ^2$, minimizes the resulting rational form in six variables and constructs a totally isotropic three-space. On this space the original form is rational. For the resulting ternary matrix $G$ the search uses $G\oplus\langle k\det G\rangle$. A nonisotropic first component of a zero has orthogonal binary complement of determinant $-k$ modulo squares, hence split over $K$. From a point on the original form take $x=hX/Z$ and $y=hY/(aZ)$. The exact identities suffice independently of the search procedure.

For $a=a_1$ write $u=t(x+y\sqrt a)$. The correcting factor $t\in K^\times$ leaves the norm unchanged modulo squares. At a nonsplit place of $F/K$ the projection formula gives $(u,a_i)=(h,a_i)=1$ for $i=2,3,4$. At split places [checkquartic.py](checkquartic.py) checks both roots and all three symbols. There are 8,592 tests at the retained places.

**Support of the correction.** Let $S_0$ consist of the 76 small primes and all primes ramifying in the two base fields. Both quadratic rings have basis $1,\sqrt k$. Outside $S_0$ form the fractional ideal

$$
I=(x)+(y)\sqrt{(a)}.
$$

To compute it, clear $a$ by a rational square $D^2$ and write $D^2a=gC$ with $C$ primitive and $g$ a positive integer. Let $u_0^2,n^2$ be the parts of $g,|N(C)|$ outside $S_0$. Then $\sqrt{(a)}=(u_0/D)(n,C)$ away from $S_0$, since a primitive element can vanish at only one prime above an unramified split prime and at no inert prime. Take a common denominator $L$ and the integral basis matrix $B$ of the resulting $LI$. Its absolute determinant is $d_I$. The first part $t_0$ of $t$ is certified by a primitive triple $(v_1,v_2,w)$ with $Lt_0$ given by $vB$ and

$$
N(Lt_0)=f d_I w^2,
$$

where $f$ is supported on $S_0$ up to sign. The quotient ideal $(Lt_0)/(LI)$ has even valuations away from $S_0$. Indeed its norm there is a square. At a split prime both valuations cannot be positive, and at an inert prime a positive valuation is impossible, since either event would force $p$ to divide both coefficients of $v$ and also $w$. Thus $v(t_0)\equiv v(I)\pmod 2$. The remaining factors of $t$ use the same primitive norm support check as above.

At an omitted split place of $F/K$ the smaller of the two valuations of $x\pm y\sqrt a$ equals $v(I)$, since 2 is a unit. If any remaining $a_i$ is nonsquare, it defines the unramified quadratic extension and $(h,a_i)=1$ forces $v(h)$ even. The two valuations then have the same parity, and both are even after the correction. If all remaining $a_i$ are squares no correction is needed locally. This accounts for every omitted place.

**The local-to-global step.** For a multiquadratic extension $E/F$, local norm membership modulo squares is equivalent to trivial Hilbert symbols against its radicands by local duality. It implies global membership modulo squares as follows. Put $P=\operatorname{Ind}_E^F\mathbb F_2$ and let $M$ be the kernel of summation to $\mathbb F_2$. The connecting obstruction belongs to $\mathrm{Sh}^2(M)$ by Shapiro and Kummer. By [Poitou–Tate duality, Theorem III.8.6(ii)](https://www.math.uni-duesseldorf.de/~kammeyer/galois.pdf#page=27) it suffices to show $\mathrm{Sh}^1(P/\mathbb F_2)=0$, with diagonal inclusion. A locally trivial class lifts to a quadratic character of $G_E$ since the obstruction in $\operatorname{Br}(F)[2]$ is everywhere zero. At each place the character is the restriction of one character over the base, simultaneously at all embeddings. It is therefore invariant under $G_F$ by Chebotarev. If nonzero, its kernel defines a central extension of $\operatorname{Gal}(E/F)$ by a group of order two. Every element of this extension has square one. Indeed choose an unramified Frobenius in its conjugacy class. Its square is in $G_E$ modulo the kernel and has trivial character by the local restriction property. The extension is thus an elementary abelian group, and the character extends to $G_F$ by linear algebra. This proves the assertion and Proposition 2. ∎

## 4. A reduction for the next quadratic step

Fix one corrected $u=t(x+y\sqrt a)$ with $a=a_1$ and choose $b=a_i$, $i\in\{2,3,4\}$. Take the corresponding retained solution $p^2-bq^2=h$ and put $v=t(p+q\sqrt b)$. Then $u,v$ have the same norm to $K$. Choose the sign of $v$ so that $c=2t(x+p)$ is nonzero. This is possible since $x=p=0$ would make $a/b$ a square. In $F(\sqrt b)$ one has

$$
N_{F(\sqrt b)/F}(u+v)=c u.
$$

A point on the following quadric over the quadratic field $K$ gives a preimage of $u$ under this norm.

$$
X^2-bY^2=c(Z^2-abW^2).
$$

Indeed multiply $u+v$ by $(Z+W\sqrt{ab})/(X+Y\sqrt b)$. Neither binary norm vanishes at a nonzero global point, since $b$ and $ab$ are nonsquares.

To see solubility, use the local conditions on $u$ from Proposition 2. At every place of $K$ where $a$ is a square the identity above makes $c$ a local norm from $K(\sqrt b)$. Elsewhere the local characters of $b$ and $ab$ either include a trivial character or are independent. In both cases the product of the two norm subgroups is the full multiplicative group. The quadric has a point everywhere locally and hence globally by Hasse–Minkowski. This reduces each individual next step to a quadratic form in four variables over $K$. Choosing one of its points does not yet ensure compatibility with the last two characters.

## 5. All four coordinates are required for the retained equations

**Proposition 3.** For the representatives in [conics.json](data/conics.json) and [quartic.json](data/quartic.json), both choices of sign in Section 4 give nonzero $c$. On each of the resulting 168 projective quadrics every $K$-point has $XYZW\ne0$.

**Proof.** There are seven fields, four target coordinates, three remaining radicands and two choices of sign. The diagonal coefficients in the order $X,Y,Z,W$ are

$$
1,\quad -b,\quad -c,\quad abc.
$$

Omit the coordinate proposed to be zero. For each of the 672 resulting ternary forms, [sections.json](data/sections.json) specifies an odd prime $p\le79$ split in $K=\mathbb Q(\sqrt k)$ and a root of $k$ modulo $p$ specifying an embedding into $\mathbb Q_p$. At this embedding remove even powers of $p$ from the three coefficients by scaling the variables. Two coefficients have the same valuation parity, the third has the opposite parity. If the two units in the repeated parity class are $u,v$, then $-uv$ is a nonsquare modulo $p$.

Indeed [sections.py](sections.py) reconstructs the correction factor from the two-dimensional integer lattice and the retained conic solutions. Its row basis uses the gcd of the first column and the gcd of the two-row minors. It lifts the specified root of $k$ until the first nonzero digit of each coefficient is certified, and tests the unit product by Euler's criterion. This proves each local obstruction by direct integer arithmetic, independently of the Hilbert-symbol search in [search_sections.py](search_sections.py).

For clarity, in any putative nonzero local solution take the summands of minimum valuation. A unique minimum is impossible. A tie must occur in the repeated parity class. Reduction after division by this minimum power of $p$ would make $-uv$ a square, a contradiction. This proves the proposition. ∎

For example, at mask 47, with zero-based target 0, radicand 1 and positive sign, the root 1 modulo 3 excludes the sections $X=0$, $Y=0$ and $Z=0$. The root 3 modulo 43 excludes $W=0$. Changing only this last certificate to the root 1 modulo 3 fails verification.

The proposition concerns the displayed equations in these coordinates. It does not exclude other representatives, changes of basis or solutions with all coordinates nonzero. The local argument in Section 4 proves that a point on the full quadric exists. Simultaneous compatibility with the last two characters still requires a separate calculation.

## 6. Scope

The data fix the shifted lift and intermediate norm classes. To use the indicated corestriction construction one still needs explicit elements of $E$ above the $u_{mj}$, suitable functions on the eight-cover and their compatible local evaluations. No value of the next pairing, order of the 16-Selmer group or improved rank bound follows here. The arguments rely on the cited previous descents. AI tools assisted with derivation, implementation and exposition. There is no full Lean formalization or external peer review of this note.
