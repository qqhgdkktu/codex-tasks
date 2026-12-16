# Multinorms from fibres of the eight-cover of S3457

**Mikita Aharodni**

16 December 2026 · Research note for technical review

Let $X\to V'\to Z\to J$ be the tower of torsors in the [shifted descent](../sixteen3457/NOTES.md) and [the calculation on the eight-cover](../global3457/pairing.pdf). Each arrow is geometrically multiplication by two. The last arrow represents $\epsilon_2$ in the two-Selmer group by §5 of the [eight-descent](../mixed3457/mixed.pdf). We use the four Kummer coordinates paired with $T_1,\dots,T_4$, the rational branch differences in the quintic model. Write $\delta_r$ for the tuple of square classes with Selmer mask $r$. In increasing bit order the seven generators are $T_1,\dots,T_4,D_0,\epsilon_1,\epsilon_2$. Put $\Gamma=\langle T_1,\dots,T_4,D_0\rangle\subset J(\mathbb Q)$. For $0\leq r<32$ use the representative $R_r$ with these five coefficients in $\{0,1\}$.

**Proposition.** There is a finite family of degree-512 fields $F$ with $X(F)\ne\varnothing$ for which every coordinate of $\epsilon_1$, $\epsilon_2$ and $\delta_{112}$ belongs to
$$
 \mathbb Q^{\times 2}\prod_F N_{F/\mathbb Q}(F^\times).
$$
More precisely, let $S$ be the set of 72 finite primes of the two-descent support. A rational square class with even valuations outside $S$ belongs to this product modulo squares if and only if its valuation at $106207$ is even. For all four coordinates of a Selmer mask $m$ the single condition is $m_0=m_2$, with bit 0 least significant. Exactly 64 masks satisfy it. In particular masks 32 and 64 work separately, as does 112, whose image in the Tate–Shafarevich group is $e_1+e_2$. The conclusion also holds for the four coefficient characters obtained by multiplying the other three coordinates in each position.

The assertion uses the preceding descent results. It is an existence result about norms modulo squares. The proof supplies no upper-field elements. The [quadratic factorization](README.md) provides the intermediate weights for mask 32. The next pairing is still unknown.

## The fields

In [points.json](points.json) each record gives a positive integer $d$ and a tuple $(b,c,u,v)$. It defines a point $C$ of $J(K)$ with $K=\mathbb Q(\sqrt d)$ and Mumford coordinates
$$
 (x^2-bx+c,\ \sqrt d(ux+v)).
$$
The five indices $0,9,13,16,25$ refer to the radicands in [the quadratic divisor list](../rank3457/divisors/examples.json), in row order with both radicands counted and the first index zero. The checker verifies the Mumford identity and $\delta(C)=\operatorname{res}_{K}\delta_{64}$ directly. Thus a preimage $q\in Z(K)$ above $C$ exists. Indeed the class of this fibre is $\operatorname{res}\epsilon_2+\delta(C)$. All choices of $q$ differ by rational two-torsion.

For every $r<32$ take a point $B$ of $V'$ above $q+R_r$ and let $E$ be its field over $K$. For every $t<32$ take a point of $X$ above $B+R_t$ and let $F$ be its field over $E$. Use all five bases and all these choices, including conjugates when working in a fixed algebraic closure. Changing $B$ by two-torsion just permutes the last set of labels. It suffices to keep one representative of each of the $5\cdot32\cdot32$ labelled towers, since conjugate fields have the same rational norm groups. Adding $2\Gamma$ to the first set of shifts produces the same collection, since the shift on the second level then changes by $\Gamma$ and shifts by $2\Gamma$ there leave the field unchanged.

## Independence calculations

Write square classes additively. Let $D$ be the rational span of the five $d$ and let $\Delta_r$ be the span of the four entries of $\delta_r$. Write $\mathcal R=\{1,\ldots,31\}\cup\{64,\ldots,95\}$. The Legendre tests in [fibres.py](fibres.py) give the following bounds, using 315 primes at which all the entries are units.

* $\dim D=5$ and $\dim(D+\Delta_r)=9$ for every $r\in\mathcal R$.
* $\dim(D+\Delta_r+\Delta_{16})=13$ for $r\in\mathcal R\setminus\{16\}$.
* For every $r\in\mathcal R$ and every nonzero four-bit row $c$, at least one of the classes $c\cdot\delta(T_i)$ is outside $D+\Delta_r$.

A nonzero minor of such a matrix proves independence in the rational square-class group. In the last test the first nine columns already have rank nine.

Let $a$ be the class over $K$ of the fibre of $V'$ at $q$. The field $E$ is obtained by adjoining the four roots with classes $a+\delta_r$. For conjugation $\sigma$ on $K$ one has
$$
 \sigma q-q=-C+T,\qquad
 \sigma a+a=\operatorname{res}_{K}\delta_{64\oplus j}
$$
for some rational two-torsion point $T$ of mask $j$. Indeed doubling the first difference gives $-2C$, and translating a point of a torsor by a Jacobian point changes the fibre characters by its Kummer class. This argument does not require identification of $a$ with a tuple from a different four-cover.

The four entries of $a$ are independent even modulo rational classes in $K$. Apply $\sigma+1$ to a putative relation and use the first rank calculation. The labels of the $E$ over a fixed $K$, including conjugates, can consequently be taken to be $0,\ldots,31,64,\ldots,95$. Two different fields in this list are linearly disjoint over $K$. In a relation, conjugation forces the two exponent rows to be equal, leaving a relation in $\Delta_{r\oplus s}$ modulo $d$. In particular the rational classes killed in $EE'$ for distinct labels $r,s$ above the same base are precisely the span of $d$ and $\Delta_{r\oplus s}$. The fields with labels $0,16$ and any third label are jointly linearly disjoint, by applying the same argument to the sum of three rows and using the second rank test.

For different quadratic bases $K,K'$ work over $KK'$. Conjugate first one square root and then the other. The same computation forces the two exponent rows separately to vanish. Thus $E$ and $E'$ retain their relative degrees and are linearly disjoint after base change to $KK'$. The only rational classes killed in $EE'$ are in the span of $d,d'$. Two fields with labels $0,16$ from one base and a field from the other remain jointly disjoint over $KK'$, by the first rank test on $\Delta_{16}$.

For fixed $E$ let $g$ be the four characters of the fibre of $X$ at $B$. The upper fields are given by $g+\delta_t$. The group $\operatorname{Gal}(E/K)$ acts on $B$ through all translations by $J[2]$. Thus $g$ changes under these translations by $\delta(T_i)$. A nonempty product of entries of $g$ cannot be a rational class in $E$ by the third test. Consequently each upper extension has degree 16 over $E$, and $[F:\mathbb Q]=512$. The same rank argument used for the middle labels shows that the upper labels $0,16$ and any third label are jointly disjoint over $E$. Conjugation over $K$ permutes the sixteen upper labels with a fixed coefficient of $D_0$ transitively. Thus at most $5\cdot32\cdot2=320$ rational norm groups are needed. We use the full set of transported characters below.

One further observation will be used to compare different middle fields. In $L=EE'$ for $E\ne E'$, all eight entries of $g,g'$ are independent modulo rational classes. Indeed, the automorphisms fixing $E'$ act on $E$ through all translations by $J[2]$ over its own base, by the disjointness just proved. Applying such automorphisms to a relation leaves the classes $c\cdot\delta(T_i)$ trivial in $L$, which is impossible for $c\ne0$ by the third test and the calculation of the rational kernel in $L$. Interchanging the fields proves the assertion. There is also a label $h<32$ for which the four entries of $\delta_h$ stay independent in $L$. Take $h=16$ except when the bases agree and $r\oplus s=16$, in which case take $h=1$. The first two rank tests apply.

## Local calculation

At a place $p$ use the image $P_Z$ of a point of $X(\mathbb Q_p)$ and let $P$ be its image in $J$. Suppose $K$ admits a local embedding. The two values of $C$ are negatives of each other and
$$
 2(P_Z-q)=P-C.
$$
Hence either sign in $P\pm C$ can be used if the embedding is allowed to vary. Compute a half $Y$ of that sum. The ambiguity by rational two-torsion is absorbed in $R_r$. For $H=Y+R_r$ the extension generated by the four square roots of $\delta(H)$ is a completion of the middle field, up to relabelling and the harmless shifts by $2\Gamma$. In that field compute a half $A$ of $H$. The upper extension is obtained from the four classes $\delta(A)+\delta_t$ for some choice of $t$.

To see this directly, write $H=P_Z-(q+R)$ for a shift $R$ in $\Gamma$. Then the image of the local point of $X$ in $V'$, translated by $-A$, is a point over $q+R$. Translating that point a second time by a rational shift gives the asserted upper fibre. All choices of a local point in either fibre occur under some embedding, since the degrees proved above are the full geometric fibre sizes.

The local computations use the 72 primes of the two-descent support.

* At the real place and 27 odd primes the known subgroup $\Gamma$ surjects onto $J(\mathbb Q_p)/2J(\mathbb Q_p)$ and one of the five bases splits. It then surjects modulo four as well, so some upper field has a degree-one completion.
* At 43 further places, including 2, the code finds shifts giving trivial classes at both steps. It uses the two charts of the shifted descent to recover $P=2Y_A+R_A=2Y_B-R_B$ with the notation of the eight-descent. The four character tests for $X$ are squares in a split chart, or in both quadratic completions at 2 where the restriction kernels have trivial intersection. Every half is checked by tangent doubling.
* At 137 the code exhibits both an unramified extension and a totally ramified extension of degree four. These supply all square classes jointly. The unramified extension supplies all units and the totally ramified one supplies an odd valuation.
* At 106207 an unramified extension suffices because the four entries of $\delta_{112}$ have even valuations. In both exceptional cases one first adjoins a nonsquare unit. The upper characters then have even valuation. For the other completion at 137 one first adjoins $\sqrt{137}$ and the nonzero upper characters are all the same class of odd valuation.

Conversely at 106207 all five bases split. For each of the two embeddings and all 32 rational shifts the four classes of $H$ span the nonsquare unit class. This is verified in all $5\cdot2\cdot32=320$ cases. Every middle completion and hence every upper completion then has even residue degree. The valuation of every rational norm is even there. The four valuation rows on the seven Selmer generators are $5,0,5,0$ in binary mask notation, proving necessity of $m_0=m_2$.

At every remaining prime the Jacobian has good reduction and the residue characteristic is odd. At least one base is unramified since the five radicands have gcd one. Over such a completion the difference between $P_Z$ and a chosen marked point is a Jacobian point. Its fourth roots are defined over an unramified extension by étaleness of multiplication by four on the abelian scheme. Thus an upper completion is unramified and every class with even valuations outside $S$ is a unit modulo squares at this prime.

## Global passage

We give details since a family of iterated multiquadratic fields need not be Galois over the ground field. Apply the local-global argument of the [multinorm reduction](../higher3457/NOTES.md) to
$$
 0\longrightarrow M\longrightarrow
 P_0=\bigoplus_F\operatorname{Ind}_F^{\mathbb Q}\mathbb F_2
 \longrightarrow\mathbb F_2\longrightarrow0
$$
with the summation map. Every class supported on $S$ with even valuation at $106207$ is locally in the image on $H^1$, by the preceding calculation and Shapiro's lemma. The global obstructions lie in $\mathrm{Sha}^2(M)$. By Poitou–Tate duality it suffices to show $\mathrm{Sha}^1(P_0/\mathbb F_2)=0$, with diagonal inclusion. The obstruction to lifting a locally trivial class to $H^1(P_0)$ vanishes by the local-global principle for the Brauer group. A lift is a tuple of quadratic characters on the absolute groups of the $F$. At each rational place they are restrictions of one local character at every embedding. Therefore all transported characters, including those for conjugate fields, agree on the absolute groups of pairwise composita by the local-global principle for quadratic characters. In particular each character is invariant under the normalizer of its field.

For a fixed $E$ the upper fields are Galois over $E$. Their characters glue to a unique character on the absolute group $G_E$. Indeed the normal subgroups for labels $0,16$ generate $G_E$ by disjointness. Their characters are invariant and agree on the intersection, so the sum of their values on a product gives a well-defined homomorphism. For any third upper field the intersections of its absolute group with these two subgroups generate its absolute group by joint disjointness. Hence the glued character restricts correctly there. The collection is preserved by transport, so these glued characters are invariant under the corresponding normalizers.

We must still verify agreement of the characters on $G_E$ and $G_{E'}$ over $L=EE'$. Fix one upper label $t'$ over $E'$. The two upper fields of labels $0,h$ over $E$ and this field over $E'$ remain jointly disjoint over $L$. Their twelve radicands span the entries of $g,\delta_h,g'+\delta_{t'}$, independent by the observation at the end of the rank argument. It follows that the character on $G_E$ agrees with the character of the fixed field over $E'$ on the absolute group of its compositum with $L$. Indeed equality holds on the two subgroups obtained by adjoining the fields of labels $0,h$, and these generate that group. Varying $t'$ over $0,h$ now proves agreement on $G_L$, since those two upper fields on the second side are disjoint over $L$.

Over each quadratic base we can consequently glue the middle characters by the same two-label argument with $0,16$. For two different bases, agreement over $KK'$ follows first by fixing one middle field on the second side and using labels $0,16$ on the first, then using those two labels on the second side. The three-field disjointness over $KK'$ was established above. Finally any three of the five quadratic bases are jointly disjoint. The same argument glues their characters to a rational character. The tuple thus comes from the diagonal, so the original locally trivial class is zero. This proves the proposition.

## Verification and limits

Run Sage Python on [fibres.py](fibres.py) with the absolute path of the task root as its argument. The [recorded output](test.log) gives local choices for each direct test. Only the two Kummer steps at the specified local points, the rational rank tests, and the five quadratic divisors are recomputed. The code reuses the established local models and tangent interpolation. It runs the local checks twice with 43 additional digits on the second pass. These calculations are not formalized in Lean. AI tools assisted with the mathematics, code and exposition. There has been no external peer review.
