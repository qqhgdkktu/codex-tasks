# Quadratic norm factors for the next Cassels–Tate pairing on S3457

**Mikita Aharodni**

16 December 2026 · Research note for technical review

**Can one find explicit norm factors for the four coefficients of the residual class $\epsilon_1$?** Over five quadratic base fields the answer is yes. We give 20 elements and show that their square classes admit further lifts from products of upper fields. The elements in those upper fields, the full local evaluation on the sixteen-cover, and the global pairing remain to be computed.

[Preprint, Sections 9–12](../sign3457/signals.pdf) · [General multinorm argument](FIBRES.md) · [Quadratic weights](weights.json) · [Middle fields](middle.json) · [Local checks](targets.log) · [По-русски](#по-русски)

## Statement

Use the [two-Selmer basis](../unbounded/genus2/certificates/fast_cert.json) of the genus-two Jacobian for [S3457](../unbounded/S3457.csv). In the tower $X\to V'\to Z\to J$ each morphism is geometrically multiplication by two. The [preceding norm obstruction](../lift3457/lift.pdf) applies to seven specific marked towers. We use a different family, beginning with five explicit points $C_l$ over $K_l=\mathbb Q(\sqrt{d_l})$ from [points.json](points.json). Each lies below a point $q_l\in Z(K_l)$. The index $l$ here refers to the [divisor list](../rank3457/divisors/examples.json). It is unrelated to the two chart indices in the sign calculation.

Write $R_r$ for the representative with binary coefficients of label $0\le r<32$ in $\Gamma=\langle J[2],D_0\rangle$. Put $B\in V'$ above $q_l+R_r$ and choose a point of $X$ above $B+R_t$ with $0\le t<32$. Let $E$ and $F$ be their successive fields. The [degree and disjointness argument](FIBRES.md#independence-calculations) gives $[E:\mathbb Q]=32$ and $[F:\mathbb Q]=512$.

Write $\beta_i=\prod_{j\ne i,\,j<4}\delta_{32,j}$ for the four coefficient characters of $\epsilon_1$ in the rational two-torsion basis. A row with key *i-l* in [weights.json](weights.json) consists of five integers $(n,x,y,z,q)$ defining $b_{li}=q(x+y\sqrt{d_l})$. The following equalities are in square-class groups.

$$
 \prod_l N_{K_l/\mathbb Q}(b_{li})=\beta_i,\qquad
 b_{li}\in K_l^{\times 2}\prod_F N_{F/K_l}(F^\times).
$$

For the second assertion the following numbers of labels suffice. The [list of labels](targets.log) refers to the precise choices of $q_l$ below. We make no minimality claim.

| Base label | Conjugation mask | Middle labels retained | Upper norm groups sufficient |
| ---: | ---: | ---: | ---: |
| 0 | 64 | 31 | 62 |
| 9 | 70 | 30 | 60 |
| 13 | 73 | 23 | 46 |
| 16 | 75 | 24 | 48 |
| 25 | 79 | 24 | 48 |
| Total | | 132 | 264 |

The [general result](FIBRES.md) also determines the product of rational norm groups on classes supported at the 72 primes. Its valuation test admits 64 Selmer masks. The table above is specific to the four chosen targets.

## Recovering the marked middle fields

Let $A_l$ be the four square classes of the fibre of $V'$ at $q_l$. The middle field of label $r$ is obtained by adjoining the four roots of $A_{lj}\delta_{r,j}$ over $K_l$. The two coefficients in each entry of [middle.json](middle.json) are in the basis $1,\sqrt{d_l}$. On base zero fix $q_0$ by the shifted chart and check the equality of its image with $C_0$. Thus $A_0=\alpha_0\delta_{32}$ in the notation of the [shifted descent](../sixteen3457/NOTES.md).

For $l\ne0$ compute a half $B_l$ of $C_l-C_0$ in $J(K_lK_0)$ and check the tangent identity. The difference between this half and $q_l-q_0$ is rational two-torsion. Translate $q_l$ by it. This specifies the new choice of $q_l$ over its own base. Over the compositum we have $A_l=A_0\delta(B_l)$. The only ambiguity in descending each coordinate to $K_l$ is multiplication by $d_0$.

For $u=a+b\sqrt{d_0}$ over $K_l$ with $a^2-d_0b^2=v^2$, the identity $(u\pm v)^2=2(a\pm v)u$ supplies a representative in $K_l$ whenever the chosen factor is nonzero. The true representative has even valuation at every place above 83. Indeed $V'$ has a local point, and the difference of its image with $q_l$ is a point of $J$ over that completion. Its Kummer class is unramified by good reduction. The fields $K_l$ for $l\ne0$ are unramified at 83, and $d_0$ has valuation one. The parity therefore removes the ambiguity. [middle.py](middle.py) checks the stored representatives modulo squares by exact quadratic and biquadratic arithmetic. It also recomputes the conjugation mask from the norms.

## Construction and verification of the weights

The [optional construction](construct.py) assigns each original support prime to a base with a suitable local fibre. It changes pairs of rational norms by the same auxiliary prime so that the target is preserved. The first binary system forces the required norm classes to be local squares away from their assigned places on the original support and imposes the ramification conditions. PARI supplies primitive triples solving $x^2-d_ly^2=n z^2$. A second binary system chooses $q$ without altering the norm class. It makes each weight a square at the undesired local branches. At primes outside the original support the allowed auxiliary factors split in the corresponding base and the known subgroup fills the local Kummer image.

The [verification](targets.py) checks the primitive identities, $\gcd(z,d_l)=1$ and the four rational products directly. There are 165 additional primes among the factors of $nq$, all at most 2381. At all further primes each valuation of the weight is even. In fact if $p$ divides $z$, it is unramified by the gcd condition. In the inert case divisibility forces both $x,y$ to vanish modulo $p$, violating primitivity. In the split case only one factor can be divisible by $p$ and its order is $2v_p(z)$. Thus no factor of $z$ outside the two lists creates a further odd valuation.

At full local rank for $\Gamma$, a split base with a split middle fibre admits a further shift giving a split upper fibre. At such places it suffices to retain one middle label for each required embedding. The verifier applies this to both real branches, to the full-rank primes in the original support and to odd valuations at the auxiliary primes. At the other good places an unramified extension suffices for units.

For the other 45 primes, use the [local division checks](FIBRES.md#local-calculation). Form a half of $P+s C_l$ using a chosen local root in $C_l$. This corresponds to the embedding with the opposite sign $-s$ on that root. The other branch is checked to have square weight. Add a representative $R_m$ to the half to obtain $H$. Its four Kummer classes equal those of $A_l\delta_r$ for the actual middle label $r$, up to the relabelling supplied by rational two-torsion. The verifier keeps **every** $r$ with these local classes when the weight is active. Thus the local witness is retained even when the translation is unknown. The tests at 137 use a common embedding for both degree-four extensions. At 106207 the weight has even valuation at the active embedding. At nonsplit places the mandatory square is tested by the identity for $u$ above, allowing the rational kernel generated by $d_l$.

## Why these local conditions suffice

Use the [global proof](FIBRES.md#global-passage) over one fixed $K_l$. Keep all upper labels for each retained middle label. The upper labels with a given coefficient of $D_0$ are conjugate over $K_l$, so only the norm groups of labels 0 and 16 need to be counted. In the gluing proof all their conjugates remain available. The upper characters glue over $E$ using labels 0, 16 and each third label. Agreement over $EE'$ for different retained middle labels uses upper labels 0 and 16, or 0 and 1 when the middle difference is 16. The retained set of middle labels contains 0 and 16 in every base. The same disjointness argument therefore glues the characters over $K_l$. Poitou–Tate duality now gives the second assertion for each individual $b_{li}$. No comparison between distinct bases is needed for this assertion.

## Reproduction

Use SageMath 10.10 and its Python with assertions enabled in this directory.

~~~sh
python3 -B middle.py
python3 -B targets.py
python3 -B construct.py > /tmp/s3457-weights.json
cmp /tmp/s3457-weights.json weights.json
shasum -a 256 -c SHA256SUMS
~~~

The first two commands verify the stored choices. The last construction and comparison are optional. A different conic solver may return other representatives. The recorded run reproduced the file byte for byte. The two local passes differ by 43 digits of precision. The [middle-field log](middle.log) and [full target log](targets.log) give the outputs. The arithmetic and gluing argument are outside Lean apart from the finite count in [Orbit.lean](../sign3457/Orbit.lean). AI tools assisted with analysis, implementation and exposition. There has been no external peer review.

## По-русски

Найдены 20 элементов в пяти квадратичных полях. Произведения их норм дают четыре нужных коэффициента с точностью до рационального квадрата. Для дальнейшего подъёма этих элементов достаточно 264 групп норм из полей степени 512. Доказано существование такого разложения, а сами верхние представители ещё предстоит построить. Глобальное спаривание Касселса — Тейта на этом шаге пока неизвестно.
