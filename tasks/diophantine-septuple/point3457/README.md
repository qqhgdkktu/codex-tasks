# A point descent for quadratic divisors on the S3457 curve

**Mikita Aharodni**

16 December 2026 · Research note for technical review

**Can any of the seven field and mask pairs surviving the norm test occur?** No. In each case the two conjugate points would impose inconsistent conditions on four rational square classes. Together with the [field enumeration](../divisor3457/README.md), this gives a strict bound $|d|>10^{10}$ on the squarefree radicand of a reduced pair whose class lies outside the known subspace modulo two. The proof places no bound on the height of the points.

[Integer verification](check.py) · [SageMath verification](replay.py) · [Norm solutions](norms.json) · [Certificates](certificates.json) · [Lean 4](Rows.lean) · [Run record](audit.log) · [По-русски](#по-русски)

## 1. Statement

Let $a_1,\ldots,a_6$ be the six entries of [S3457](../unbounded/S3457.csv) in their recorded order. Write

$$
 C\colon Y^2=F(X)=\prod_{i=1}^6(X-a_i),\qquad O=(a_6,0),\qquad J=\operatorname{Jac}(C).
$$

This model is obtained from $y^2=\prod_i(1+a_i x)$ by $X=-1/x$ and $Y=X^3y$. For the point $P_0$ at infinity corresponding to $(x,y)=(0,1)$ put $D_0=[P_0-O]$. Write $V$ for the image of $\langle D_0,J[2]\rangle$ in $J(\mathbb Q)/2J(\mathbb Q)$. The [two-descent data](../unbounded/genus2/certificates/fast_cert.json) use the ordered basis $T_1,\ldots,T_4,D_0,\varepsilon_1,\varepsilon_2$, with $T_i=[(a_i,0)-O]$. A mask $k$ selects the vectors at its set bits in increasing weight, starting at weight one. Let $\delta_i(k)$ be the signed squarefree representative of the product of their $i$th coordinates, for $1\le i\le5$.

**Proposition.** For each pair $(k,d)$ in the table there is no point $(\theta,Y)\in C(K)$ with $K=\mathbb Q(\sqrt d)$, $\theta\notin\mathbb Q$ and

$$
 N_{K/\mathbb Q}\left(\frac{\theta-a_i}{\theta-a_6}\right)
 \equiv \delta_i(k)\pmod{\mathbb Q^{\times 2}}
 \qquad (1\le i\le5).
$$

The last three columns count the unramified primes used from 53 onwards, the resulting affine equations and the primes needed in the displayed certificates. Every one of these seven systems has 296 unknowns, coefficient rank 291 and augmented rank 292.

| Mask $k$ | Radicand $d$ | Primes | Equations | Certificate |
|---:|---:|---:|---:|---:|
| 52 | 60,838,489 | 61 | 302 | 55 |
| 52 | 2,008,984,849 | 61 | 302 | 55 |
| 52 | 3,309,603,529 | 61 | 304 | 56 |
| 96 | 5,150,040,289 | 61 | 307 | 55 |
| 107 | 4,523,473,849 | 60 | 297 | 55 |
| 116 | 9,553,716,649 | 61 | 298 | 58 |
| 127 | 138,625,999 | 61 | 305 | 59 |

**Corollary.** For $D\in J(\mathbb Q)$ with image outside $V$, write $P+P^\sigma$ for the effective divisor representing $D+2O$. If the field of this pair is $\mathbb Q(\sqrt d)$ with $d$ a signed squarefree integer, then $|d|>10^{10}$.

*Proof of the corollary.* The [rational-point calculation](../rank3457/divisors/DIVISORS.md) places the images of all rational points in $V$. In particular all six branch points are rational. Their classes relative to $O$ are two-torsion. Both points at infinity are rational because $F$ is monic, and their classes are $D_0$ and $-D_0$. An effective rational pair containing any rational point consists of two rational points counted with multiplicity. A pair with equal abscissae is a hyperelliptic fibre or a double rational point. These cases all give images in $V$.

By Riemann–Roch in genus two, $D+2O$ is effective and has a unique effective representative unless it is the canonical class $2O$. That exception gives $D=0$. Hence outside $V$ the two abscissae are distinct, finite and quadratic conjugates. Each point is defined over the field of its abscissa, since a Galois element fixing that abscissa must fix the corresponding point of the pair. For the support polynomial $U(X)=A(X-\theta)(X-\theta^\sigma)$ the split descent gives coordinate $U(a_i)/U(a_6)$ modulo squares. This is exactly the norm in the proposition.

The [signed field enumeration](../divisor3457/fields.json) applied to all 96 masks outside $V$ leaves precisely the seven listed pairs with $0<|d|\le10^{10}$. The proposition excludes all seven. $\square$

The result for mask 107 concerns the original pair of points. The [calculation on the twist](../divisor3457/twist-4523473849.json) gives mask 41 in the twist basis and a zero pairing row. That row supplies no exclusion. The proof below uses no pairing values.

## 2. Restricting four rational square classes

Write $W_i$ for the five integer roots of the recorded monic quintic, $R$ for the recorded coordinate of $P_0$, and $s=(W_1-R)(a_1-a_6)$. The verifiers check that $s\ne0$, that $W_i=R+s/(a_i-a_6)$ and that $c=\prod_i(R-W_i)$ is a nonzero rational square. Set

$$
 w=R+\frac{s}{\theta-a_6},\qquad
 z_i=w-W_i=(R-W_i)\frac{\theta-a_i}{\theta-a_6}.
$$

Then $\prod_i z_i=cF(\theta)/(\theta-a_6)^6$ is a nonzero square in $K$ and $N(z_i)$ has rational square class $\delta_i=\delta_i(k)$. For $1\le i\le4$ the [integer triples](norms.json) satisfy

$$
 x_i^2-dy_i^2=\delta_i t_i^2,\qquad
 t_i\ne0,\qquad \gcd(x_i,y_i,t_i)=1.
$$

Put $\gamma_i=x_i+y_i\sqrt d$. There are $q_i\in\mathbb Q^\times$ and $u_i\in K^\times$ with

$$
 z_i=\gamma_i q_i u_i^2 \qquad (1\le i\le4).
$$

Indeed, write $N(z_i/\gamma_i)=b^2$ with $b\in\mathbb Q^\times$ and put $a=z_i/(b\gamma_i)$. Then $aa^\sigma=1$. If $a=-1$, take $q_i=-b$ and $u_i=1$. Otherwise $a=(1+a)^2/N(1+a)$, which proves the assertion. The class of $z_5$ follows from the square product.

**Support lemma.** Let $S$ contain the 72 supplied primes and every prime dividing $d$. It contains 2 and all prime factors of the nonzero differences $W_i-W_j$ and of the $\delta_i$, as checked by exact division. The four $q_i$ can be taken to be signed squarefree integers supported on $S$.

*Proof.* Take $p\notin S$ and a place $v$ above $p$, normalized by $v(p)=1$ since $p$ is unramified. If $v(w)<0$ then all five $v(z_i)$ equal $v(w)$, which is even by the square product. If $v(w)\ge0$ then at most one $z_i$ has positive valuation, and that valuation is even for the same reason. This accounts also for a common denominator of all five differences.

For an inert $p$, divisibility of $t_i$ by $p$ would imply $x_i^2\equiv d y_i^2\bmod p$ and hence $p\mid x_i,y_i$, contradicting primitivity. Thus $\gamma_i$ is a unit. At a split $p$ both valuations of $\gamma_i$ are nonnegative and their sum is $2v_p(t_i)$. If both were positive then $x_i\pm r y_i\equiv0\bmod p$ for $r^2\equiv d\bmod p$. As $2r$ is a unit, this forces $p\mid x_i,y_i$ and then $p\mid t_i$, again impossible. Thus both valuations are even. This argument allows prime factors of $t_i$ outside $S$.

It follows that $v_p(q_i)=v(z_i)-v(\gamma_i)-2v(u_i)$ is even. Absorbing rational squares into $u_i^2$ gives the claimed representatives. $\square$

For example $4\,523\,473\,849=17\cdot19\cdot61\cdot229583$. All four primes, including 229583 outside the original list, occur among the generators for each $q_i$. At 239 and 773 outside $S$, the first and second triples respectively have valuation pairs $(2,0)$ for $\gamma_i$. The [control calculation](controls.py) verifies this using roots 83 and 345 and conjugate residues 230 and 126. No restrictions are imposed at ramified primes, at 2 or at the real place. Both signs and all exponents of primes in $S$ are allowed.

## 3. Necessary local conditions

Let $p\in S$ be odd with $p\nmid d$. Work over $\mathbb Q_p$ in the split case and over its unramified quadratic extension in the inert case. For a nonzero element record the parity of its valuation and the quadratic character of its unit part, with a square encoded by zero. The two bits add modulo two under multiplication. By Hensel's lemma they describe its square class. In the inert case every rational unit reduces to a square in $\mathbb F_{p^2}$.

**Local enumeration.** We need an upper bound for the set of possible five-tuples of square classes of $z_i=w-W_i$. Require their sum to be zero. If $v(w)<0$ all five classes are equal, since the ratios reduce to 1 after cancellation. Their common class must be zero. Otherwise choose a nearest root $a=W_j$ and let $t=v(w-a)=\max_i v(w-W_i)$.

* If $v(W_i-a)<t$, the class of $z_i$ is that of $a-W_i$.
* For every remaining $i$, $v(z_i)=t$ by maximality. Group these indices by the residue of $(W_i-a)/p^t$ modulo $p$. In each group the leading residues of the $z_i$ agree. Give each group an arbitrary common character bit.

Taking all choices includes ties and may admit unrealizable combinations, which only weakens the test. Put $M=\max_{i\ne j}v_p(W_i-W_j)$. For $t>M$ only the chosen root remains in the second rule. Its valuation parity is the only dependence on $t$, so the range $0\le t\le M+2$ suffices.

**Split primes.** Choose the embedding given by the smaller of the two roots of $d$ modulo $p$. If the tuple of local classes is $\kappa$, the conjugate tuple must be $\kappa+\delta$ in additive square-class notation, since $z_i z_i^\sigma$ has class $\delta_i$. Retain a tuple only if both belong to the upper bound. The fifth class in either tuple is determined by the first four, because $\prod_i\delta_i$ is a square. Add the classes of $\gamma_1,\ldots,\gamma_4$ to the first four components to obtain the possible eight bits of $q_1,\ldots,q_4$. If $x_i+r y_i$ vanishes modulo $p$, its conjugate is a unit by primitivity and squarefreeness of $\delta_i$. In that case the relation $N(\gamma_i)=\delta_i t_i^2$ determines the class from the conjugate.

**Inert primes.** A norm has even valuation, so $p\nmid\delta_i$. The same primitivity argument as in the support lemma shows that $\gamma_i$ is a unit. The unit character of $z_i$ must equal the rational character of $\delta_i$. Indeed for $\xi\in\mathbb F_{p^2}^\times$,

$$
 \left(\xi^{p+1}\right)^{(p-1)/2}=\xi^{(p^2-1)/2}.
$$

Apply this identity to the unit part of $z_i$, whose norm differs from $\delta_i$ by a rational unit square after removing the even power of $p$. Keep only tuples with the required five characters. The first four valuation parities are precisely the four local bits of $q_1,\ldots,q_4$.

## 4. A certificate of inconsistency

For each field let $G$ be the list consisting of $-1$ followed by $S$ in increasing order. Here $|G|=74$ in every case. Write each $q_i$ as a product of the generators with binary exponents, and concatenate the four blocks of exponents into $b\in\mathbb F_2^{296}$. The local bits of the four $q_i$ are $L_p b$ for a binary matrix $L_p$ evaluated on the generators. The order is valuation then character for each split component, and valuation alone for each inert component. Denote the local possibilities from Section 3 by $A_p$.

Whenever a binary row $h_p$ is constant with value $e_p$ on $A_p$, the necessary equation is

$$
 h_p L_p b = e_p.
$$

A basis of rows annihilating the differences of elements of $A_p$ gives the affine equations in the table. The [certificates](certificates.json) provide a shorter direct check. For each listed prime the entry gives the prime, the bits of $h_p$ and the packed equation. Bit zero of the packed equation is $e_p$, followed by the coefficients of $h_pL_p$ in increasing order. In each of the seven cases the equations sum to

$$
 \sum_p h_p L_p=0,\qquad \sum_p e_p=1
 \quad\text{over }\mathbb F_2.
$$

Thus they require $0=1$, proving the proposition. All certificate primes are at least 53. In particular the calculation for $d=4\,523\,473\,849$ uses 55 primes, of which 17 are inert. All four rational square classes have been allowed to vary simultaneously.

## 5. Reproduction and scope

Keep the neighbouring repository directories in place. The recorded environment was Python 3.13.18, SageMath 10.10 and Lean 4.36.0 with Std. The [integer check](check.py) and [controls](controls.py) require only Python 3.10 or later with assertions enabled. Use the Python distributed with SageMath for the complete check.

~~~sh
python3 -B check.py
python3 -B controls.py
python3 -B replay.py
lean -j1 Rows.lean
~~~

Equivalently run [the verification script](verify.sh) with the same interpreter and Lean on the search path. The [run record](audit.log) reports both systems for every pair. The first system uses all odd unramified primes in $S$. The second uses only those at least 53. Each bracket lists the number of equations, the coefficient rank and the augmented rank. The [checksums](SHA256SUMS) cover this directory.

The first check reconstructs the model, the five norm classes, both systems and the seven contradictions. It compares all packed equations with [the Lean input](Rows.lean). The [SageMath replay](replay.py) shares the source data and conic solutions but imports no search code. It enumerates valuation and character tuples by the pairwise relations $z_i-z_j=W_j-W_i$. For unequal valuations the lower term has the leading residue of the corresponding signed difference. Equal valuations cannot exceed that of the difference and force equal characters when strictly lower. This gives another necessary local test using the same valuation cap. Direct Hensel lifting past the valuation of each norm computes the split classes of $\gamma_i$. The replay verifies each local constant and the final vector sum and recomputes both ranks over $\mathbb F_2$.

The [optional reconstruction](rebuild.py) uses PARI through cypari2 to solve each diagonal conic with coefficients $1,-d,-\delta_i$. The stored solutions are verified by integer identities, so their verification does not require the conic solver. To regenerate the data in a fresh temporary directory, run

~~~sh
work=$(mktemp -d)
python3 -B rebuild.py > "$work/norms.json"
python3 -B check.py --out "$work/certificates.json"
cmp "$work/certificates.json" certificates.json
~~~

The JSON certificate regeneration uses the stored triples. A different conic solver can return different primitive solutions. The reconstruction script checks the seven contradictions with the triples it finds.

The [positive controls](controls.py) include 22 exact quadratic pairs on S3457 from [intersections with cubics](../divisor3457/controls.py). The 1,513 tests at odd primes away from their support discriminants all pass. For these controls one can work with the unreduced discriminant since the primes dividing it are omitted. On 12 auxiliary quintics the known point has $w=\sqrt d$ and the five roots are $\pm a,\pm b,-(d+1)/2$ with $(d-a^2)(d-b^2)=2k^2$. The product at the point is $k^2(1+\sqrt d)^2$. Conjugating any subset of the four chosen norm representatives gives 192 tests of the global assignments and 2,160 local comparisons. The negative controls alter two norm inputs and check the effect of deleting each equation or toggling its constant in the mask 107 certificate.

The Lean theorem **PointDescent.inconsistent** rules out every assignment satisfying the supplied rows for each of the seven entries. Its transitive axiom dependencies are **propext**, **Classical.choice** and **Quot.sound**. The kernel checks the binary sums. The derivation from points, the arithmetic of local classes, the preceding rational-point restriction and the exhaustive field enumeration remain outside Lean. Reproduction of the earlier inputs is described in the [field note](../divisor3457/README.md) and [divisor note](../rank3457/divisors/DIVISORS.md).

The field bound applies only to classes outside $V$. It leaves the rank of the S3457 Jacobian between one and three. The proposition permits points with other norm classes in the same quadratic fields. It does not settle extension of S3457 or the general rational Diophantine septuple problem of [Dujella, Problem 3.2](https://dujella.github.io/pdf/open2.pdf#page=9) and [FrontierMath](https://epoch.ai/frontiermath/open-problems/diophantine-septuple). AI tools assisted with analysis, implementation, checks and writing. There has been no external peer review.

## По-русски

Для всех семи сочетаний поля и маски из предыдущего перебора получено противоречие без ограничения высоты точек. В частности, при $d=4\,523\,473\,849$ и маске 107 строка спаривания на твисте была нулевой, но 55 необходимых уравнений для самой пары сопряжённых точек в сумме дают $0=1$.

Если образ рационального класса делителя на якобиане S3457 по модулю 2 лежит вне подпространства, порождённого $D_0$ и рациональным 2-кручением, то для поля соответствующей пары $\mathbb Q(\sqrt d)$ с бесквадратным $d$ теперь доказано $|d|>10^{10}$. Арифметику проверяют два алгоритма. Lean проверяет несовместность полученных двоичных уравнений. Существование независимого рационального класса, точный ранг и общая задача о рациональной диофантовой семёрке остаются открытыми в этой работе.
