# Local coordinates and normalized second projectors on S3457

**Mikita Aharodni**

*Research note for technical review*

**Abstract.** We evaluate four normalized functions in a specified completion of each marked field at the places selected below. The main table has 955 rows at 287 rational places. Two further tables give 59 rows at 31 primes and 51 rows at 27 primes. The output supplies local square classes for a subsequent comparison of conjugates. These tables alone give no Cassels–Tate value or rank bound.

## 1. Local points and the choice of signs

Use the [signed transition formulas](../../tower3457/transport/README.md), the [marked models](../../sixteen3457/NOTES.md) and the [second projectors](../../tower3457/projectors/NOTES.md). Indices in the code and in this note start at zero. The initial local point is translated by the double of a divisor with the required Kummer class as in the transport computation. At the extra good primes the witnesses are obtained by scanning integral abscissae and retaining four independent local Kummer vectors. Their independence and the final square equations are checked.

At a place with a split quadratic chart choose the four roots $W_i$ at one embedding of that chart. Transport these roots by equation (4) of the signed transition formulas to each embedding of the other base field, then back to the remaining embedding of the first one. When both fields split, the fourth edge of the resulting square is checked separately, excluding the opposite sign. When just one splits, the transported coordinates over that split field must have zero coefficient of the nonsplit radical. The code checks this before returning them to the base. The signed marked-chart changes are then applied within each quadratic field.

At 2 both quadratic fields are nonsplit. The program chooses one set of roots in each field separately, and uses the marked-chart transitions within each field. It does **not** identify the two choices over the biquadratic completion. The separate [dyadic test](../deck.py) verifies that changing the common sheet on either quadratic chart has total sign +1. The checks at 2 within this directory concern only the specified individual choices.

### Passing to the marked equations

Use $Y=2R$, with signed tangent leading coefficient $h_R$ and $t_{Ri}$ as in the transport calculation. For the input vector $v$ and eigenvector $w$ normalized at the positive sign, set $S(v)=\sum_M v(M)/w(M)$. Thus $Pv=wS(v)/16$. Write $C_i=(d_i/\lambda_i)q(P1,P1)$, where $d_i$ is the product of the original common denominators. For the fixed tangent at $2D_0$ put

$$
 r_{0i}=h_0t_{0i}^2(w_i-x_0).
$$

The normalized first equation and the marked coefficient of the archive are

$$
 W_i^2=C_i h_R^2t_{Ri}^4 u_R(w_i)
 \left(\frac{S(v)}{S(1)}\right)^2,\qquad
 \gamma_i=C_i r_{0i}^2.
$$

Indeed equation (1) of the signed transition calculation gives the first identity. In the fixed specialization $u_{2D_0}(X)=(X-x_0)^2$, which gives the second. The marked root used for the next projection is

$$
 Z_i=\frac{W_i r_{0i}S(1)}{\gamma_i h_R t_{Ri}^2 S(v)}. \tag{1}
$$

The [point calculation](localpts.py) verifies the archived coefficient and $\gamma_i Z_i^2=u_R(w_i)$ for all four independent labels. It forms the fifth root by the product convention and checks its square. It also checks that the returned coordinates lie in the prescribed local radical field.

To recover $R$ from $\beta$ the code uses Lagrange interpolation. For $s_j=\sum_i\beta_iw_i^j/F'(w_i)$ and $u_R=X^2-BX+C$, the requirement that the interpolant of $\beta_i u_R(w_i)$ be a monic cubic gives

$$
 s_2-Bs_1+Cs_0=0,\qquad s_3-Bs_2+Cs_1=1.
$$

The remaining coefficients follow by expanding the interpolation polynomials. Substitution at the five branch points verifies the equations.

## 2. Two evaluations of the normalized function

The second procedure takes $R,Z,\gamma$ in place of $Y,z,\alpha$ in the [mixed pairing](../../mixed3457/mixed.tex). Use $M$ for a sign mask on the four auxiliary radicals. The [factor certificates](../../tower3457/projectors/NOTES.md) give $L_f$ with mask $N_f$, quadratic norm $\lambda_f$, and $s_j^2=\gamma_i\gamma_j\prod_{f:\,j\in N_f}\lambda_f$. Write $\overline L_f$ for the factor with the radical term negated. Use $\mu_j=\sqrt{\gamma_i}\sqrt{\gamma_j}$ and $k_f=|M\cap N_f|$. The eigenvector normalized at the positive sign satisfies

$$
 w(M)=
 \prod_{j\in M}\frac{\mu_j}{s_j}
 \prod_f \lambda_f^{\lfloor k_f/2\rfloor}
 \overline L_f^{\,k_f\bmod2}.
$$

In fact every selected occurrence contributes $\lambda_f/L_f$ with alternating signs of the radical. A pair contributes $\lambda_f$ and the remaining unpaired term contributes $\overline L_f$. Thus with $\kappa$ from the projector, $*$ the all-negative sign and $\nu_f$ the [vertical corrections](../../tower3457/projectors/CORRECTIONS.md), the starting value in the enlarged local field is

$$
 G_0=H\kappa(+)w(*)\prod_f\nu_f
 =H\prod_j\frac{\mu_j}{s_j}
 \prod_f \left(\nu_f\,\overline L_f
 \lambda_f^{\lfloor(|N_f|-1)/2\rfloor}\right). \tag{2}
$$

No further denominator constants are used. For each sign automorphism $\sigma$ the first evaluator computes the multiplier $h_\sigma$ of the mixed-pairing construction and checks $\sigma G_0=G_0h_\sigma^2$. The twisted trace gives $G_0(\sum_\sigma h_\sigma\sigma v)^2$ for a suitable basis monomial $v$. Descent to the specified completion and nonvanishing are checked.

The higher-precision evaluation forms the $B_j$ operators and the trace pairing directly, using the product of all $\nu_f$. It applies the projector to a semilinear trace with input 1. The agreement to be tested is equality of square classes. The two evaluations share the initial local point and coefficient data. They implement the two different methods in [second.py](second.py).

## 3. Rows and local bases

A row records one embedding extending the indicated quadratic branch. It does not enumerate every place of the degree-32 field. For the original 77 rational places, including infinity and 2, the main table retains the nontrivial local coordinate characters and all seven dyadic rows. At the remaining primes of the intermediate norm list it retains rows with at least one odd valuation. In the first four Kummer coordinates the map to coefficient characters replaces each entry by the product of the other three. This map is invertible modulo squares. Hence testing whether all coordinates are squares, or whether all their valuations are even, is equivalent in either basis.

The 504 rows at the original 77 places and 451 rows at 210 further primes give 955 rows. The [intermediate norm data](../../sixteen3457/data/midnorm.json) also contain integer quadruples $(x,y,t,z)$. From each product $|t|\gcd(x,y,z)$ remove all prime divisors already on the list. The code verifies primality of each nontrivial remainder and obtains 58 distinct primes. Of these, 31 have a split quadratic chart. The additional table retains 59 rows at those primes. The 27 primes with both fields inert give a further 51 rows in [both.py](both.py). The parent directory supplies 1,193 more rows by vertical parity.

### The two inert quadratic bases

Both fields embed into the same unramified quadratic extension. Write $D$ for the bridge and $D'$ for its simultaneous conjugate. The [exact interpolation check](../bridge_exact.py) gives $D+D'=T_0$. Thus the second chart requires translation by the signed class of $R_B+T_0$. Starting with either chart, the program tries the two signs of the corresponding half. It crosses the bridge twice, negating the root on the way back. It checks that this gives the conjugate base divisor. It corrects the root obstruction via a local Kummer representative and checks conjugacy of all five signed roots. The remaining four signs on the next cover are corrected by a second translation, if necessary. The final test verifies conjugacy on both levels. For the common inert prime with two chart choices the points may differ. At these good primes rational functions normalized to have even valuation outside the old support take square values after restriction to the unramified quadratic field. This makes the choice immaterial.

The output keys are rational place and mask. The value 0 denotes the real place. Each row has four fields.

* **branch** is 0 for the first root from the local quadratic construction, or 1 for its negative at a split place.
* **basis** lists the independent radical indices, in the order of [weights.py](../../tower3457/weights.py).
* **mask** records the signs of dependent roots relative to that basis. If the basis algorithm gives $\sqrt{a_j}=c_j e_{I_j}$, replace it by $(-1)^{\mathrm{mask}_j}c_j e_{I_j}$. The bits on independent generators are zero. Changing this mask without also changing the comparison constants can change the local answer.
* **classes** gives the four values. At an odd prime the low bit is the nonsquare unit bit and the high bit is valuation parity in the convention of the preceding weights calculation. At infinity 1 denotes a negative value. At 2 the strings in the table are placeholders for the actual four field elements in the corresponding separate file.

The dyadic output for each mask consists of the quadratic generator, the vector of squares of the radical monomials, and four coefficient vectors. To compare the two runs, [compare.py](compare.py) tests whether the product of each pair of values is a square in the same local field. Write $q(x)=\min_j(2v(x_j)+v(D_j))$ for $x=\sum x_j e_j$, $D_j=e_j^2$, with $v$ normalized on the quadratic base. Taking signed sums of conjugates gives

$$
 q(x)\le 2v(x)\le q(x)+2v([E_v:K_v]).
$$

The test verifies $q(w^2-x)-q(x)-2v([E_v:K_v])>4v(2)+10$ for the computed root $w$. Thus $v(w^2/x-1)>2v(2)$, sufficient by Hensel's lemma.

## 4. Reproduction

Use the Python interpreter provided by SageMath 10.10. Run from this directory and choose two new output paths.

~~~sh
python3 -B run.py --output /tmp/s3457-classes-a
python3 -B run.py --second --output /tmp/s3457-classes-b
python3 -B compare.py /tmp/s3457-classes-a /tmp/s3457-classes-b
~~~

The driver reconstructs the signed transition coefficients in a temporary directory. The optional argument **--coefficients** accepts an existing directory containing the two reconstructed files named rho.json and rho-base.json. Both SHA-256 digests are checked. For a separate copy of the scripts use **--root** with the directory containing tower3457. Omitting **--output** leaves no result files. The dyadic files contain serialized Sage objects for local use. Only load the files created by your own runs.

The two computations use 7,200 and 14,400 real bits and 760 and 1,010 digits of initial dyadic precision. At the original small odd primes below 17 they use 260 and 303 digits. At the other primes of the first 180 finite places they use 154 and 197 digits. Outside this list they use 55 and 75 digits in the split-chart calculation, or 85 and 160 digits in the doubly inert calculation. These are input precisions, which can decrease during calculation.

The interpretation relies on the earlier descent arguments. This calculation has no Lean formalization or external peer review. AI tools assisted with the mathematics and implementation.
