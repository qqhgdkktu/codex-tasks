# Signed transitions on the shifted eight-cover of S3457

**Mikita Aharodni**

*Research note for technical review*

**Abstract.** The shifted eight-cover in the [preceding construction](https://github.com/qqhgdkktu/mathematical-proofs/blob/24ad11de5917a7e237f37554c3928a46cb1dc12d/tasks/diophantine-septuple/sixteen3457/NOTES.md) has seven marked models. We give transition functions for the four new roots along eight changes of chart. The formulas use 28 constants in fields of degree 16 and four constants in a field of degree 64. We also construct points on the shifted four-cover at 77 places and verify that the four relative equations split there. The value of the next Cassels–Tate pairing remains undetermined.

## 1. Models and conventions

Use the split quintic $y^2=F(X)=\prod_{j=1}^5(X-w_j)$, the points $T_i$ and the conventions for the cover in [the eight-descent](https://github.com/qqhgdkktu/mathematical-proofs/blob/24ad11de5917a7e237f37554c3928a46cb1dc12d/tasks/diophantine-septuple/mixed3457/mixed.tex). Let $Y=(U,V)$ have monic Mumford polynomial $U=X^2-bX+c$. Write $N(Y)=\operatorname{Res}(U,V)$. In each chart of the shifted torsor $V'$ put

$$
 \alpha_j z_j^2=U(w_j),\qquad \prod_j z_j=N(Y)/\alpha_5,\qquad
 \alpha_5=\prod_{j=1}^4\alpha_j .
$$

Choose the fifth square root to be the product of the first four, and write $\beta_j=\sqrt{\alpha_j}z_j$. A chart is indexed by a quadratic base field and a mask as in [the shifted lift](https://github.com/qqhgdkktu/mathematical-proofs/blob/24ad11de5917a7e237f37554c3928a46cb1dc12d/tasks/diophantine-septuple/sixteen3457/NOTES.md). There are eight oriented transitions.

| Source | Target masks | Field of definition of the chart change |
| --- | --- | --- |
| $(A,32)$ | $47,50,38$ over $A$ | $K_A$ |
| $(B,32)$ | $34,37,43,42$ over $B$ | $K_B$ |
| $(A,32)$ | $32$ over $B$ | $K_AK_B$ |

Use subscripts $s,t$ for source and target. The change on $V'$ translates $Y$ by a divisor $D$ and uses the five multipliers $\eta_j$ from [marks.py](https://github.com/qqhgdkktu/mathematical-proofs/blob/24ad11de5917a7e237f37554c3928a46cb1dc12d/tasks/diophantine-septuple/sixteen3457/marks.py) or [the original transition](https://github.com/qqhgdkktu/mathematical-proofs/blob/24ad11de5917a7e237f37554c3928a46cb1dc12d/tasks/diophantine-septuple/mixed3457/certificates/bridge.json). Put $a_j=\alpha_{t,j}/\alpha_{s,j}$. Thus $\beta^D_j=\eta_j\sqrt{a_j}$ is a signed root of $U_D(w_j)$ and $\prod_j\beta^D_j=N(D)$. All rational formulas below apply on the open sets where their denominators are nonzero.

## 2. Tangent cubics and half divisors

**Lemma 1.** Suppose $Y=2R$, with $R=(u,v)$. Let $f$ be the tangent cubic of leading coefficient $h$, so $f\equiv v\bmod u$, $f^2-F=h^2u^2U$ and $f\equiv -V\bmod U$. Set
$\beta_j=f(w_j)/(hu(w_j))$, $t_i=b-2w_i+2\beta_i$ and
$H_i=t_i\prod_{j\ne i}(\beta_i+\beta_j+w_j-w_i)$. Then

$$
 \prod_j\beta_j=N(Y),\qquad H_i=h^2t_i^4 u(w_i). \tag{1}
$$

**Proof.** Modulo $f$ one has $F=-h^2u^2U$. Hence
$\operatorname{Res}(f,F)=-h^{11}\operatorname{Res}(f/h,u)^2\operatorname{Res}(f/h,U)$.
The last two resultants before taking powers are $N(R)/h^2$ and $N(Y)/h^2$. Since $\prod_j u(w_j)=N(R)^2$, the product formula follows. Set $C=f+hu(X)(X+\beta_i-w_i)$. The congruence
$F\equiv h^2u^2t_i(X-w_i)\bmod C$ and $\operatorname{Res}(C,u)=N(R)$ give

$$
 \operatorname{Res}(F,C)=2h^7t_i^3N(R)^2u(w_i)\beta_i .
$$

Direct evaluation at the five roots of $F$ gives the same resultant as
$2h^5\beta_i N(R)^2\prod_{j\ne i}(\beta_i+\beta_j+w_j-w_i)$. Cancelling proves (1). ∎

Conversely solve the five linear equations $g(w_j)=\beta_j u(w_j)$ for the coefficients of a monic cubic $g$ and a monic quadratic $u$. Then $g^2-Uu^2=c_0F$ for a constant $c_0$. On the generic locus $c_0\ne0$, the product formula for the $\beta_j$ yields
$\operatorname{Res}(U,g)=c_0N(Y)$. Indeed
$\operatorname{Res}(F,g)=c_0^{-3}\operatorname{Res}(g,U)\operatorname{Res}(g,u)^2$
and $\operatorname{Res}(u,F)=c_0^{-2}\operatorname{Res}(u,g)^2$.
The two values of $g/V$ at the roots of $U$ thus have square $c_0$ and product $c_0$, so they coincide. Denote the common value by $\lambda$. Taking $f=-g/\lambda$ and $v=f\bmod u$ recovers $R$.

**Lemma 2.** Let $R,S$ be the halves corresponding to $(Y,\beta)$ and $(D,\beta^D)$. With compatible radicals $\sqrt{\alpha_{t,j}}=\sqrt{\alpha_{s,j}}\sqrt{a_j}$, the half in the target chart is $R+S$.

**Proof.** Let $f_{R,S}$ be the cubic interpolating the ordinates of the two divisors and $h_{R,S}$ its leading coefficient. The normalized function

$$
 A(R,S)=\frac{f_{R,S}-y}{h_{R,S}u_{R+S}}
$$

has divisor $R_{\rm eff}+S_{\rm eff}-(R+S)_{\rm eff}-2\infty$ and leading term $X$ at infinity. Comparison of divisors and leading terms gives
$A(R,R)A(S,S)A(2R,2S)=A(R,S)^2A(R+S,R+S)$.
Evaluating at $(w_j,0)$ and using $A(R,S)^2=u_Ru_S/u_{R+S}$ there gives

$$
 \beta^{R+S}_j=\beta_j\beta^D_j
 \frac{f_{Y,D}(w_j)}{h_{Y,D}U_Y(w_j)U_D(w_j)} .
$$

This is exactly the signed transition on $V'$. ∎

## 3. The four character equations

Fix $i\in\{1,2,3,4\}$. In the notation of §§2–3 of [the eight-descent](https://github.com/qqhgdkktu/mathematical-proofs/blob/24ad11de5917a7e237f37554c3928a46cb1dc12d/tasks/diophantine-septuple/mixed3457/mixed.tex), let $P_n$ denote the orthogonal projector, $q_n$ the trace form, and $v_n$ the sum of the 16 semilinear transforms of 1 in chart $n=s,t$. Write $d_n$ for the product of the common positive denominators of the norm factors, and $\lambda_n$ for the corresponding constant of the shifted lift. The relative coordinate is defined by

$$
 W_n^2=(d_n/\lambda_n) H_{n,i}\, q_n(P_n v_n,P_n v_n).
$$

In the split auxiliary algebra normalize the joint eigenvector $w_n$ to be 1 at the all-positive sign. Write $*$ for the all-negative sign and
$S_n(v)=\sum_M v(M)/w_n(M)$, summed over the 16 auxiliary signs. With $\mu_j=\sqrt{\alpha_i}\sqrt{\alpha_j}$ one has
$w_n(M\mathbin{\triangle}\{j\})=\mu_j w_n(M)/B_j(M)$. Thus $P_n v=w_n S_n(v)/16$ and

$$
 q_n(P_n v,P_n v)=\kappa_n(+)w_n(*) S_n(v)^2/16 .
$$

For the auxiliary system $\theta$ divide the target parameters $B_j,\kappa,\mu_j$ by the source parameters, component by component. The identities of the projector construction persist under division. In particular $w_t=w_s w_\theta$. Put $Q_\theta=q_\theta(P_\theta1,P_\theta1)$. It follows that

$$
 \frac{q_t(P_t v_t,P_t v_t)}{q_s(P_s v_s,P_s v_s)}
 =16 Q_\theta \left(\frac{S_t(v_t)}{S_s(v_s)S_\theta(1)}\right)^2 . \tag{2}
$$

A common reordering of the auxiliary radicals changes each normalized $S_n$ by the old value of $w_n$ at the new origin. These factors cancel in the displayed quotient.

**Proposition.** The program constructs a choice of four transition multipliers for each of the eight rows of the transition system, with one constant per multiplier. For a fixed $i$ the constant satisfies

$$
 \rho_i^2=\frac{d_t\lambda_s}{d_s\lambda_t}
 Q_\theta H_i(D,\beta^D). \tag{3}
$$

Write $u_R,u_S$ for evaluation at $w_i$ and $h_R,t_R$ for the tangent leading coefficient and the quantity $t_i$ from Lemma 1, with analogous notation for other divisors. A multiplier $W_t/W_s$ is

$$
 4\rho_i\frac{S_t(v_t)}{S_s(v_s)S_\theta(1)}
 \frac{h_{R+S}t_{R+S}^2}{h_Rt_R^2 h_St_S^2}
 \frac{f_{R,S}(w_i)}{h_{R,S}u_Ru_S}. \tag{4}
$$

**Proof.** In the seven within-field changes the original norm factors cancel. The parameters of the quotient projector are rational before adjoining the four $\sqrt{a_j}$. The 15 nonempty products are nonsquares even modulo the base radicand. The [first computation](quotient.py) finds and squares the 28 elements of (3) in the corresponding fields of degree 16 over $\mathbb Q$.

In the transition from $A$ to $B$ the rational mask factors cancel. The [second computation](basebridge.py) works over $K_AK_B$ with the four radicals $\sqrt{a_j}$. Independence follows by negating $\sqrt d$ in any putative square relation and multiplying by the original relation. This yields a relation among the four norm coordinates $\delta_{64}$ modulo $d,e$, excluded by [the preceding independence test](https://github.com/qqhgdkktu/mathematical-proofs/blob/24ad11de5917a7e237f37554c3928a46cb1dc12d/tasks/diophantine-septuple/higher3457/glue.py). The resulting field has degree 64 over $\mathbb Q$. All four squares are checked exactly in its monomial basis.

In both computations a square root of $u+v\sqrt c$ is found recursively. When $v\ne0$, solve $b^2=u^2-cv^2$, then $x^2=(u\pm b)/2$ and $y=v/(2x)$. For $v=0$ try square roots of $u$ and $u/c$ in the smaller field. Exact multiplication verifies each output. Finally $f_{R,S}(w_i)^2/h_{R,S}^2=u_Ru_Su_{R+S}$. Squaring (4) and using (1)–(3) proves the ratio of the two relative equations. By [Proposition 1 for the common lift](https://github.com/qqhgdkktu/mathematical-proofs/blob/24ad11de5917a7e237f37554c3928a46cb1dc12d/tasks/diophantine-septuple/sixteen3457/NOTES.md), this ratio has a square root over the common field of definition of the two charts on $V'$. The two possible roots differ only by a sign. ∎

**Finite check.** The [specialization](finite_bridge.py) uses $Y=4D_0$ in characteristic $100103$. Both base fields split and all auxiliary square roots lie in $\mathbb F_{100103^2}$. The program keeps $z$ fixed while varying the four signs of $\sqrt{\alpha_{s,j}}$ and the four signs of $\sqrt{a_j}$. It interpolates all halves, checks their addition and evaluates both sides of the squared relation directly. The original, unsquared multiplier is invariant in $8\cdot4\cdot16^2=8192$ comparisons. This is a finite check on the convention for (4). It does not evaluate these multipliers at the local points of the next section.

## 4. Local points and limits

The [local calculation](local_lift.py) starts from a point on $V'$ from the earlier charts. It recovers the local Kummer class of the four normalized values and chooses a divisor $L$ with that class from the stored local representatives. At an odd prime on the prescribed list, at least one base field splits. At 2 the two distinct quadratic extensions have restriction kernels with trivial intersection on square classes. The program checks uniqueness among the eight rational dyadic square classes in each coordinate.

The program translates $Y$ by $2L$ with the signed tangent roots of Lemma 1, using the same $L$ in all embeddings. Equivalently this translates the point of $V'$ by $L$. The expected change in each character is its Kummer value on $L$. The [direct projector](https://github.com/qqhgdkktu/mathematical-proofs/blob/24ad11de5917a7e237f37554c3928a46cb1dc12d/tasks/diophantine-septuple/mixed3457/direct.py) then recomputes all four values on the translated point in every available completion of both base fields. At the real place all are strictly positive. At the 76 finite primes all are nonzero squares. The counts are $41\cdot16+35\cdot12+8=1084$. These tests concern the two original mask-32 charts at 77 rational places. The two restriction kernels at 2 intersect trivially, so splitting of the fiber there follows over $\mathbb Q_2$ as well, assuming the common lift.

The computations establish transition formulas and square classes at specified local points. The [norm certificates](../norms.pdf) supply global preimages separately. The global sum of the Brauer evaluations, the rank of the Jacobian and the existence of a rational Diophantine septuple remain undetermined. The interpretation of the equations uses the preceding descent arguments. This part has no Lean formalization or external peer review. AI tools assisted with the mathematical analysis and code.

## 5. Reproduction

Use the Python interpreter distributed with SageMath 10.10, with its bin directory first on PATH. From this directory run

~~~sh
python3 -B run.py
~~~

For a separate copy of the scripts supply the project task directory explicitly.

~~~sh
python3 -B run.py --root /path/to/tasks/diophantine-septuple
~~~

The [driver](run.py) uses Python's standard library and the existing SageMath environment. The project inputs are the Python modules and data under [mixed3457](https://github.com/qqhgdkktu/mathematical-proofs/tree/24ad11de5917a7e237f37554c3928a46cb1dc12d/tasks/diophantine-septuple/mixed3457/), [higher3457](https://github.com/qqhgdkktu/mathematical-proofs/tree/24ad11de5917a7e237f37554c3928a46cb1dc12d/tasks/diophantine-septuple/higher3457/) and [sixteen3457](https://github.com/qqhgdkktu/mathematical-proofs/tree/24ad11de5917a7e237f37554c3928a46cb1dc12d/tasks/diophantine-septuple/sixteen3457/), the quadratic data in [rank3457](https://github.com/qqhgdkktu/mathematical-proofs/tree/24ad11de5917a7e237f37554c3928a46cb1dc12d/tasks/diophantine-septuple/rank3457/quadratic/) and the [genus-two certificate](https://github.com/qqhgdkktu/mathematical-proofs/blob/24ad11de5917a7e237f37554c3928a46cb1dc12d/tasks/diophantine-septuple/unbounded/genus2/certificates/fast_cert.json). No network connection or precomputed transport files are required. The driver creates all outputs in a fresh temporary directory, checks the SHA-256 digests of the reconstructed coefficients and removes the temporary directory on exit. The two digests fix one choice of global signs. Other choices of global deck signs give equivalent coordinate conventions.
